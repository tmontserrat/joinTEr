#!/usr/bin/env python3
"""
TEjoiner-ERV v0.8 Overnight — Block 1c–1g (F1: internal_ltr_not_end)
Works for both --species human (h39_dev, in-sample + 2-fold cross-fit)
and --species mouse (mm39 chr1-3 ONLY, zero tuning, if any group passes on human).

Implements strictly PREREG.md Block 1 + Amendment 1:
  1. Genome-calibrated boundary plausibility LLR_bnd(u) <= 0.0 (monotone non-increasing PAVA,
     calibrated on T1 completes vs opposite-strand LTR-int seams, in-sample & halfA/halfB).
  2. DP with internal_ltr_not_end=True (Fix i skip-as-insert + Fix ii LLR_bnd on bracketed LTRs),
     per-chromosome resumable checkpoints (.pkl + .done).
  3. Decision 2 3-group labeling (later_insertion / recurrent / unresolved) with null-calibrated
     per-host-model k_model (100 shuffled-pos reps, seed=42, key FDR u95 <= 5%) + 5 descriptive
     evidence columns + E3 rerun on top of F1 under both thresholds.
  4. All 5 fixed gates (a-e) per group AND overall + outer-TSD vs matched unchanged & selection-matched
     opp-strand controls + dev 7-primate verdicts + evaluation-only recovery of 3+15+44 cases.
"""

import argparse
import collections
import concurrent.futures
import importlib.util
import json
import math
import os
import pickle
import random
import sys
import time
from dataclasses import dataclass
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

V05_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(os.path.dirname(V05_DIR))
sys.path.insert(0, os.path.join(V05_DIR, "scripts"))

from seq_utils import IndexedFasta, LTRIdentityScorer, revcomp, check_erv_tsd, check_ltr_self_tsd, check_non_erv_tsd
from scoring import evaluate_seam, solve_locus_kbest_dp, lookup_boundary_llr
from self_audit_v07 import clopper_pearson_ci, opp_same_metrics, _eval_opp_chrom
import learn_h2b_homology as h2b
import v08_ovn_common as ovn

rec03 = ovn.rec03
get_structure = rec03.get_structure
CLASS_MAP = ovn.CLASS_MAP
V8_CODE = Path(ROOT) / "poc_reconstruction/reviewer/linepedia_pilot/v8/final_evaluation/benchmark_v8_vs_comparators.py"

BND_EDGES = [0.0, 0.02, 0.05, 0.10, 0.20, 0.35, 0.50, 0.75, 1.01]


def _pava_non_increasing(vals, weights):
    """Weighted pool-adjacent-violators isotonic regression (monotone non-increasing)."""
    # Non-increasing on vals <=> non-decreasing on -vals
    neg = [-float(v) for v in vals]
    blocks = []  # [sum_wy, sum_w, start, end]
    for i, (y, w) in enumerate(zip(neg, weights)):
        w_eff = max(1e-6, float(w))
        blocks.append([w_eff * y, w_eff, i, i])
        while len(blocks) >= 2 and (blocks[-2][0] / blocks[-2][1]) > (blocks[-1][0] / blocks[-1][1]):
            b2 = blocks.pop()
            b1 = blocks[-1]
            b1[0] += b2[0]
            b1[1] += b2[1]
            b1[3] = b2[3]
    out = [0.0] * len(vals)
    for swy, sw, s, e in blocks:
        m = -(swy / sw)
        for j in range(s, e + 1):
            out[j] = m
    return out


def _load_segdups_h39():
    sd = collections.defaultdict(list)
    if os.path.exists(ovn.SEGDUP_H39):
        import gzip
        with gzip.open(ovn.SEGDUP_H39, "rt") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 4:
                    sd[parts[1]].append((int(parts[2]), int(parts[3])))
    merged = {}
    for c, ivs in sd.items():
        ivs.sort()
        m = [list(ivs[0])]
        for s, e in ivs[1:]:
            if s <= m[-1][1] + 1:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        merged[c] = (m, [x[0] for x in m])
    return merged


def _in_segdup(sd_map, c, s, e):
    if c not in sd_map:
        return False
    import bisect
    ivs, sts = sd_map[c]
    idx = bisect.bisect_right(sts, e)
    for k in range(max(0, idx - 4), idx):
        if ivs[k][1] >= s and ivs[k][0] <= e:
            return True
    return False


def build_boundary_calib(train_chroms, base_elems_by_c, opp_rows_by_c, fk_map, sd_map, label):
    """Build monotone non-increasing, <=0.0 capped LLR_bnd(u) table strictly on train_chroms."""
    pos_u = {"5LTR_int": [], "int_3LTR": []}
    for c in train_chroms:
        for e in base_elems_by_c[c]:
            if e["struct"] != "5LTR-int-3LTR" or e["tier"] != "T1":
                continue
            if sd_map and _in_segdup(sd_map, c, e["start"], e["end"]):
                continue
            ef = [fk_map[k] for k in e["fkeys"] if k in fk_map]
            rls = e["roles"]
            for (fa, ra), (fb, rb) in zip(zip(ef[:-1], rls[:-1]), zip(ef[1:], rls[1:])):
                if ra == "5LTR" and rb == "int":
                    cl = max(1, fb.get("frame_model_len", 1))
                    pos_u["5LTR_int"].append(min(1.0, max(0, fb["cons_start"] - 1) / cl))
                elif ra == "int" and rb == "3LTR":
                    cl = max(1, fa.get("frame_model_len", 1))
                    pos_u["int_3LTR"].append(min(1.0, max(0, cl - fa["cons_end"]) / cl))

    neg_u = {"5LTR_int": [], "int_3LTR": []}
    for c in train_chroms:
        for r in opp_rows_by_c.get(c, ()):
            st = r["seam_type"]
            if st == "5LTR_int":
                fb = fk_map[r["fb_key"]]
                cl = max(1, fb.get("frame_model_len", 1))
                neg_u["5LTR_int"].append(min(1.0, max(0, fb["cons_start"] - 1) / cl))
            elif st == "int_3LTR":
                fa = fk_map[r["fa_key"]]
                cl = max(1, fa.get("frame_model_len", 1))
                neg_u["int_3LTR"].append(min(1.0, max(0, cl - fa["cons_end"]) / cl))

    tables = {}
    for st in ("5LTR_int", "int_3LTR"):
        ph, _ = np.histogram(np.array(pos_u[st]), bins=BND_EDGES)
        nh, _ = np.histogram(np.array(neg_u[st]), bins=BND_EDGES)
        pf = (ph + 0.5) / (ph.sum() + 0.5 * len(ph))
        nf = (nh + 0.5) / (nh.sum() + 0.5 * len(nh))
        raw_llr = [float(math.log(p / q)) for p, q in zip(pf, nf)]
        w = [float(p + q) for p, q in zip(ph, nh)]
        pava_llr = _pava_non_increasing(raw_llr, w)
        cap_llr = [round(min(0.0, v), 4) for v in pava_llr]
        tables[st] = {
            "n_pos": int(ph.sum()), "n_neg": int(nh.sum()),
            "pos_counts": [int(x) for x in ph], "neg_counts": [int(x) for x in nh],
            "llr_raw": [round(v, 4) for v in raw_llr],
            "llr_pava": [round(v, 4) for v in pava_llr],
            "llr_capped": cap_llr,
        }
    return {"label": label, "train_chroms": list(train_chroms), "edges": BND_EDGES, "tables": tables}


def _f1_dp_worker(task):
    ovn.set_single_thread_blas()
    ckpt_pkl, ckpt_done, args_tuple = task
    res = rec03.process_chromosome(args_tuple)
    c_name = res["chrom"]
    slim_elems = []
    for e in res["elements"]:
        f1_sk_fks = []
        for s in e.get("local_seams", ()):
            if s.get("f1_skipped_ltr"):
                f1_sk_fks.extend(s.get("f1_skipped_ltr_fkeys", ()))
        slim_elems.append({
            "chrom": c_name, "start": int(e["start"]), "end": int(e["end"]),
            "strand": e["strand"], "struct": get_structure(e["roles"], e["frags"]),
            "eff_class": e["eff_class"], "tier": e["tier"], "tier_reason": e.get("tier_reason", ""),
            "score": float(e["score"]), "margin": float(e["margin"]),
            "fkeys": tuple(f["fkey"] for f in e["frags"]),
            "roles": tuple(e["roles"]),
            "families": ";".join(dict.fromkeys(f["frame_model"] for f in e["frags"])),
            "peeled": int(e.get("peel_round", 0)) > 0,
            "peel_round": int(e.get("peel_round", 0)),
            "temp_id": e.get("temp_id", ""),
            "f1_skipped_ltr_fkeys": tuple(dict.fromkeys(f1_sk_fks)),
        })
    slim_ev = [
        {
            "chrom": r["chrom"], "strand": r["strand"], "seam_type": r["seam_type"],
            "fragment_a": r["fragment_a"], "fragment_b": r["fragment_b"],
            "decision": r["decision"], "score": float(r["score"]),
            "support_sources": r.get("evidence_source", ""),
        }
        for r in res["evidence"]
    ]
    out = {
        "chrom": c_name, "runtime_s": res["runtime_s"],
        "elements": slim_elems, "evidence": slim_ev,
        "relations": res.get("relations", []),
    }
    tmp = ckpt_pkl + ".tmp"
    with open(tmp, "wb") as fh:
        pickle.dump(out, fh, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(tmp, ckpt_pkl)
    with open(ckpt_done, "w") as fh:
        fh.write("ok\n")
    return c_name, res["runtime_s"], len(slim_elems)


def run_f1_dp_mode(mode_name, chroms, erv_by_chrom, ne_by_chrom, ev, base_params, bnd_by_chrom, fa_path, ckpt_dir, wd, dp_workers):
    os.makedirs(ckpt_dir, exist_ok=True)
    fam_counts = ovn.build_fam_counts(erv_by_chrom)
    genome_len = sum(ev["chrom_len"].values())
    fdr_lookup = ovn.load_fdr_lookup()

    pending = []
    for c in chroms:
        pkl_p = os.path.join(ckpt_dir, f"{c}.pkl")
        done_p = os.path.join(ckpt_dir, f"{c}.done")
        if os.path.exists(pkl_p) and os.path.exists(done_p):
            continue
        p_c = dict(base_params, internal_ltr_not_end=True)
        ev_c = ovn.build_ev_lite(ev)
        ev_c["f1_bnd_calib"] = bnd_by_chrom[c]
        args_tuple = (
            c, erv_by_chrom.get(c, []), ne_by_chrom.get(c, []),
            ev.get("x2_by_chrom", {}).get(c, []), ev_c, p_c,
            fam_counts, ev["chrom_len"].get(c, 100_000_000), genome_len,
            fdr_lookup, {}, fa_path,
        )
        pending.append((pkl_p, done_p, args_tuple))

    if pending:
        pending.sort(key=lambda t: -len(t[2][1]))
        print(f"  [F1 DP {mode_name}] Running {len(pending)}/{len(chroms)} chroms (workers={dp_workers})...", flush=True)
        def _on_res(r):
            print(f"    [F1 DP {mode_name}] {r[0]}: {r[2]:,} elems in {r[1]:.1f}s", flush=True)
        ovn.run_ovn_bounded_pool(
            _f1_dp_worker, pending, step=f"f1_dp_{mode_name}",
            requested_workers=dp_workers, est_mem_per_worker_gib=ovn.DP_EST_MEM_PER_WORKER_GIB,
            on_result=_on_res, watchdog=wd, need_disk_write=True,
        )
    else:
        print(f"  [F1 DP {mode_name}] All {len(chroms)} chroms loaded from checkpoints.", flush=True)
    return {c: pickle.load(open(os.path.join(ckpt_dir, f"{c}.pkl"), "rb")) for c in chroms}


def _seam_grp(st):
    return "LTR-int" if st in ("5LTR_int", "int_3LTR") else st


def _opp_f1_new_joins_worker(args):
    """
    Exact opposite-strand DP null for F1 (internal_ltr_not_end=True) on one chromosome.
    Tests every pair of nearby opposite-strand internal-bearing elements (A on s1, B on s2 != s1)
    of the SAME internal frame_model with an intervening LTR fragment L between them (within max_raw,
    <= dp_max_skip). Flips B (and any intervening opposite-strand LTR) into A's strand frame and runs
    solve_locus_kbest_dp under v0.7.1, F1 in-sample, and F1 cross-fit.
    Records every cross-strand int_int join created by F1 (along with middle-LTR properties for
    3-group classification and outer-TSD for Addition A selection-matched null).
    """
    ovn.set_single_thread_blas()
    (
        chrom, frags_all, base_elems_c, ne_list, x2_list, ev_lite, base_params,
        bnd_in, bnd_xf, fam_counts, chrom_len, genome_len, fa_path,
    ) = args
    fasta = IndexedFasta(fa_path)
    ltr_scorer = LTRIdentityScorer()
    ne_starts = [x[0] for x in ne_list]
    x2_starts = [x["start"] for x in x2_list]
    fk_map = {f["fkey"]: f for f in frags_all}
    pos_by_ms = collections.defaultdict(list)
    for f in frags_all:
        if not f["is_non_erv"]:
            pos_by_ms[(f["frame_model"], f["strand"])].append(f["start"])
    for k in pos_by_ms:
        pos_by_ms[k].sort()

    ev_loc = dict(ev_lite)
    if ev_loc.get("cons_seqs") and not base_params.get("disable_h4_cross_homology", False):
        from learn_h4_cross_homology import compute_alt_frames
        from scoring import _get_cons_aligner
        for fk, af in compute_alt_frames([chrom], {chrom: frags_all}, _get_cons_aligner(ev_loc), fasta).items():
            if fk in fk_map:
                fk_map[fk] = dict(fk_map[fk], alt_frame=af)
    if ev_loc.get("ins_key_cons") and not base_params.get("disable_f2_hom_key_apply", False):
        from learn_h2b_homology import verify_ins_key_homology
        ev_loc["hom_verified_seams"] = verify_ins_key_homology(chrom, list(fk_map.values()), ne_list, ev_loc, fasta)

    pe_spans = sorted(
        [(int(e["start"]), int(e["end"]), 15.0,
          ("tsd" if e["tier"] == "T1" else ("complete" if e["struct"] in ("5LTR-int-3LTR", "solo_LTR") else "weak")),
          e["element_id"])
         for e in base_elems_c if e["peeled"]],
        key=lambda x: x[0],
    )
    pe_starts = [x[0] for x in pe_spans]
    non_pe = [e for e in base_elems_c if not e["peeled"] and e["fkeys"]]
    non_pe.sort(key=lambda e: (e["start"], e["end"]))

    max_raw = base_params["max_raw_span_cluster"]
    max_skip = base_params["dp_max_skip"]
    self_tsd_cache = {}
    p_base = dict(base_params, internal_ltr_not_end=False)
    p_f1 = dict(base_params, internal_ltr_not_end=True)

    opp_events = {"insample": [], "xfit": []}
    pairs_tested = 0
    n_el = len(non_pe)

    for i in range(n_el):
        ea = non_pe[i]
        if "int" not in ea["roles"]:
            continue
        ma_set = {fk_map[k]["frame_model"] for k, r in zip(ea["fkeys"], ea["roles"]) if r == "int" and k in fk_map}
        if not ma_set:
            continue
        sk_cnt = 0
        for j in range(i + 1, n_el):
            eb = non_pe[j]
            if eb["start"] - ea["end"] - 1 > max_raw:
                break
            if eb["strand"] == ea["strand"]:
                sk_cnt += len(eb["fkeys"])
                if sk_cnt > max_skip:
                    break
                continue
            if "int" not in eb["roles"] or eb["eff_class"] != ea["eff_class"]:
                continue
            mb_set = {fk_map[k]["frame_model"] for k, r in zip(eb["fkeys"], eb["roles"]) if r == "int" and k in fk_map}
            if not (ma_set & mb_set):
                continue
            # Must have at least one LTR fragment in ea, eb, or between them
            mid_ltrs = [
                non_pe[m_i] for m_i in range(i + 1, j)
                if non_pe[m_i]["struct"] == "solo_LTR" and non_pe[m_i]["eff_class"] == ea["eff_class"]
            ]
            has_ltr = ("5LTR" in ea["roles"] or "3LTR" in ea["roles"] or "5LTR" in eb["roles"] or "3LTR" in eb["roles"] or bool(mid_ltrs))
            if not has_ltr:
                continue

            target_st = ea["strand"]
            orig_st = {}
            cfrags = []
            for f_src in ([fk_map[k] for k in ea["fkeys"] if k in fk_map]
                          + [fk_map[k] for k in eb["fkeys"] if k in fk_map]
                          + [fk_map[k] for ml in mid_ltrs for k in ml["fkeys"] if k in fk_map]):
                nf = dict(f_src)
                orig_st[nf["fkey"]] = f_src["strand"]
                nf["strand"] = target_st
                cfrags.append(nf)
            if target_st == "+":
                cfrags.sort(key=lambda x: (x["start"], x["end"], x["rm_row"]))
            else:
                cfrags.sort(key=lambda x: (-x["end"], -x["start"], x["rm_row"]))
            if len(cfrags) > 25:
                continue

            # Quick pre-filter: must have at least one cross-strand same-model int pair with |m| <= 50 across an LTR
            has_cand_m50 = False
            m_n = len(cfrags)
            for ii in range(m_n):
                if cfrags[ii]["part"] != "internal":
                    continue
                for jj in range(ii + 2, min(m_n, ii + max_skip + 2)):
                    if cfrags[jj]["part"] != "internal" or cfrags[jj]["frame_model"] != cfrags[ii]["frame_model"]:
                        continue
                    if orig_st[cfrags[ii]["fkey"]] == orig_st[cfrags[jj]["fkey"]]:
                        continue
                    if abs(cfrags[jj]["cons_start"] - cfrags[ii]["cons_end"] - 1) <= 50:
                        if all(cfrags[kk]["part"] == "LTR" for kk in range(ii + 1, jj)):
                            has_cand_m50 = True
                            break
                if has_cand_m50:
                    break
            if not has_cand_m50:
                continue

            pairs_tested += 1

            def _run_dp_local(p_u, bnd_u):
                le = {}
                ls = {}
                for ii in range(m_n):
                    for jj in range(ii + 1, min(m_n, ii + max_skip + 2)):
                        fa_, fb_ = cfrags[ii], cfrags[jj]
                        g_r = (fb_["start"] - fa_["end"] - 1) if target_st == "+" else (fa_["start"] - fb_["end"] - 1)
                        if g_r > max_raw:
                            break
                        sk = tuple(cfrags[ii + 1:jj])
                        sm = evaluate_seam(
                            fa_, fb_, ev_loc, p_u, ne_starts, ne_list, pe_starts, pe_spans,
                            pos_by_ms, fam_counts, chrom_len, genome_len, skipped_frags=sk,
                            fasta=fasta, chrom=chrom, te_tsd_fn=check_non_erv_tsd,
                            self_tsd_cache=self_tsd_cache, self_tsd_fn=check_ltr_self_tsd,
                        )
                        if sm is not None and (sm["fam_compat"] != "nonsib_fallback" or sm["score"] > -5.5):
                            le.setdefault(ii, []).append((jj, sm))
                            ls[(ii, jj)] = sm
                if p_u.get("internal_ltr_not_end", False) and bnd_u is not None:
                    br = set()
                    for (ii, jj), sm in ls.items():
                        if sm.get("f1_skipped_ltr", False):
                            for kk in range(ii + 1, jj):
                                if cfrags[kk]["part"] == "LTR":
                                    br.add(kk)
                    if br:
                        for (ii, jj), sm in list(ls.items()):
                            s_b = 0.0
                            if sm["seam_type"] == "5LTR_int" and ii in br:
                                fi = cfrags[jj]
                                s_b = lookup_boundary_llr(bnd_u, "5LTR_int", max(0, fi["cons_start"] - 1) / max(1, fi["frame_model_len"]))
                            elif sm["seam_type"] == "int_3LTR" and jj in br:
                                fi = cfrags[ii]
                                s_b = lookup_boundary_llr(bnd_u, "int_3LTR", max(0, fi["frame_model_len"] - fi["cons_end"]) / max(1, fi["frame_model_len"]))
                            if s_b < 0.0:
                                sm2 = dict(sm, score=round(sm["score"] + s_b, 4), S_f1_bnd=round(s_b, 4))
                                ls[(ii, jj)] = sm2
                                le[ii] = [(j2, sm2 if j2 == jj else s2) for j2, s2 in le[ii]]
                ec = {}
                kb = solve_locus_kbest_dp(
                    cfrags, le,
                    lambda cf, ix, rl: rec03.evaluate_outer_ends(fasta, ltr_scorer, chrom, x2_list, x2_starts, [cf[k] for k in ix], rl, p_u, ec, ev=ev_loc),
                    p_u,
                )
                if not kb:
                    return set(), {}
                cross_s = set()
                meta_s = {}
                for idxs, roles, _, end_ev in kb[0][1]:
                    st_el = get_structure(roles, [cfrags[k] for k in idxs])
                    for a_i, b_i in zip(idxs[:-1], idxs[1:]):
                        if orig_st[cfrags[a_i]["fkey"]] != orig_st[cfrags[b_i]["fkey"]]:
                            sm = ls.get((a_i, b_i))
                            if sm is not None:
                                key_s = (cfrags[a_i]["fkey"], cfrags[b_i]["fkey"], _seam_grp(sm["seam_type"]))
                                cross_s.add(key_s)
                                # Record middle-LTR metadata & outer TSD for group classification + Add. A
                                l_mid_f = [cfrags[kk] for kk in range(a_i + 1, b_i) if cfrags[kk]["part"] == "LTR"]
                                has_l_tsd = False
                                l_div = float("nan")
                                l_mod = ""
                                if l_mid_f:
                                    ls0, le0 = min(f["start"] for f in l_mid_f), max(f["end"] for f in l_mid_f)
                                    l_div = sum(f["div"] * (f["end"] - f["start"] + 1) for f in l_mid_f) / max(1, sum(f["end"] - f["start"] + 1 for f in l_mid_f))
                                    l_mod = l_mid_f[0]["frame_model"]
                                    w5l, w3l = rec03.outer_wear(l_mid_f, ("LTR_unknown",) * len(l_mid_f), l_mid_f[0]["strand"])
                                    if max(w5l, w3l) <= 35:
                                        kf = rec03._get_fam_tsd_k(ev_loc, l_mid_f[0])
                                        t0 = check_erv_tsd(fasta, chrom, ls0, le0, compute_null=False)
                                        ft, fe = rec03._eval_fam_tsd(fasta, chrom, ls0, le0, w5l, w3l, t0, kf, max_wear_4=15, fix_k4=True)
                                        has_l_tsd = bool(ft or fe)
                                host_dmax = max(cfrags[a_i]["div"], cfrags[b_i]["div"])
                                meta_s[key_s] = {
                                    "seam_grp": _seam_grp(sm["seam_type"]),
                                    "host_model": cfrags[a_i]["frame_model"],
                                    "ltr_model": l_mod,
                                    "cons_pos": 0.5 * (cfrags[a_i]["cons_end"] + cfrags[b_i]["cons_start"]),
                                    "rel_orient": "same" if (l_mid_f and orig_st[l_mid_f[0]["fkey"]] == orig_st[cfrags[a_i]["fkey"]]) else "opp",
                                    "is_later_insertion": bool(has_l_tsd or (not math.isnan(l_div) and (host_dmax - l_div) > base_params["div_peel_tol"])),
                                    "is_complete": bool(st_el == "5LTR-int-3LTR"),
                                    "outer_tsd_elig": bool(st_el == "5LTR-int-3LTR" and end_ev and end_ev.get("wear_max", 999) <= 35),
                                    "outer_tsd_tight": bool(end_ev and end_ev.get("tsd_fam_tight")),
                                    "outer_tsd_exact": bool(end_ev and end_ev.get("tsd_fam_exact")),
                                }
                return cross_s, meta_s

            sb, _ = _run_dp_local(p_base, None)
            sin, min_d = _run_dp_local(p_f1, bnd_in)
            sxf, mxf_d = _run_dp_local(p_f1, bnd_xf)
            for k in (sin - sb):
                opp_events["insample"].append(min_d[k])
            for k in (sxf - sb):
                opp_events["xfit"].append(mxf_d[k])

    fasta.close()
    return chrom, {"pairs_tested": pairs_tested, "opp_events": opp_events}


def run_null_calibrated_recurrence_and_e3_on_f1(res_by_c, chroms, erv_by_chrom, ne_by_chrom, ev, fa_path):
    """
    Block 1c:
      - Collect ALL internal solo LTRs inside continuous host int_int seams (|m| <= 50) in the F1 output
        (both previously peeled nested_in and newly laminarly nested/skipped LTRs).
      - Run H2b 3-tier independence + null-calibrated per-host-model k_model (100 shuffled-pos reps,
        seed=42, smallest k >= 2 with key FDR u95 <= 5%) AND standard E3 (>=4 loci, >=3 chroms).
      - Compute the 5 descriptive evidence columns for every recurrent key.
    """
    import run_v08_feas_e3 as e3mod

    fk_map = {}
    all_rep_ivs = {}
    all_rep_starts = {}
    for c in chroms:
        ivs = []
        for f in erv_by_chrom.get(c, ()):
            fk_map[f["fkey"]] = f
            ivs.append((int(f["start"]), int(f["end"])))
        for x in ne_by_chrom.get(c, ()):
            ivs.append((int(x[0]), int(x[1])))
        m_ivs = h2b._merge_ivs(ivs)
        all_rep_ivs[c] = m_ivs
        all_rep_starts[c] = [x[0] for x in m_ivs]

    fasta = IndexedFasta(fa_path)
    # Build internal solo_LTR inside continuous int_int (|m| <= 50) pool from F1 output
    cands = []
    cid_n = 0
    for c in chroms:
        el_by_tid = {e["temp_id"]: e for e in res_by_c[c]["elements"] if e.get("temp_id")}
        # Also map fkey -> elem for skipped LTRs
        fk_to_el = {fk: e for e in res_by_c[c]["elements"] for fk in e["fkeys"]}
        seen_pairs = set()

        def _check_pair(ea, eb, rel_src):
            nonlocal cid_n
            if ea is None or eb is None or ea["struct"] != "solo_LTR":
                return
            pk = (ea["fkeys"], eb["fkeys"])
            if pk in seen_pairs:
                return
            c_frags = [fk_map[k] for k in ea["fkeys"] if k in fk_map]
            h_frags = [fk_map[k] for k in eb["fkeys"] if k in fk_map]
            if not c_frags or len(h_frags) < 2:
                return
            cs_g, ce_g = ea["start"], ea["end"]
            match_seam = None
            for (fa, rla), (fb, rlb) in zip(zip(h_frags[:-1], eb["roles"][:-1]), zip(h_frags[1:], eb["roles"][1:])):
                if rla != "int" or rlb != "int" or fa["frame_model"] != fb["frame_model"]:
                    continue
                gs, ge = (fa["end"] + 1, fb["start"] - 1) if eb["strand"] == "+" else (fb["end"] + 1, fa["start"] - 1)
                if gs - 50 <= cs_g and ce_g <= ge + 50:
                    m_val = fb["cons_start"] - fa["cons_end"] - 1
                    if abs(m_val) <= 50:
                        match_seam = (fa, fb, m_val)
                        break
            if match_seam is None:
                return
            seen_pairs.add(pk)
            fa, fb, m_val = match_seam
            cid_n += 1
            ltr_div = sum(f["div"] * (f["end"] - f["start"] + 1) for f in c_frags) / max(1, sum(f["end"] - f["start"] + 1 for f in c_frags))
            h_ints = [f for f, rl in zip(h_frags, eb["roles"]) if rl == "int"]
            host_div_int = sum(f["div"] * (f["end"] - f["start"] + 1) for f in h_ints) / max(1, sum(f["end"] - f["start"] + 1 for f in h_ints))
            la_bp = fa["end"] - fa["start"] + 1
            lb_bp = fb["end"] - fb["start"] + 1
            host_div_seam = (fa["div"] * la_bp + fb["div"] * lb_bp) / max(1, la_bp + lb_bp)
            cons_pos = 0.5 * (fa["cons_end"] + fb["cons_start"])
            rel_orient = "same" if ea["strand"] == eb["strand"] else "opp"
            l_cov = min(1.0, sum(f["cons_end"] - f["cons_start"] + 1 for f in c_frags) / max(1, c_frags[0].get("frame_model_len", 1)))
            # Check TG..CA termini in child strand sense
            sq_l = fasta.fetch(c, cs_g, ce_g).upper()
            if ea["strand"] == "-":
                sq_l = revcomp(sq_l)
            has_tg_ca = bool(len(sq_l) >= 4 and sq_l[:2] == "TG" and sq_l[-2:] == "CA")
            # Check own exact TSD & 5bp flank motif
            w5, w3 = rec03.outer_wear(c_frags, ea["roles"], ea["strand"])
            k_fam = rec03._get_fam_tsd_k(ev, c_frags[0])
            tsd0 = check_erv_tsd(fasta, c, cs_g, ce_g, compute_null=False)
            ft, fe = rec03._eval_fam_tsd(fasta, c, cs_g, ce_g, w5, w3, tsd0, k_fam, max_wear_4=15, fix_k4=True)
            own_tsd = bool((ft or fe) and max(w5, w3) <= 35)
            fl5 = fasta.fetch(c, max(1, cs_g - k_fam), max(1, cs_g - 1)).upper()
            fl3 = fasta.fetch(c, ce_g + 1, ce_g + k_fam).upper()
            if ea["strand"] == "-":
                fl5, fl3 = revcomp(fl3), revcomp(fl5)
            tsd_motif = fl5 if (own_tsd and fl5 == fl3) else (tsd0.get("tsd_best", "").split(":")[0] if own_tsd else "")

            cands.append({
                "cid": f"F1E3C{cid_n}", "chrom": c, "child_id": ea.get("temp_id", f"CH{cid_n}"),
                "child_start": cs_g, "child_end": ce_g, "child_strand": ea["strand"],
                "child_fkeys": ea["fkeys"], "child_frags": c_frags, "child_roles": ea["roles"],
                "ltr_model": c_frags[0]["frame_model"], "ltr_class": c_frags[0]["eff_class"],
                "ltr_div": round(ltr_div, 3), "ltr_cons_cov": round(l_cov, 4), "has_tg_ca": has_tg_ca,
                "own_tsd": own_tsd, "own_tsd_tight": bool(ft and max(w5, w3) <= 35), "tsd_motif": tsd_motif,
                "host_id": eb.get("temp_id", f"H{cid_n}"), "host_start": eb["start"], "host_end": eb["end"],
                "host_strand": eb["strand"], "host_struct": eb["struct"],
                "host_model": fa["frame_model"], "host_model_len": int(fa.get("frame_model_len", 5000)),
                "host_class": fa["eff_class"], "host_div_int": round(host_div_int, 3),
                "host_div_seam": round(host_div_seam, 3), "fa": fa, "fb": fb,
                "host_frags": h_frags, "host_roles": eb["roles"],
                "cons_pos": round(cons_pos, 1), "m_val": int(m_val), "rel_orient": rel_orient,
                "rel_src": rel_src, "from_f1_skip": bool(rel_src == "f1_skip"),
            })

        for r in res_by_c[c].get("relations", ()):
            if len(r) >= 3 and r[1] == "nested_in":
                _check_pair(el_by_tid.get(r[0]), el_by_tid.get(r[2]), "nested_in")
        for eb in res_by_c[c]["elements"]:
            for lfk in eb.get("f1_skipped_ltr_fkeys", ()):
                ea = fk_to_el.get(lfk)
                if ea is not None and ea["fkeys"] != eb["fkeys"]:
                    _check_pair(ea, eb, "f1_skip")

    # Group by (host_model, ltr_model, rel_orient), cluster cons_pos within +-20 bp
    by_triple = collections.defaultdict(list)
    by_host_model = collections.defaultdict(list)
    for row in cands:
        by_triple[(row["host_model"], row["ltr_model"], row["rel_orient"])].append(row)
        by_host_model[row["host_model"]].append(row)

    # 1. Null-calibrated per-host-model recurrence threshold k_model (100 reps, seed=42, key FDR u95 <= 5%)
    rng = random.Random(42)
    k_model_map = {}
    for hm, hrows in by_host_model.items():
        if len(hrows) < 2:
            k_model_map[hm] = 999
            continue
        hlen = max(100, int(np.median([r["host_model_len"] for r in hrows])))
        sub_g = collections.defaultdict(list)
        for r in hrows:
            sub_g[(r["ltr_model"], r["rel_orient"])].append(r)
        obs_by_k = collections.Counter()
        for grp in sub_g.values():
            if len(grp) < 2:
                continue
            for cl in e3mod.cluster_pos_20(grp, "cons_pos", 20.0):
                for kk in range(2, min(11, len(cl) + 1)):
                    obs_by_k[kk] += 1
        null_by_k = collections.Counter()
        for _ in range(100):
            for grp in sub_g.values():
                if len(grp) < 2:
                    continue
                shuf = [dict(r, cons_pos=rng.uniform(1.0, float(hlen))) for r in grp]
                for cl in e3mod.cluster_pos_20(shuf, "cons_pos", 20.0):
                    for kk in range(2, min(11, len(cl) + 1)):
                        null_by_k[kk] += 1
        chosen_k = 999
        for kk in range(2, 11):
            n_obs = max(1, obs_by_k[kk])
            mu_null = null_by_k[kk] / 100.0
            u95_null = e3mod.poisson_upper_95(mu_null * 100.0) / 100.0
            fdr_u95 = u95_null / n_obs
            if fdr_u95 <= 0.05 and obs_by_k[kk] > 0:
                chosen_k = kk
                break
        k_model_map[hm] = chosen_k

    # 2. Collect all candidate clusters meeting raw size >= min(4, k_req) and run batch H2b 3-tier independence
    import tempfile
    cand_groups = []
    cand_meta = []
    for (hm, lm, ro), grp in sorted(by_triple.items()):
        if len(grp) < 2:
            continue
        k_req = k_model_map.get(hm, 999)
        for cl in e3mod.cluster_pos_20(grp, "cons_pos", 20.0):
            if len(cl) < min(4, k_req):
                continue
            cand_groups.append(cl)
            cand_meta.append((hm, lm, ro, k_req))

    accepted_nullcal = []
    accepted_reg43 = []
    if cand_groups:
        with tempfile.TemporaryDirectory(prefix="v08_ovn_f1_h2b_") as td:
            body_tol, _ = e3mod.calibrate_body_tol(chroms, erv_by_chrom, fasta, td, seed=42)
            indep_by_g, _, _ = e3mod.run_h2b_independence_on_groups(
                cand_groups, fasta, all_rep_starts, all_rep_ivs, body_tol, td, tag="f1_e3"
            )
        key_idx = 0
        for gidx, (cl, (hm, lm, ro, k_req)) in enumerate(zip(cand_groups, cand_meta)):
            indep_cl = indep_by_g.get(gidx, [])
            n_ind = len(indep_cl)
            n_chr = len({r["chrom"] for r in indep_cl})
            pass_nc = (n_ind >= k_req)
            pass_43 = (n_ind >= 4 and n_chr >= 3)
            if not (pass_nc or pass_43):
                continue
            key_idx += 1
            med_pos = round(float(np.median([r["cons_pos"] for r in cl])), 1)
            motifs = [r["tsd_motif"] for r in cl if r["tsd_motif"]]
            shared_motif = ""
            if motifs:
                top_m, top_cnt = collections.Counter(motifs).most_common(1)[0]
                if top_cnt >= 2 and top_cnt >= 0.5 * len(motifs):
                    shared_motif = top_m
            n_own_tsd = sum(1 for r in cl if r["own_tsd"])
            n_non_shared_tsd = sum(1 for r in cl if r["own_tsd"] and (not shared_motif or r["tsd_motif"] != shared_motif))
            med_m = float(np.median([abs(r["m_val"]) for r in cl]))
            h2b_ext_cand = bool(med_m <= 15 and n_non_shared_tsd == 0 and ro == "same" and float(np.median([r["ltr_cons_cov"] for r in cl])) < 0.75)
            rec = {
                "key_id": f"F1K{key_idx:03d}",
                "host_model": hm, "ltr_model": lm, "rel_orient": ro, "med_cons_pos": med_pos,
                "raw_loci": len(cl), "indep_loci": n_ind, "indep_chroms": n_chr,
                "k_model_thresh": k_req, "pass_null_calibrated": pass_nc, "pass_registered_4_3": pass_43,
                "n_from_f1_skip": sum(1 for r in cl if r["from_f1_skip"]),
                "ltr_cons_cov_med": round(float(np.median([r["ltr_cons_cov"] for r in cl])), 4),
                "med_div_diff_signed": round(float(np.median([r["ltr_div"] - r["host_div_int"] for r in cl])), 3),
                "tg_ca_termini_frac": round(float(np.mean([r["has_tg_ca"] for r in cl])), 4),
                "own_tsd_n": n_own_tsd, "own_tsd_non_shared_n": n_non_shared_tsd,
                "ancestral_shared_tsd": shared_motif,
                "h2b_consensus_ext_cand": h2b_ext_cand,
                "member_cids": [r["cid"] for r in cl],
                "member_child_fkeys": [r["child_fkeys"] for r in cl],
            }
            if pass_nc:
                accepted_nullcal.append(rec)
            if pass_43:
                accepted_reg43.append(rec)

    fasta.close()
    return cands, accepted_nullcal, accepted_reg43, k_model_map


def run_primate_on_elements(elems_by_grp, chroms, erv_by_chrom, wd):
    spec = importlib.util.spec_from_file_location("v8_bench", str(V8_CODE))
    mod = importlib.util.module_from_spec(spec)
    sys.modules["v8_bench"] = mod
    spec.loader.exec_module(mod)

    @dataclass(frozen=True)
    class Mem:
        key: str
        start: int
        end: int
        strand: str

    @dataclass
    class Call:
        key: str
        start: int
        end: int
        strand: str
        rows: tuple
        tier: str
        structure: str

        @property
        def strands(self):
            return "mixed" if len({r.strand for r in self.rows}) > 1 else "same"

    fk_coords = {f["fkey"]: (int(f["start"]) - 1, int(f["end"]), f["strand"]) for c in chroms for f in erv_by_chrom.get(c, ())}
    by_c_m = collections.defaultdict(lambda: collections.defaultdict(list))
    for gname, elist in elems_by_grp.items():
        for idx, e in enumerate(elist):
            if len(e["fkeys"]) < 2:
                continue
            mems = tuple(sorted([Mem(k, *fk_coords[k]) for k in e["fkeys"] if k in fk_coords], key=lambda m: (m.start, m.end, m.key)))
            if len(mems) < 2:
                continue
            by_c_m[e["chrom"]][gname].append(Call(
                key=e.get("element_id", f"{gname}_{idx}"), start=int(e["start"]) - 1, end=int(e["end"]),
                strand=e["strand"], rows=mems, tier=e["tier"], structure=e["struct"],
            ))

    ctrs = {g: collections.Counter() for g in elems_by_grp}
    per_id = {}
    vetoes = []
    for c in chroms:
        m_c = {g: by_c_m[c].get(g, []) for g in elems_by_grp}
        if not any(m_c.values()):
            continue
        eff_w = wd.check_and_wait(f"f1_prim_{c}", requested_workers=4, est_mem_per_worker_gib=1.0)
        for o in mod.adjudicate_dual(c, m_c, eff_w):
            g = o["method"]
            per_id[(g, o["element"])] = (o["verdict_sp2"], bool(o["segdup"]))
            if int(o["segdup"]):
                ctrs[g]["segdup"] += 1
            else:
                v = o["verdict_sp2"]
                ctrs[g][v] += 1
                if v == mod.orth.MISMATCH:
                    vetoes.append(o)

    res = {}
    for g, ctr in ctrs.items():
        em, mm = ctr[mod.orth.EMPTY], ctr[mod.orth.MISMATCH]
        adj = em + mm
        st = mod.interval(em, adj)
        res[g] = {
            "confirmed_empty": int(em), "veto_mismatch": int(mm), "adjudicable": int(adj),
            "conserved": int(ctr[mod.orth.CONSERVED]), "complex": int(ctr[mod.orth.COMPLEX]),
            "segdup_masked": int(ctr["segdup"]),
            "precision": round(float(st["fraction"]), 4) if st["fraction"] not in (None, "") else float("nan"),
        }
    return res, per_id, vetoes


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--species", choices=["human", "mouse"], default="human")
    parser.add_argument("--dp-workers", type=int, default=0, help="0=auto from compute_safe_dp_workers")
    args = parser.parse_args()

    ovn.set_single_thread_blas()
    t0 = time.time()
    os.makedirs(os.path.join(V05_DIR, "logs/v08_ovn"), exist_ok=True)
    wd = ovn.make_v08_ovn_watchdog()
    safe_w, mem_g, sw_g = ovn.compute_safe_dp_workers(requested=4)
    dp_w = args.dp_workers if args.dp_workers > 0 else safe_w
    print(f"[F1 {args.species}] nproc={ovn.NPROC}, MemAvail={mem_g}GiB, Swap={sw_g}GiB -> dp_workers={dp_w}", flush=True)

    base_params = json.load(open(os.path.join(V05_DIR, "config/v071_params.json")))
    if args.species == "human":
        chroms, ha, hb = ovn.DEV_CHROMS_H39, ovn.HALF_A_H39, ovn.HALF_B_H39
        out_v071 = os.path.join(V05_DIR, "out_v071")
        erv_pkl = os.path.join(V05_DIR, "../neon/work/erv_fragments.pkl")
        ne_pkl = os.path.join(V05_DIR, "../neon/work/non_erv_insertions.pkl")
        ev_pkl = os.path.join(V05_DIR, "work/v06_ev_h39_wg.pkl")
        fa_path = ovn.HFA
        sd_map = _load_segdups_h39()
        log_pref = os.path.join(V05_DIR, "logs/v08_ovn/f1")
        work_pref = os.path.join(V05_DIR, "work/v08_ovn_f1")
    else:
        chroms, ha, hb = ovn.MM39_CHROMS, ovn.HALF_A_MM, ovn.HALF_B_MM
        out_v071 = os.path.join(V05_DIR, "out_v071_mouse")
        erv_pkl = os.path.join(V05_DIR, "data/mouse/mouse_all_erv.pkl")
        ne_pkl = os.path.join(V05_DIR, "data/mouse/mouse_all_non_erv.pkl")
        ev_pkl = os.path.join(V05_DIR, "work/v07_ev_mm_chr1_3.pkl")
        fa_path = ovn.MFA
        sd_map = {}
        log_pref = os.path.join(V05_DIR, "logs/v08_ovn/mm39_f1")
        work_pref = os.path.join(V05_DIR, "work/v08_ovn_mm39_f1")

    erv_by_chrom = pickle.load(open(erv_pkl, "rb"))
    ne_by_chrom = pickle.load(open(ne_pkl, "rb"))
    ev = pickle.load(open(ev_pkl, "rb"))
    base_elems_by_c, base_seams = ovn.load_v071_baseline(out_v071, chroms, erv_by_chrom)
    fk_map = {f["fkey"]: f for c in chroms for f in erv_by_chrom.get(c, ())}
    fam_counts = ovn.build_fam_counts(erv_by_chrom)
    ev_lite = ovn.build_ev_lite(ev)
    genome_len = sum(ev["chrom_len"].values())

    # 1. Baseline opposite-strand seams (used for BOTH LLR_bnd calibration AND Gate (b) per-seam FDR!)
    print(f"[F1 {args.species}] Computing baseline opposite-strand seams for LLR_bnd calibration & Gate (b)...", flush=True)
    opp_base_tasks = []
    for c in chroms:
        pe_sp = sorted(
            [(int(e["start"]), int(e["end"]), 15.0,
              ("tsd" if e["tier"] == "T1" else ("complete" if e["struct"] in ("5LTR-int-3LTR", "solo_LTR") else "weak")),
              e["element_id"])
             for e in base_elems_by_c[c] if e["peeled"]],
            key=lambda x: x[0],
        )
        pe_fk = {fk for e in base_elems_by_c[c] if e["peeled"] for fk in e["fkeys"]}
        opp_base_tasks.append((c, erv_by_chrom.get(c, []), ne_by_chrom.get(c, []), pe_sp, pe_fk, {}, ev_lite, base_params, fam_counts, ev["chrom_len"].get(c, 100_000_000), genome_len, fa_path))
    opp_base_res = ovn.run_ovn_bounded_pool(_eval_opp_chrom, opp_base_tasks, step=f"f1_opp_base_{args.species}", requested_workers=3, est_mem_per_worker_gib=2.5, watchdog=wd, need_disk_write=False)
    opp_rows_by_c = {}
    base_opp_by_grp = collections.Counter()
    for c, rows_c in opp_base_res:
        opp_rows_by_c[c] = rows_c
        for r in rows_c:
            base_opp_by_grp[r["seam_grp"]] += 1

    # Build LLR_bnd tables (in-sample, halfA, halfB) and log them (Checklist E.4!)
    cal_full = build_boundary_calib(chroms, base_elems_by_c, opp_rows_by_c, fk_map, sd_map, f"{args.species}_full")
    cal_ha = build_boundary_calib(sorted(ha), base_elems_by_c, opp_rows_by_c, fk_map, sd_map, f"{args.species}_halfA")
    cal_hb = build_boundary_calib(sorted(hb), base_elems_by_c, opp_rows_by_c, fk_map, sd_map, f"{args.species}_halfB")
    ovn.atomic_write_json({"full": cal_full, "halfA": cal_ha, "halfB": cal_hb}, f"{work_pref}_bnd_calib.json")
    print("  [F1 LLR_bnd tables (<=0.0 capped)]:", flush=True)
    for lbl, cal in [("full", cal_full), ("halfA", cal_ha), ("halfB", cal_hb)]:
        for st in ("5LTR_int", "int_3LTR"):
            t = cal["tables"][st]
            print(f"    {lbl:5s} {st:8s} (pos={t['n_pos']}, neg={t['n_neg']}): {t['llr_capped']}", flush=True)

    # 2. Run F1 DP in-sample & 2-fold cross-fitted
    bnd_map_in = {c: cal_full for c in chroms}
    bnd_map_xf = {c: (cal_hb if c in ha else cal_ha) for c in chroms}
    res_in = run_f1_dp_mode(f"{args.species}_insample", chroms, erv_by_chrom, ne_by_chrom, ev, base_params, bnd_map_in, fa_path, f"{work_pref}_insample_ckpt", wd, dp_w)
    res_xf = run_f1_dp_mode(f"{args.species}_xfit", chroms, erv_by_chrom, ne_by_chrom, ev, base_params, bnd_map_xf, fa_path, f"{work_pref}_xfit_ckpt", wd, dp_w)

    # 3. Run null-calibrated recurrence + E3 on top of F1 (cross-fit output)
    print(f"[F1 {args.species}] Running null-calibrated recurrence & E3 on top of F1 (cross-fit)...", flush=True)
    f1_int_cands, rec_keys_nc, rec_keys_43, k_model_map = run_null_calibrated_recurrence_and_e3_on_f1(res_xf, chroms, erv_by_chrom, ne_by_chrom, ev, fa_path)
    rec_key_signatures = set()
    for rk in rec_keys_nc:
        rec_key_signatures.add((rk["host_model"], rk["ltr_model"], rk["rel_orient"], rk["med_cons_pos"]))

    def _is_recurrent_key(hm, lm, ro, cpos):
        for k_hm, k_lm, k_ro, k_pos in rec_key_signatures:
            if hm == k_hm and lm == k_lm and ro == k_ro and abs(cpos - k_pos) <= 25.0:
                return True
        return False

    # Write recurrent keys table with all 5 descriptive evidence columns
    df_rk = pd.DataFrame([{k: v for k, v in r.items() if k not in ("member_cids", "member_child_fkeys")} for r in rec_keys_nc])
    ovn.atomic_write_tsv(df_rk, f"{log_pref}_recurrent_keys.tsv")
    ovn.atomic_write_json({
        "n_internal_ltrs_in_cont_int_int": len(f1_int_cands),
        "n_from_f1_skip": sum(1 for r in f1_int_cands if r["from_f1_skip"]),
        "n_keys_null_calibrated": len(rec_keys_nc),
        "n_keys_registered_4_3": len(rec_keys_43),
        "keys_null_calibrated": [{k: v for k, v in r.items() if k not in ("member_cids", "member_child_fkeys")} for r in rec_keys_nc],
        "keys_registered_4_3": [{k: v for k, v in r.items() if k not in ("member_cids", "member_child_fkeys")} for r in rec_keys_43],
    }, f"{log_pref}_e3_on_f1.json")

    # 4. Exact opposite-strand DP null for F1 new joins
    print(f"[F1 {args.species}] Running exact opposite-strand DP null for F1 new joins...", flush=True)
    opp_f1_tasks = [
        (c, erv_by_chrom.get(c, []), base_elems_by_c[c], ne_by_chrom.get(c, []),
         ev.get("x2_by_chrom", {}).get(c, []), ev_lite, base_params,
         bnd_map_in[c], bnd_map_xf[c], fam_counts, ev["chrom_len"].get(c, 100_000_000), genome_len, fa_path)
        for c in chroms
    ]
    opp_f1_res = ovn.run_ovn_bounded_pool(_opp_f1_new_joins_worker, opp_f1_tasks, step=f"f1_opp_dp_{args.species}", requested_workers=3, est_mem_per_worker_gib=2.5, watchdog=wd, need_disk_write=False)

    opp_ev_all = {"insample": [], "xfit": []}
    opp_pairs_tested = 0
    for _, rc in opp_f1_res:
        opp_pairs_tested += rc["pairs_tested"]
        opp_ev_all["insample"].extend(rc["opp_events"]["insample"])
        opp_ev_all["xfit"].extend(rc["opp_events"]["xfit"])

    def _classify_opp_group(ev_row):
        if ev_row["is_later_insertion"]:
            return "later_insertion"
        if _is_recurrent_key(ev_row["host_model"], ev_row["ltr_model"], ev_row["rel_orient"], ev_row["cons_pos"]):
            return "recurrent"
        return "unresolved"

    # 5. Diff F1 vs v0.7.1, classify every changed component into Decision 2 groups, audit invariance & lost completes
    fasta = IndexedFasta(fa_path)
    x2_by_c = ev.get("x2_by_chrom", {})

    def _analyze_mode(mode_name, res_m, opp_list):
        mode_seams = {}
        mode_elems = []
        for c in chroms:
            for r in res_m[c]["evidence"]:
                if r["decision"] == "joined":
                    mode_seams[(r["fragment_a"], r["fragment_b"])] = {
                        "chrom": c, "strand": r["strand"], "seam_type": r["seam_type"],
                        "score": float(r["score"]), "eff_class": fk_map[r["fragment_a"]]["eff_class"] if r["fragment_a"] in fk_map else "other",
                        "support_sources": r.get("support_sources", ""),
                    }
            mode_elems.extend(e for e in res_m[c]["elements"] if e["struct"] != "non_ERV")

        base_elems = [e for c in chroms for e in base_elems_by_c[c]]
        base_fkt = {tuple(sorted(e["fkeys"])): e for e in base_elems}
        mode_fkt = {tuple(sorted(e["fkeys"])): e for e in mode_elems}
        new_sm_keys = set(mode_seams) - set(base_seams)
        lost_sm_keys = set(base_seams) - set(mode_seams)

        # Connected components of changed partitions
        chg_b = [e for k, e in base_fkt.items() if k not in mode_fkt]
        chg_m = [e for k, e in mode_fkt.items() if k not in base_fkt]
        fk_b = {fk: e for e in chg_b for fk in e["fkeys"]}
        fk_m = {fk: e for e in chg_m for fk in e["fkeys"]}
        vis = set()
        comps = []
        n_unexplained = 0
        for fk0 in sorted(set(fk_b) | set(fk_m)):
            if fk0 in vis:
                continue
            q = [fk0]; cf = set(); cb = []; cm = []; sb = set(); sm_s = set()
            while q:
                fk = q.pop()
                if fk in cf:
                    continue
                cf.add(fk)
                eb = fk_b.get(fk)
                if eb and eb["fkeys"] not in sb:
                    sb.add(eb["fkeys"]); cb.append(eb); q.extend(eb["fkeys"])
                em = fk_m.get(fk)
                if em and em["fkeys"] not in sm_s:
                    sm_s.add(em["fkeys"]); cm.append(em); q.extend(em["fkeys"])
            vis |= cf
            # Check if this component is touched by an F1 skip-internal-LTR edge or bracketed LTR
            has_f1_skip = any(bool(e.get("f1_skipped_ltr_fkeys")) for e in cm)
            # Also check if any pair of same-model internal frags in cf spans an LTR with |m|<=50
            cfr_l = [fk_map[fk] for fk in cf if fk in fk_map]
            has_bracket_m50 = has_f1_skip
            if not has_bracket_m50:
                ints_c = [f for f in cfr_l if f["part"] == "internal"]
                ltrs_c = [f for f in cfr_l if f["part"] == "LTR"]
                for a_f in ints_c:
                    for b_f in ints_c:
                        if a_f["fkey"] != b_f["fkey"] and a_f["frame_model"] == b_f["frame_model"] and a_f["strand"] == b_f["strand"]:
                            if abs(b_f["cons_start"] - a_f["cons_end"] - 1) <= 50 and ltrs_c:
                                has_bracket_m50 = True
                                break
                    if has_bracket_m50:
                        break
            if not has_bracket_m50:
                n_unexplained += 1

            # Classify component into Decision 2 group via its skipped/middle LTR
            sk_lfks = [fk for e in cm for fk in e.get("f1_skipped_ltr_fkeys", ())]
            if not sk_lfks:
                # Fallback: solo_LTR inside cm that was formerly 5LTR/3LTR in cb
                for e in cm:
                    if e["struct"] == "solo_LTR":
                        sk_lfks.extend(e["fkeys"])
            grp_label = "unresolved"
            ltr_info = {"ltr_model": "", "ltr_div": float("nan"), "host_model": "", "host_div_max": float("nan"), "own_tsd": False, "cons_pos": float("nan"), "rel_orient": "same"}
            if sk_lfks:
                l_frags = [fk_map[k] for k in dict.fromkeys(sk_lfks) if k in fk_map]
                if l_frags:
                    c_ch = l_frags[0]["chrom"]
                    ls0, le0 = min(f["start"] for f in l_frags), max(f["end"] for f in l_frags)
                    l_div = sum(f["div"] * (f["end"] - f["start"] + 1) for f in l_frags) / max(1, sum(f["end"] - f["start"] + 1 for f in l_frags))
                    w5l, w3l = rec03.outer_wear(l_frags, ("LTR_unknown",) * len(l_frags), l_frags[0]["strand"])
                    own_t = False
                    if max(w5l, w3l) <= 35:
                        kf = rec03._get_fam_tsd_k(ev, l_frags[0])
                        t0 = check_erv_tsd(fasta, c_ch, ls0, le0, compute_null=False)
                        ft, fe = rec03._eval_fam_tsd(fasta, c_ch, ls0, le0, w5l, w3l, t0, kf, max_wear_4=15, fix_k4=True)
                        own_t = bool(ft or fe)
                    # Find host element containing skipped LTR
                    host_el = max([e for e in cm if "int" in e["roles"]], key=lambda x: len(x["fkeys"]), default=None)
                    h_ints = [fk_map[k] for k, rl in zip(host_el["fkeys"], host_el["roles"]) if rl == "int" and k in fk_map] if host_el else []
                    h_dmax = max((f["div"] for f in h_ints), default=0.0)
                    hm = h_ints[0]["frame_model"] if h_ints else ""
                    cpos = float("nan")
                    for fa_, fb_ in zip(h_ints[:-1], h_ints[1:]):
                        if fa_["frame_model"] == fb_["frame_model"] and abs(fb_["cons_start"] - fa_["cons_end"] - 1) <= 50:
                            cpos = 0.5 * (fa_["cons_end"] + fb_["cons_start"])
                            hm = fa_["frame_model"]
                            h_dmax = max(fa_["div"], fb_["div"])
                            break
                    ro = "same" if (host_el and l_frags[0]["strand"] == host_el["strand"]) else "opp"
                    ltr_info = {"ltr_model": l_frags[0]["frame_model"], "ltr_div": round(l_div, 2), "host_model": hm, "host_div_max": round(h_dmax, 2), "own_tsd": own_t, "cons_pos": cpos, "rel_orient": ro}
                    if own_t or (h_dmax - l_div) > base_params["div_peel_tol"]:
                        grp_label = "later_insertion"
                    elif not math.isnan(cpos) and _is_recurrent_key(hm, l_frags[0]["frame_model"], ro, cpos):
                        grp_label = "recurrent"
                    else:
                        grp_label = "unresolved"

            # Count new seams inside this component
            comp_new_seams = [k for k in new_sm_keys if k[0] in cf and k[1] in cf]
            comps.append({
                "fks": cf, "cb": cb, "cm": cm, "group": grp_label,
                "has_bracket_m50": has_bracket_m50, "new_seams": comp_new_seams,
                "ltr_info": ltr_info,
            })

        # Pre-demotion tier invariance check on unchanged elements
        tier_chg_unch = 0
        tier_chg_unch_unexplained = 0
        all_chg_fks = {fk for cp in comps for fk in cp["fks"]}
        for k in (set(base_fkt) & set(mode_fkt)):
            eb, em = base_fkt[k], mode_fkt[k]
            if eb["tier_pre_demotion"] != em["tier"]:
                tier_chg_unch += 1
                # Check if margin crossed 2.0 (normal DP cluster competition)
                if not ((eb["margin"] < 2.0) != (em["margin"] < 2.0)):
                    tier_chg_unch_unexplained += 1

        # Lost complete elements (v0.7.1 5LTR-int-3LTR broken or demoted pre-demotion T1-T3 -> T4)
        base_comp = {k: e for k, e in base_fkt.items() if e["struct"] == "5LTR-int-3LTR"}
        mode_comp = {k: e for k, e in mode_fkt.items() if e["struct"] == "5LTR-int-3LTR"}
        # Touched completes: v0.7.1 completes participating in a changed component OR with tier change
        comp_by_fk = {fk: cp for cp in comps for fk in cp["fks"]}
        lost_comp_records = []
        n_touched_comp = 0
        for k, eb in base_comp.items():
            em = mode_fkt.get(k)
            touched = (em is None) or (em["struct"] != "5LTR-int-3LTR") or (eb["tier_pre_demotion"] != em["tier"])
            if not touched:
                continue
            n_touched_comp += 1
            eff = None
            if em is None or em["struct"] != "5LTR-int-3LTR":
                eff = "broken_lost_complete"
            elif eb["tier_pre_demotion"] in ("T1", "T2", "T3") and em["tier"] == "T4":
                eff = "demoted_T1_T3_to_T4"
            if eff is None:
                continue
            # Check outer TSD & X2 (reported separately!)
            c_ch = eb["chrom"]
            ef = [fk_map[fk] for fk in eb["fkeys"] if fk in fk_map]
            l5 = [fk_map[fk] for fk, rl in zip(eb["fkeys"], eb["roles"]) if rl == "5LTR" and fk in fk_map]
            l3 = [fk_map[fk] for fk, rl in zip(eb["fkeys"], eb["roles"]) if rl == "3LTR" and fk in fk_map]
            has_tsd = False
            has_x2 = False
            if l5 and l3:
                w5, w3 = rec03.outer_wear(ef, eb["roles"], eb["strand"])
                if max(w5, w3) <= 35:
                    kf = rec03._get_fam_tsd_k(ev, l5[0])
                    t0 = check_erv_tsd(fasta, c_ch, eb["start"], eb["end"], compute_null=False)
                    ft, fe = rec03._eval_fam_tsd(fasta, c_ch, eb["start"], eb["end"], w5, w3, t0, kf, max_wear_4=15, fix_k4=True)
                    has_tsd = bool(ft or fe)
                x2l = x2_by_c.get(c_ch, [])
                x2s = [x["start"] for x in x2l]
                x2h = rec03.find_matching_x2(x2l, x2s, (min(f["start"] for f in l5), max(f["end"] for f in l5)), (min(f["start"] for f in l3), max(f["end"] for f in l3)))
                has_x2 = bool(x2h is not None)
            cp_hit = next((comp_by_fk[fk] for fk in eb["fkeys"] if fk in comp_by_fk), None)
            lost_comp_records.append({
                "element_id": eb["element_id"], "chrom": c_ch, "start": eb["start"], "end": eb["end"],
                "strand": eb["strand"], "struct": eb["struct"], "tier": eb["tier_pre_demotion"],
                "fkeys": eb["fkeys"], "effect": eff, "has_outer_tsd": has_tsd, "has_x2": has_x2,
                "group": cp_hit["group"] if cp_hit else "unchanged_partition_demoted",
                "erv_class": CLASS_MAP.get(eb["eff_class"], "other"),
            })

        # Rejoined proviruses (mode elements in changed components containing at least one new seam)
        rejoined_by_grp = collections.defaultdict(list)
        rejoined_all = []
        changed_table_rows = []
        for cp in comps:
            g = cp["group"]
            rejoined_in_cp = [e for e in cp["cm"] if "int" in e["roles"] and any((a, b) in new_sm_keys for a, b in zip(e["fkeys"][:-1], e["fkeys"][1:]))]
            for e in rejoined_in_cp:
                rejoined_by_grp[g].append(e)
                rejoined_all.append(e)
            ts = min(e["start"] for e in cp["cb"] + cp["cm"])
            te = max(e["end"] for e in cp["cb"] + cp["cm"])
            rep = (cp["cm"] + cp["cb"])[0]
            changed_table_rows.append({
                "mode": mode_name, "group": g,
                "igv_coords_2kb": f"{rep['chrom']}:{max(1, ts - 2000)}-{te + 2000}",
                "chrom": rep["chrom"], "start": ts, "end": te, "strand": rep["strand"],
                "erv_class": CLASS_MAP.get(rep["eff_class"], "other"),
                "v071_structs": ";".join(f"{e['struct']}({e['tier']})" for e in cp["cb"]),
                "f1_structs": ";".join(f"{e['struct']}({e['tier']})" for e in cp["cm"]),
                "n_new_seams": len(cp["new_seams"]),
                "host_model": cp["ltr_info"]["host_model"], "ltr_model": cp["ltr_info"]["ltr_model"],
                "ltr_own_tsd": cp["ltr_info"]["own_tsd"], "ltr_div": cp["ltr_info"]["ltr_div"],
                "host_div_max": cp["ltr_info"]["host_div_max"],
                "false_complete_removed": int(sum(1 for e in cp["cb"] if e["struct"] == "5LTR-int-3LTR") > sum(1 for e in cp["cm"] if e["struct"] == "5LTR-int-3LTR")),
                "rejoined_to_complete": int(any(e["struct"] == "5LTR-int-3LTR" for e in rejoined_in_cp)),
            })

        # Primate adjudication (human only) on rejoined elements + lost complete elements
        prim_rejoined = {}
        prim_lost_map = {}
        vetoes = []
        if args.species == "human":
            p_in = {"all_rejoined": rejoined_all}
            for g in ("later_insertion", "recurrent", "unresolved"):
                p_in[f"rejoined_{g}"] = rejoined_by_grp[g]
            p_in["lost_v071_comp"] = lost_comp_records
            prim_rejoined, prim_per_id, vetoes = run_primate_on_elements(p_in, chroms, erv_by_chrom, wd)
            for lc in lost_comp_records:
                v2, sdm = prim_per_id.get(("lost_v071_comp", lc["element_id"]), ("not_evaluated", False))
                lc["primate_verdict_sp2"] = v2
                lc["has_primate_empty"] = bool((not sdm) and v2 == "Single_Insertion_Empty_Site")
        else:
            for lc in lost_comp_records:
                lc["primate_verdict_sp2"] = "na_mouse"
                lc["has_primate_empty"] = False

        # Per-group & overall Gates (a-e)
        opp_by_grp = collections.defaultdict(list)
        for ev_o in opp_list:
            opp_by_grp[_classify_opp_group(ev_o)].append(ev_o)

        new_seams_by_grp = collections.Counter()
        for cp in comps:
            new_seams_by_grp[cp["group"]] += len(cp["new_seams"])

        # Overall per-seam-type FDR delta vs v0.7.1 (Gate b)
        base_sm_grp = collections.Counter(_seam_grp(v["seam_type"]) for v in base_seams.values())
        mode_sm_grp = collections.Counter(_seam_grp(v["seam_type"]) for v in mode_seams.values())
        opp_new_sm_grp = collections.Counter(ev_o["seam_grp"] for ev_o in opp_list)
        per_seam_fdr = {}
        max_delta_pp = -999.0
        for sg in ("int_int", "LTR-int", "LTR_LTR"):
            bm = opp_same_metrics(base_opp_by_grp[sg], base_sm_grp[sg])
            mm = opp_same_metrics(base_opp_by_grp[sg] + opp_new_sm_grp[sg], mode_sm_grp[sg])
            dpp = round((mm["fdr_est"] - bm["fdr_est"]) * 100.0, 4) if not math.isnan(mm["fdr_est"]) else 0.0
            max_delta_pp = max(max_delta_pp, dpp)
            per_seam_fdr[sg] = {"v071": bm, "f1": mm, "delta_pp": dpp}

        gates_by_grp = {}
        for g in ("overall", "later_insertion", "recurrent", "unresolved"):
            n_same_g = len(new_sm_keys) if g == "overall" else new_seams_by_grp[g]
            n_opp_g = len(opp_list) if g == "overall" else len(opp_by_grp[g])
            fdr_g = opp_same_metrics(n_opp_g, n_same_g)
            g_a = bool(n_same_g > 0 and not math.isnan(fdr_g["cp_hi95"]) and fdr_g["cp_hi95"] <= 0.05)
            g_b = bool(max_delta_pp <= 0.5)
            p_key = "all_rejoined" if g == "overall" else f"rejoined_{g}"
            n_veto_g = prim_rejoined.get(p_key, {}).get("veto_mismatch", 0) if args.species == "human" else 0
            g_c = bool(n_veto_g == 0)
            lc_g = lost_comp_records if g == "overall" else [x for x in lost_comp_records if x["group"] == g]
            lc_broken_g = [x for x in lc_g if x["effect"] == "broken_lost_complete"]
            # Gate (d): independent support = outer TSD or primate empty site (X2 reported separately!)
            n_lost_indep = sum(1 for x in lc_broken_g if x["has_outer_tsd"] or x["has_primate_empty"])
            n_lost_x2_only = sum(1 for x in lc_broken_g if x["has_x2"] and not (x["has_outer_tsd"] or x["has_primate_empty"]))
            denom_touched = max(1, n_touched_comp) if g == "overall" else max(1, len(lc_g))
            rate_d_touched = n_lost_indep / denom_touched
            rate_d_all = n_lost_indep / max(1, len(base_comp))
            g_d = bool(rate_d_touched <= 0.01)
            g_e = bool(n_unexplained == 0 and tier_chg_unch_unexplained == 0)
            gates_by_grp[g] = {
                "n_new_joins": n_same_g, "n_opp_joins": n_opp_g, "opp_fdr": fdr_g,
                "gate_a_opp_fdr_u95_le_5pct": g_a,
                "gate_b_per_seam_delta_le_0_5pp": g_b, "max_per_seam_delta_pp": max_delta_pp,
                "gate_c_zero_primate_vetoes": g_c, "primate_rejoined": prim_rejoined.get(p_key, {}),
                "lost_complete_broken_n": len(lc_broken_g),
                "lost_complete_indep_tsd_or_primate_n": n_lost_indep,
                "lost_complete_x2_only_n": n_lost_x2_only,
                "touched_complete_denom": n_touched_comp if g == "overall" else len(lc_g),
                "all_complete_denom": len(base_comp),
                "rate_lost_indep_over_touched": round(rate_d_touched, 5),
                "rate_lost_indep_over_all": round(rate_d_all, 5),
                "gate_d_lost_indep_le_1pct": g_d,
                "gate_e_zero_unexplained_outside": g_e,
                "pass_all_gates": bool(g_a and g_b and g_c and g_d and g_e),
            }

        # Outer TSD of rejoined complete proviruses vs matched unchanged completes & opp-strand controls
        rejoined_comp = [e for e in rejoined_all if e["struct"] == "5LTR-int-3LTR"]
        unch_comp = [e for k, e in base_comp.items() if k in mode_comp]
        tsd_rejoined = ovn.eval_outer_tsd_elements(rejoined_comp, chroms, erv_by_chrom, ev, fa_path)
        tsd_rejoined["matched_unchanged_v071_complete"] = ovn.eval_outer_tsd_matched_unchanged(rejoined_comp, unch_comp, chroms, erv_by_chrom, ev, fa_path)
        opp_elig = [x for x in opp_list if x["outer_tsd_elig"]]
        tsd_rejoined["opp_dp_selection_matched_null"] = {
            "elig_n_wear_le35": len(opp_elig),
            "tight": sum(1 for x in opp_elig if x["outer_tsd_tight"]),
            "exact": sum(1 for x in opp_elig if x["outer_tsd_exact"]),
            "tight_rate": round(sum(1 for x in opp_elig if x["outer_tsd_tight"]) / max(1, len(opp_elig)), 4) if opp_elig else float("nan"),
            "exact_rate": round(sum(1 for x in opp_elig if x["outer_tsd_exact"]) / max(1, len(opp_elig)), 4) if opp_elig else float("nan"),
        }

        return {
            "mode": mode_name,
            "new_joins_total": len(new_sm_keys), "lost_joins_total": len(lost_sm_keys),
            "new_joins_by_seam_type": dict(collections.Counter(_seam_grp(mode_seams[k]["seam_type"]) for k in new_sm_keys)),
            "changed_components_total": len(comps),
            "components_by_group": dict(collections.Counter(cp["group"] for cp in comps)),
            "unexplained_outside_touched_partitions": n_unexplained,
            "tier_changes_unchanged_total": tier_chg_unch,
            "tier_changes_unchanged_unexplained": tier_chg_unch_unexplained,
            "complete_v071": len(base_comp), "complete_mode": len(mode_comp),
            "rejoined_proviruses_total": len(rejoined_all),
            "rejoined_to_complete_total": len(rejoined_comp),
            "false_completes_removed": sum(r["false_complete_removed"] for r in changed_table_rows),
            "per_seam_type_fdr": per_seam_fdr,
            "gates": gates_by_grp,
            "outer_tsd_rejoined_complete": tsd_rejoined,
            "primate_vetoes": vetoes,
        }, changed_table_rows, mode_fkt

    sum_in, rows_in, fkt_in = _analyze_mode("f1_insample", res_in, opp_ev_all["insample"])
    sum_xf, rows_xf, fkt_xf = _analyze_mode("f1_xfit", res_xf, opp_ev_all["xfit"])

    # 6. Evaluation-only recovery (human only: 3 named + 15 chat + 44 split singles — NEVER tuned on!)
    eval_rec = {}
    if args.species == "human":
        def _eval_recovery(fkt_m):
            m_elems = list(fkt_m.values())
            def _is_rejoined_span(c, s, e):
                # Check if an internal-bearing element in mode spans across the middle of [s, e] with >=2 int frags
                mid = 0.5 * (s + e)
                for el in m_elems:
                    if el["chrom"] == c and el["start"] <= mid <= el["end"] and sum(1 for r in el["roles"] if r == "int") >= 2:
                        if el["start"] <= s + 2500 and el["end"] >= e - 2500:
                            return True, el["struct"], el["tier"]
                return False, "", ""

            # 3 named cases
            named3 = [
                ("chr3", 84186960, 84193404, "chr3_HERVH"),
                ("chr5", 87510331, 87520375, "chr5_HERVK9"),
                ("chr11", 3237153, 3246906, "chr11_MER4B"),
            ]
            n3_out = {}
            for nc, ns, ne, nm in named3:
                ok, st, tr = _is_rejoined_span(nc, ns, ne)
                n3_out[nm] = {"rejoined": ok, "struct": st, "tier": tr}

            # 15 chat cases
            chat15 = pd.read_csv(os.path.join(V05_DIR, "logs/v08_feas/eval_only/eval_only_internal_ltr_chat15.tsv"), sep="\t", comment="#")
            c15_rec = 0
            for r in chat15.itertuples(index=False):
                ch, se = str(r.igv).split(":")
                s_, e_ = [int(x) for x in se.split("-")]
                ok, _, _ = _is_rejoined_span(ch, s_ + 2000, e_ - 2000)
                c15_rec += int(ok)

            # 44 split singles from e2_tandems
            res_e2 = {c: pickle.load(open(os.path.join(V05_DIR, f"work/v08_feas_e2_ckpt/{c}.pkl"), "rb")) for c in chroms}
            sp44_n = sp44_rec = 0
            for c in chroms:
                for t in res_e2[c]["shared_tandems"]:
                    ia = [fk_map[k] for k, rl in zip(t["a_fkeys"], t["a_roles"]) if rl == "int" and k in fk_map]
                    ib = [fk_map[k] for k, rl in zip(t["b_fkeys"], t["b_roles"]) if rl == "int" and k in fk_map]
                    if ia and ib and ia[-1]["frame_model"] == ib[0]["frame_model"] and ib[0]["cons_start"] >= ia[-1]["cons_end"] - 200:
                        sp44_n += 1
                        # Rejoined if ia[-1] and ib[0] are now in the SAME element!
                        fa_k, fb_k = ia[-1]["fkey"], ib[0]["fkey"]
                        if any(fa_k in k_m and fb_k in k_m for k_m in fkt_m):
                            sp44_rec += 1
            return {
                "named3": n3_out,
                "named3_recovered": sum(1 for v in n3_out.values() if v["rejoined"]),
                "chat15_recovered": c15_rec, "chat15_total": int(len(chat15)),
                "split44_recovered": sp44_rec, "split44_total": sp44_n,
            }

        eval_rec = {"insample": _eval_recovery(fkt_in), "xfit": _eval_recovery(fkt_xf)}

    # Write changed elements & gate summary tables
    ovn.atomic_write_tsv(pd.DataFrame(rows_xf + rows_in), f"{log_pref}_changed_elements.tsv")
    gate_rows = []
    for m_lbl, m_sum in [("xfit", sum_xf), ("insample", sum_in)]:
        for g, gd in m_sum["gates"].items():
            gate_rows.append({
                "mode": m_lbl, "group": g,
                "n_new_joins": gd["n_new_joins"], "n_opp_joins": gd["n_opp_joins"],
                "opp_fdr_est": gd["opp_fdr"]["fdr_est"], "opp_fdr_cp_u95": gd["opp_fdr"]["cp_hi95"],
                "gate_a": gd["gate_a_opp_fdr_u95_le_5pct"],
                "max_per_seam_delta_pp": gd["max_per_seam_delta_pp"], "gate_b": gd["gate_b_per_seam_delta_le_0_5pp"],
                "primate_vetoes": gd["primate_rejoined"].get("veto_mismatch", 0), "gate_c": gd["gate_c_zero_primate_vetoes"],
                "lost_broken": gd["lost_complete_broken_n"], "lost_indep_tsd_prim": gd["lost_complete_indep_tsd_or_primate_n"],
                "lost_x2_only": gd["lost_complete_x2_only_n"], "rate_lost_touched": gd["rate_lost_indep_over_touched"],
                "gate_d": gd["gate_d_lost_indep_le_1pct"], "gate_e": gd["gate_e_zero_unexplained_outside"],
                "pass_all_gates": gd["pass_all_gates"],
            })
    ovn.atomic_write_tsv(pd.DataFrame(gate_rows), f"{log_pref}_gates.tsv")

    fasta.close()
    summary = {
        "species": args.species, "chroms": chroms, "runtime_s": round(time.time() - t0, 2),
        "opp_dp_pairs_tested": opp_pairs_tested,
        "bnd_calib_full": cal_full, "bnd_calib_halfA": cal_ha, "bnd_calib_halfB": cal_hb,
        "insample": sum_in, "xfit": sum_xf,
        "eval_only_recovery": eval_rec,
        "passing_groups_xfit": [g for g in ("later_insertion", "recurrent", "unresolved") if sum_xf["gates"][g]["pass_all_gates"]],
        "overall_pass_xfit": sum_xf["gates"]["overall"]["pass_all_gates"],
    }
    ovn.atomic_write_json(summary, f"{log_pref}_summary.json")
    print("\n=== F1 SUMMARY (CROSS-FIT GATES) ===")
    print(json.dumps({
        "overall_pass_xfit": summary["overall_pass_xfit"],
        "passing_groups_xfit": summary["passing_groups_xfit"],
        "xfit_gates": sum_xf["gates"],
        "insample_gates": sum_in["gates"],
        "eval_only_recovery": eval_rec,
        "outer_tsd_xfit": sum_xf["outer_tsd_rejoined_complete"],
    }, indent=2))


if __name__ == "__main__":
    main()
