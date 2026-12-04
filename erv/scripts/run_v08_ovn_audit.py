#!/usr/bin/env python3
"""
TEjoiner-ERV v0.8 Overnight — Block 3: Short Circularity Audit (3a, 3b, 3c, 3e).
(Note: 3b FINAL_EXAM_PROTOCOL_mouse.md and 3d audit_3d_domain_profiles.json are
separate standalone artifacts.)

Parts:
  3a (C1): TSD bonus ablation on h39_dev (w_end_tsd_tight=0, w_end_tsd_std=0,
           everything else frozen v0.7.1). Measures complete-element changes and
           outer-TSD rate vs shifted-flank null and selection-matched opp-strand
           controls, with vs without the TSD bonus.
  3b (C3): Rebuilds fdr_lookup_v05.json strictly on halfA and strictly on halfB
           using the frozen Task-1 opposite-strand FDR procedure (including
           cross_compat|all), cross-applies halfA -> halfB and halfB -> halfA on
           h39_dev, and reports exact tier assignment changes.
  3c (C4): Re-derives T4_margin, T4_min_seam (confirming both are fixed design
           constants in 02_calibrate_params.py:700-701), and the 5%-FDR score
           cutoffs (fdr_t4_threshold=0.05) on halfA vs halfB, reporting exact
           halfA <-> halfB tier confusion matrix & stability (plus sensitivity to
           using fdr_u95 <= 0.05 and quantile-derived margin/min_seam).
  3e (E3): Amended E3 TSD check excluding TSDs identical across a key's loci
           (oriented on host transcription strand -> ancestral_shared_tsd motif).
           Compares registered vs amended TSD check on human h39_dev and mouse
           mm39 chr1-3 ONLY.
"""

import argparse
import bisect
import collections
import json
import math
import os
import pickle
import random
import sys
import time
import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import beta as beta_dist

V05_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(os.path.dirname(V05_DIR))
sys.path.insert(0, os.path.join(V05_DIR, "scripts"))

import v08_ovn_common as ovn
from seq_utils import IndexedFasta, revcomp, check_erv_tsd, check_ltr_self_tsd, check_non_erv_tsd
from scoring import evaluate_seam

rec03 = ovn.rec03
get_structure = rec03.get_structure
lookup_seam_fdr = rec03.lookup_seam_fdr

SCORE_BINS = [
    (-1e9, 0.0, "<0"),
    (0.0, 1.0, "0..1"),
    (1.0, 2.0, "1..2"),
    (2.0, 3.0, "2..3"),
    (3.0, 4.0, "3..4"),
    (4.0, 6.0, "4..6"),
    (6.0, 8.0, "6..8"),
    (8.0, 1e9, ">=8"),
]


def score_bin_label(val):
    for lo, hi, lbl in SCORE_BINS:
        if lo <= val < hi:
            return lbl
    return SCORE_BINS[-1][2]


def fdr_stats_task1(n_opp, n_same):
    if n_same <= 0:
        return (1.0 if n_opp > 0 else None), (1.0 if n_opp > 0 else None)
    fdr = min(1.0, n_opp / n_same)
    p95 = float(beta_dist.ppf(0.95, n_opp + 1, n_same))
    u95 = 1.0 if p95 >= 0.5 else min(1.0, p95 / (1.0 - p95))
    return round(fdr, 4), round(u95, 4)


# ==============================================================================
# PART 3a (C1): TSD BONUS ABLATION
# ==============================================================================

def _c1_dp_worker(task):
    ovn.set_single_thread_blas()
    ckpt_pkl, ckpt_done, args_tuple = task
    res = rec03.process_chromosome(args_tuple)
    c_name = res["chrom"]
    slim_elems = [
        {
            "chrom": c_name, "start": int(e["start"]), "end": int(e["end"]),
            "strand": e["strand"], "struct": get_structure(e["roles"], e["frags"]),
            "eff_class": e["eff_class"], "tier": e["tier"], "tier_reason": e.get("tier_reason", ""),
            "score": float(e["score"]), "margin": float(e["margin"]),
            "fkeys": tuple(f["fkey"] for f in e["frags"]),
            "roles": tuple(e["roles"]),
            "families": ";".join(dict.fromkeys(f["frame_model"] for f in e["frags"])),
            "peeled": int(e.get("peel_round", 0)) > 0,
        }
        for e in res["elements"]
    ]
    out = {"chrom": c_name, "runtime_s": res["runtime_s"], "elements": slim_elems}
    tmp = ckpt_pkl + ".tmp"
    with open(tmp, "wb") as fh:
        pickle.dump(out, fh, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(tmp, ckpt_pkl)
    with open(ckpt_done, "w") as fh:
        fh.write("ok\n")
    return c_name, res["runtime_s"], len(slim_elems)


def eval_opp_strand_ltr_pair_control(comp_elems, chroms, erv_by_chrom, ev, fa_path, seed=42):
    """
    Selection-matched opposite-strand outer-TSD control:
    For each complete element (wear_max <= 35, eff_class, k_fam), draw a matched
    opposite-strand LTR pair (L_left, L_right) on the same chrom with opposite strands,
    same eff_class, span 1000..15000 bp, and wear_max <= 35, and evaluate exact
    family-length outer TSD rate (representing the null outer-TSD rate of unrelated
    two-LTR spans without vs with a TSD selection bonus).
    """
    rng = random.Random(seed)
    fk_meta = {f["fkey"]: f for c in chroms for f in erv_by_chrom.get(c, ())}
    # Collect candidate opposite-strand LTR pairs per (chrom, eff_class, k_fam)
    pool = collections.defaultdict(list)
    for c in chroms:
        ltrs = [f for f in erv_by_chrom.get(c, ()) if not f["is_non_erv"] and f["part"] == "LTR"]
        ltrs.sort(key=lambda x: (x["start"], x["end"]))
        n = len(ltrs)
        for i in range(n):
            fl = ltrs[i]
            w5 = max(0, fl["cons_start"] - 1) if fl["strand"] == "+" else max(0, fl["frame_model_len"] - fl["cons_end"])
            if w5 > 35:
                continue
            for j in range(i + 1, n):
                fr = ltrs[j]
                span = fr["end"] - fl["start"] + 1
                if span > 15000:
                    break
                if span < 1000:
                    continue
                if fr["strand"] == fl["strand"] or fr["eff_class"] != fl["eff_class"]:
                    continue
                w3 = max(0, fr["frame_model_len"] - fr["cons_end"]) if fr["strand"] == "+" else max(0, fr["cons_start"] - 1)
                if w3 > 35:
                    continue
                kf = rec03._get_fam_tsd_k(ev, fl)
                pool[(c, fl["eff_class"], kf)].append((c, fl["start"], fr["end"], w5, w3, kf))
                if len(pool[(c, fl["eff_class"], kf)]) >= 400:
                    break

    fasta = IndexedFasta(fa_path)
    n_matched = n_tight = n_exact = 0
    for e in comp_elems:
        c = e["chrom"]
        efrags = [fk_meta[k] for k in e["fkeys"] if k in fk_meta]
        roles = e["roles"]
        l5 = [fk_meta[k] for k, rl in zip(e["fkeys"], roles) if rl == "5LTR" and k in fk_meta]
        if not l5:
            continue
        w5, w3 = rec03.outer_wear(efrags, roles, e["strand"])
        if max(w5, w3) > 35:
            continue
        kf = rec03._get_fam_tsd_k(ev, l5[0])
        cands = pool.get((c, e["eff_class"], kf))
        if not cands:
            continue
        cc, ss, ee, cw5, cw3, ckf = rng.choice(cands)
        clen = fasta.chrom_len(cc)
        if ss < 170 or ee > clen - 170:
            continue
        tsd = check_erv_tsd(fasta, cc, ss, ee, compute_null=False)
        ft, fe = rec03._eval_fam_tsd(fasta, cc, ss, ee, cw5, cw3, tsd, ckf, max_wear_4=15, fix_k4=True)
        n_matched += 1
        n_tight += int(ft)
        n_exact += int(fe)
    fasta.close()
    return {
        "n_matched": n_matched,
        "opp_tight": n_tight,
        "opp_tight_rate": round(n_tight / max(1, n_matched), 4),
        "opp_exact": n_exact,
        "opp_exact_rate": round(n_exact / max(1, n_matched), 4),
    }


def run_part_3a_c1(wd, dp_workers):
    print("\n=== Block 3a (C1): TSD Bonus Ablation (w_end_tsd_tight=0, w_end_tsd_std=0) ===", flush=True)
    t0 = time.time()
    chroms = ovn.DEV_CHROMS_H39
    with open(os.path.join(V05_DIR, "../neon/work/erv_fragments.pkl"), "rb") as fh:
        erv_by_chrom = pickle.load(fh)
    with open(os.path.join(V05_DIR, "../neon/work/non_erv_insertions.pkl"), "rb") as fh:
        ne_by_chrom = pickle.load(fh)
    with open(os.path.join(V05_DIR, "work/v06_ev_h39_wg.pkl"), "rb") as fh:
        ev = pickle.load(fh)
    with open(os.path.join(V05_DIR, "config/v071_params.json"), "r") as fh:
        base_params = json.load(fh)

    c1_params = dict(base_params)
    c1_params["w_end_tsd_tight"] = 0.0
    c1_params["w_end_tsd_std"] = 0.0
    c1_params["internal_ltr_not_end"] = False
    c1_params["calibrated_end_llr"] = False

    fdr_lookup = ovn.load_fdr_lookup()
    fam_counts = ovn.build_fam_counts(erv_by_chrom)
    ev_lite = ovn.build_ev_lite(ev)
    genome_len = sum(ev["chrom_len"].values())

    ckpt_dir = os.path.join(V05_DIR, "work/v08_ovn_c1_ckpt")
    os.makedirs(ckpt_dir, exist_ok=True)
    tasks = []
    for c in chroms:
        p = os.path.join(ckpt_dir, f"{c}.pkl")
        d = os.path.join(ckpt_dir, f"{c}.done")
        if os.path.exists(p) and os.path.exists(d):
            continue
        clen = ev["chrom_len"].get(c, 100_000_000)
        x2_c = ev.get("x2_by_chrom", {}).get(c, [])
        args_tuple = (
            c, erv_by_chrom.get(c, []), ne_by_chrom.get(c, []),
            x2_c, ev_lite, c1_params, fam_counts, clen, genome_len,
            fdr_lookup, None, ovn.HFA,
        )
        tasks.append((p, d, args_tuple))

    if tasks:
        print(f"  [3a C1] Running {len(tasks)}/{len(chroms)} chroms (workers={dp_workers})...", flush=True)
        ovn.run_ovn_bounded_pool(
            _c1_dp_worker, tasks, step="v08_ovn_3a_c1",
            requested_workers=dp_workers,
            est_mem_per_worker_gib=ovn.DP_EST_MEM_PER_WORKER_GIB,
            on_result=lambda r: print(f"    [3a C1] {r[0]} done in {r[1]:.1f}s ({r[2]:,} elems)", flush=True),
            watchdog=wd,
        )

    c1_by_c = {}
    for c in chroms:
        with open(os.path.join(ckpt_dir, f"{c}.pkl"), "rb") as fh:
            c1_by_c[c] = pickle.load(fh)["elements"]

    base_by_c, _ = ovn.load_v071_baseline(os.path.join(V05_DIR, "out_v071"), chroms, erv_by_chrom)

    base_comp = [e for c in chroms for e in base_by_c[c] if e["struct"] == "5LTR-int-3LTR"]
    c1_comp = [e for c in chroms for e in c1_by_c[c] if e["struct"] == "5LTR-int-3LTR"]
    base_comp_map = {e["fkeys"]: e for e in base_comp}
    c1_comp_map = {e["fkeys"]: e for e in c1_comp}

    lost_keys = sorted(set(base_comp_map.keys()) - set(c1_comp_map.keys()))
    gained_keys = sorted(set(c1_comp_map.keys()) - set(base_comp_map.keys()))
    kept_keys = sorted(set(base_comp_map.keys()) & set(c1_comp_map.keys()))

    lost_elems = [base_comp_map[k] for k in lost_keys]
    gained_elems = [c1_comp_map[k] for k in gained_keys]

    # Classify tier changes among kept completes (pre-demotion)
    kept_tier_changes = collections.Counter()
    for k in kept_keys:
        t_old = base_comp_map[k]["tier_pre_demotion"]
        t_new = c1_comp_map[k]["tier"]
        if t_old != t_new:
            kept_tier_changes[f"{t_old}->{t_new}"] += 1

    # Outer-TSD rates (k=4 fixed, wear_max <= 35) vs shifted-flank null & opp-strand controls
    tsd_v071 = ovn.eval_outer_tsd_elements(base_comp, chroms, erv_by_chrom, ev, ovn.HFA, compute_shifted_null=True)
    tsd_c1 = ovn.eval_outer_tsd_elements(c1_comp, chroms, erv_by_chrom, ev, ovn.HFA, compute_shifted_null=True)
    tsd_lost = ovn.eval_outer_tsd_elements(lost_elems, chroms, erv_by_chrom, ev, ovn.HFA, compute_shifted_null=True)
    opp_ctrl_v071 = eval_opp_strand_ltr_pair_control(base_comp, chroms, erv_by_chrom, ev, ovn.HFA, seed=42)
    opp_ctrl_c1 = eval_opp_strand_ltr_pair_control(c1_comp, chroms, erv_by_chrom, ev, ovn.HFA, seed=43)

    # Breakdown of lost completes by v0.7.1 tier & class
    lost_by_tier = dict(collections.Counter(e["tier"] for e in lost_elems))
    lost_by_class = dict(collections.Counter(e["eff_class"] for e in lost_elems))

    changed_rows = []
    for e in lost_elems:
        changed_rows.append({
            "change": "lost_complete_without_tsd_bonus",
            "chrom": e["chrom"], "start": e["start"], "end": e["end"], "strand": e["strand"],
            "eff_class": e["eff_class"], "v071_tier": e["tier"], "families": e["families"],
            "igv_coord": f"{e['chrom']}:{max(1, e['start'] - 2000)}-{e['end'] + 2000}",
        })
    for e in gained_elems:
        changed_rows.append({
            "change": "gained_complete_without_tsd_bonus",
            "chrom": e["chrom"], "start": e["start"], "end": e["end"], "strand": e["strand"],
            "eff_class": e["eff_class"], "v071_tier": e["tier"], "families": e["families"],
            "igv_coord": f"{e['chrom']}:{max(1, e['start'] - 2000)}-{e['end'] + 2000}",
        })

    out_dir = os.path.join(V05_DIR, "logs/v08_ovn")
    ovn.atomic_write_tsv(pd.DataFrame(changed_rows), os.path.join(out_dir, "audit_3a_c1_changed_completes.tsv"))

    res = {
        "chroms": chroms,
        "ablation": {"w_end_tsd_tight": 0.0, "w_end_tsd_std": 0.0},
        "n_completes_v071": len(base_comp),
        "n_completes_c1_no_tsd": len(c1_comp),
        "n_completes_kept": len(kept_keys),
        "n_completes_lost": len(lost_elems),
        "n_completes_gained": len(gained_elems),
        "frac_completes_changed": round((len(lost_elems) + len(gained_elems)) / max(1, len(base_comp)), 5),
        "lost_by_v071_tier": lost_by_tier,
        "lost_by_class": lost_by_class,
        "kept_tier_changes_pre_demotion": dict(kept_tier_changes),
        "outer_tsd_v071_with_bonus": tsd_v071,
        "outer_tsd_c1_without_bonus": tsd_c1,
        "outer_tsd_lost_completes": tsd_lost,
        "opp_strand_matched_control_v071": opp_ctrl_v071,
        "opp_strand_matched_control_c1": opp_ctrl_c1,
        "delta_tight_rate_pp": round((tsd_v071["obs_tight_rate"] - tsd_c1["obs_tight_rate"]) * 100.0, 3),
        "delta_exact_rate_pp": round((tsd_v071["obs_exact_rate"] - tsd_c1["obs_exact_rate"]) * 100.0, 3),
        "elapsed_s": round(time.time() - t0, 1),
    }
    ovn.atomic_write_json(res, os.path.join(out_dir, "audit_3a_c1_tsd_ablation.json"))
    print(
        f"  [3a C1] Completes: v0.7.1={len(base_comp):,}, no_TSD={len(c1_comp):,} "
        f"(lost={len(lost_elems)}, gained={len(gained_elems)}). "
        f"Tight outer-TSD rate: with_bonus={tsd_v071['obs_tight_rate']:.4f} vs without={tsd_c1['obs_tight_rate']:.4f} "
        f"(shifted_null={tsd_c1['null_tight_rate']:.4f}, opp_ctrl={opp_ctrl_c1['opp_tight_rate']:.4f})",
        flush=True,
    )
    return res


# ==============================================================================
# PARTS 3b (C3) & 3c (C4): fdr_lookup & TIER THRESHOLD HALF-A <-> HALF-B CROSS-FIT
# ==============================================================================

def _build_fdr_lookup_on_chroms(chrom_subset, df_ev_same, opp_edges_by_chrom):
    """Exact Task-1 opposite-strand FDR lookup on chrom_subset (including cross_compat|all)."""
    cset = set(chrom_subset)
    s_sub = df_ev_same[df_ev_same["chrom"].isin(cset)]
    s_cnt = collections.Counter()
    s_cc = 0
    for r in s_sub.itertuples(index=False):
        sgrp = "LTR-int" if r.seam_type in ("5LTR_int", "int_3LTR") else r.seam_type
        sb = score_bin_label(float(r.score))
        s_cnt[(sgrp, sb)] += 1
        fc = "" if pd.isna(r.fam_compat) else str(r.fam_compat)
        if fc.startswith("cross_compat("):
            s_cc += 1

    o_cnt = collections.Counter()
    o_cc = 0
    for c in chrom_subset:
        for e in opp_edges_by_chrom.get(c, ()):
            if not e["matched_1to1"]:
                continue
            o_cnt[(e["seam_grp"], e["score_bin"])] += 1
            if e["score"] > 0.0 and str(e.get("fam_compat", "")).startswith("cross_compat("):
                o_cc += 1

    lookup = {}
    for sgrp in ("LTR-int", "LTR_LTR", "int_int"):
        for _, _, sb in SCORE_BINS:
            ns = int(s_cnt[(sgrp, sb)])
            no = int(o_cnt[(sgrp, sb)])
            if ns == 0 and no == 0:
                continue
            fdr, u95 = fdr_stats_task1(no, ns)
            lookup[f"{sgrp}|{sb}"] = {"n_same": ns, "n_opp": no, "fdr_est": fdr, "fdr_u95": u95}
    cc_fdr, cc_u95 = fdr_stats_task1(o_cc, s_cc)
    lookup["cross_compat|all"] = {"n_same": int(s_cc), "n_opp": int(o_cc), "fdr_est": cc_fdr, "fdr_u95": cc_u95}
    return lookup


def _compute_opp_edges_per_chrom(chroms, erv_by_chrom, ne_by_chrom, ev, params, df_rel, df_el):
    """Exact frozen Task-1 opposite-strand evaluate_seam scan on chroms."""
    genome_len = sum(ev["chrom_len"].values())
    fam_counts = ovn.build_fam_counts(erv_by_chrom)
    el_map = {r.element_id: r for r in df_el.itertuples(index=False)}
    peeled_by_chrom = collections.defaultdict(list)
    for cid in set(df_rel[df_rel["relation"] == "nested_in"]["element_id_a"]):
        e = el_map.get(cid)
        if e is None:
            continue
        sup = "tsd" if e.tier == "T1" else ("complete" if e.structure in ("5LTR-int-3LTR", "solo_LTR") else "weak")
        peeled_by_chrom[e.chrom].append((int(e.start), int(e.end), 15.0, sup, cid))
    for c in peeled_by_chrom:
        peeled_by_chrom[c].sort()

    fasta = IndexedFasta(ovn.HFA)
    max_raw = params["max_raw_span_cluster"]
    max_skip = params["dp_max_skip"]
    opp_by_chrom = {}

    for chrom in chroms:
        frags = erv_by_chrom.get(chrom, [])
        ne_list = ne_by_chrom.get(chrom, [])
        ne_starts = [x[0] for x in ne_list]
        pe_spans = peeled_by_chrom.get(chrom, [])
        pe_starts = [x[0] for x in pe_spans]
        clen = ev["chrom_len"].get(chrom, 100_000_000)

        pos_by_ms = collections.defaultdict(list)
        for f in frags:
            if not f["is_non_erv"]:
                pos_by_ms[(f["frame_model"], f["strand"])].append(f["start"])
        for k in pos_by_ms:
            pos_by_ms[k].sort()

        n = len(frags)
        chrom_edges = []
        for i in range(n):
            fl = frags[i]
            if fl["is_non_erv"]:
                continue
            same_between = 0
            for j in range(i + 1, n):
                fr = frags[j]
                if fr["start"] - fl["end"] - 1 > max_raw:
                    break
                if fr["strand"] == fl["strand"]:
                    same_between += 1
                    if same_between > max_skip:
                        break
                    continue
                if fr["is_non_erv"] or fr["eff_class"] != fl["eff_class"]:
                    continue
                fr_flip = dict(fr)
                fr_flip["strand"] = fl["strand"]
                fa, fb = (fl, fr_flip) if fl["strand"] == "+" else (fr_flip, fl)
                sm = evaluate_seam(
                    fa, fb, ev, params, ne_starts, ne_list,
                    pe_starts, pe_spans, pos_by_ms, fam_counts,
                    clen, genome_len, skipped_frags=(), fasta=fasta, chrom=chrom, te_tsd_fn=check_non_erv_tsd,
                )
                if sm is not None:
                    sgrp = "LTR-int" if sm["seam_type"] in ("5LTR_int", "int_3LTR") else sm["seam_type"]
                    chrom_edges.append({
                        "fa_key": fa["fkey"], "fb_key": fb["fkey"],
                        "seam_type": sm["seam_type"], "seam_grp": sgrp,
                        "score": float(sm["score"]), "score_bin": score_bin_label(float(sm["score"])),
                        "fam_compat": sm.get("fam_compat", ""),
                    })
        chrom_edges.sort(key=lambda x: -x["score"])
        used_out, used_in = set(), set()
        for e in chrom_edges:
            if e["score"] > 0.0 and e["fa_key"] not in used_out and e["fb_key"] not in used_in:
                used_out.add(e["fa_key"])
                used_in.add(e["fb_key"])
                e["matched_1to1"] = True
            else:
                e["matched_1to1"] = (e["score"] <= 0.0)
        opp_by_chrom[chrom] = chrom_edges
    fasta.close()
    return opp_by_chrom


def _eval_fdr_tier_on_elements(df_el, seams_by_el, fdr_lookup_by_chrom, fdr_thresh=0.05, use_u95=False):
    """
    Re-evaluate the Task-4 FDR-anchored tier rule (03_reconstruct_neon.py:1441-1450)
    for every element on h39_dev.
    Only elements that are T3 or T4(fdr_gt_5pct) can ever switch between T3 and T4
    when fdr_lookup changes (T1/T2 and T4 from margin/weak_seam/discordant/demoted_term
    are untouched by fdr_lookup!).
    """
    new_tiers = {}
    for r in df_el.itertuples(index=False):
        eid = r.element_id
        orig_tier = r.tier
        tr = "" if pd.isna(getattr(r, "tier_reason", "")) else str(getattr(r, "tier_reason", ""))
        dem_r = "" if pd.isna(getattr(r, "demotion_reason", "")) else str(getattr(r, "demotion_reason", ""))
        # Elements with T1, T2, or non-FDR T4 (margin, weak_seam, discordant_ltr_pair, demoted_term) stay fixed
        is_fdr_t4 = (orig_tier == "T4") and (tr.startswith("fdr_gt_5pct(") or dem_r.startswith("fdr_bin:"))
        if orig_tier not in ("T3",) and not is_fdr_t4:
            new_tiers[eid] = orig_tier
            continue
        # Re-check seams against fdr_lookup_by_chrom[r.chrom]
        lp = fdr_lookup_by_chrom[r.chrom]
        demote = False
        for sm in seams_by_el.get(eid, ()):
            fc = sm["fam_compat"]
            if fc.startswith("cross_compat(") and "cross_compat|all" in lp:
                rec = lp["cross_compat|all"]
            else:
                sgrp = "LTR-int" if sm["seam_type"] in ("5LTR_int", "int_3LTR") else sm["seam_type"]
                rec = lp.get(f"{sgrp}|{score_bin_label(sm['score'])}")
            if rec is not None:
                val = rec.get("fdr_u95") if use_u95 else rec.get("fdr_est")
                if val is not None and val > fdr_thresh:
                    demote = True
                    break
        new_tiers[eid] = "T4" if demote else "T3"
    return new_tiers


def run_parts_3b_3c(wd):
    print("\n=== Blocks 3b (C3) & 3c (C4): fdr_lookup & Tier Threshold Half-A <-> Half-B Cross-Fit ===", flush=True)
    t0 = time.time()
    chroms = ovn.DEV_CHROMS_H39
    halfA = sorted(ovn.HALF_A_H39)
    halfB = sorted(ovn.HALF_B_H39)

    with open(os.path.join(V05_DIR, "../neon/work/erv_fragments.pkl"), "rb") as fh:
        erv_by_chrom = pickle.load(fh)
    with open(os.path.join(V05_DIR, "../neon/work/non_erv_insertions.pkl"), "rb") as fh:
        ne_by_chrom = pickle.load(fh)
    with open(os.path.join(V05_DIR, "work/v06_ev_h39_wg.pkl"), "rb") as fh:
        ev = pickle.load(fh)
    with open(os.path.join(V05_DIR, "config/v071_params.json"), "r") as fh:
        params = json.load(fh)
    frozen_fdr = ovn.load_fdr_lookup()

    v071_dir = os.path.join(V05_DIR, "out_v071")
    df_el = pd.read_csv(os.path.join(v071_dir, "elements.tsv"), sep="\t", low_memory=False)
    df_el = df_el[df_el["chrom"].isin(chroms)].copy()
    el_ids_3b = set(df_el["element_id"])
    df_mem = pd.read_csv(os.path.join(v071_dir, "membership.tsv"), sep="\t", low_memory=False)
    df_mem = df_mem[df_mem["element_id"].isin(el_ids_3b)].copy()
    df_ev = pd.read_csv(os.path.join(v071_dir, "evidence.tsv"), sep="\t", low_memory=False)
    df_ev = df_ev[df_ev["chrom"].isin(chroms)].copy()
    df_rel = pd.read_csv(os.path.join(v071_dir, "relations.tsv"), sep="\t", low_memory=False)

    df_ev_joined = df_ev[df_ev["decision"] == "joined"].copy()
    fk_to_el = dict(zip(df_mem["fragment_key"], df_mem["element_id"]))
    seams_by_el = collections.defaultdict(list)
    for r in df_ev_joined.itertuples(index=False):
        eid = fk_to_el.get(r.fragment_a)
        if eid is not None:
            seams_by_el[eid].append({
                "seam_type": r.seam_type,
                "score": float(r.score),
                "fam_compat": "" if pd.isna(r.fam_compat) else str(r.fam_compat),
            })

    print("  [3b/3c] Running frozen Task-1 opposite-strand scan on h39_dev...", flush=True)
    opp_by_chrom = _compute_opp_edges_per_chrom(chroms, erv_by_chrom, ne_by_chrom, ev, params, df_rel, df_el)

    lp_A = _build_fdr_lookup_on_chroms(halfA, df_ev_joined, opp_by_chrom)
    lp_B = _build_fdr_lookup_on_chroms(halfB, df_ev_joined, opp_by_chrom)
    lp_full = _build_fdr_lookup_on_chroms(chroms, df_ev_joined, opp_by_chrom)

    # Cross-applied lookup: halfB chroms use lp_A, halfA chroms use lp_B
    xfit_lp_by_chrom = {c: (lp_B if c in ovn.HALF_A_H39 else lp_A) for c in chroms}
    frozen_lp_by_chrom = {c: frozen_fdr for c in chroms}
    full_lp_by_chrom = {c: lp_full for c in chroms}

    tiers_orig = dict(zip(df_el["element_id"], df_el["tier"]))
    tiers_frozen_re = _eval_fdr_tier_on_elements(df_el, seams_by_el, frozen_lp_by_chrom, 0.05, use_u95=False)
    tiers_xfit = _eval_fdr_tier_on_elements(df_el, seams_by_el, xfit_lp_by_chrom, 0.05, use_u95=False)
    tiers_xfit_u95 = _eval_fdr_tier_on_elements(df_el, seams_by_el, xfit_lp_by_chrom, 0.05, use_u95=True)
    tiers_full_dev = _eval_fdr_tier_on_elements(df_el, seams_by_el, full_lp_by_chrom, 0.05, use_u95=False)

    def _diff_summary(t_ref, t_new):
        trans = collections.Counter()
        n_diff = 0
        for eid, tr in t_ref.items():
            tn = t_new[eid]
            if tr != tn:
                n_diff += 1
                trans[f"{tr}->{tn}"] += 1
        return {
            "n_elements": len(t_ref),
            "n_changed": n_diff,
            "pct_changed": round(100.0 * n_diff / max(1, len(t_ref)), 4),
            "transitions": dict(trans),
        }

    # Extract derived 5%-FDR score cutoff per seam group in frozen vs halfA vs halfB
    def _cutoffs(lp, use_u95=False):
        out = {}
        key_f = "fdr_u95" if use_u95 else "fdr_est"
        for sgrp in ("LTR-int", "LTR_LTR", "int_int"):
            gt5 = []
            le5 = []
            for lo, hi, sb in SCORE_BINS:
                rec = lp.get(f"{sgrp}|{sb}")
                if rec is None or rec.get(key_f) is None:
                    continue
                if rec[key_f] > 0.05:
                    gt5.append(sb)
                else:
                    le5.append(sb)
            out[sgrp] = {"bins_gt_5pct": gt5, "bins_le_5pct": le5}
        cc = lp.get("cross_compat|all", {})
        out["cross_compat"] = {"val": cc.get(key_f), "gt_5pct": bool(cc.get(key_f) is not None and cc.get(key_f) > 0.05)}
        return out

    # Per-bin comparison table
    bin_compare = {}
    for k in sorted(set(frozen_fdr.keys()) | set(lp_A.keys()) | set(lp_B.keys())):
        bin_compare[k] = {
            "frozen_v05": frozen_fdr.get(k),
            "halfA_v071": lp_A.get(k),
            "halfB_v071": lp_B.get(k),
            "full_h39_dev_v071": lp_full.get(k),
        }

    out_dir = os.path.join(V05_DIR, "logs/v08_ovn")
    res_3b = {
        "chroms": chroms,
        "halfA": halfA,
        "halfB": halfB,
        "repro_check_orig_vs_frozen_re": _diff_summary(tiers_orig, tiers_frozen_re),
        "frozen_v05_vs_crossfit_halfAB": _diff_summary(tiers_orig, tiers_xfit),
        "full_h39_dev_vs_crossfit_halfAB": _diff_summary(tiers_full_dev, tiers_xfit),
        "frozen_v05_vs_crossfit_halfAB_u95": _diff_summary(tiers_orig, tiers_xfit_u95),
        "cutoffs_fdr_est_5pct": {
            "frozen_v05": _cutoffs(frozen_fdr, False),
            "halfA_v071": _cutoffs(lp_A, False),
            "halfB_v071": _cutoffs(lp_B, False),
            "full_h39_dev_v071": _cutoffs(lp_full, False),
        },
        "cutoffs_fdr_u95_5pct": {
            "halfA_v071": _cutoffs(lp_A, True),
            "halfB_v071": _cutoffs(lp_B, True),
        },
        "per_bin_fdr": bin_compare,
        "elapsed_s": round(time.time() - t0, 1),
    }
    ovn.atomic_write_json(res_3b, os.path.join(out_dir, "audit_3b_c3_fdr_crossfit.json"))

    # Block 3c (C4): T4_margin, T4_min_seam, fdr_t4_threshold stability across halfA <-> halfB
    # Note from 02_calibrate_params.py:700-704:
    #   T4_margin = 2.0 (fixed design choice: ~12% posterior runner-up weight)
    #   T4_min_seam = 0.5 (fixed design choice: borderline join score)
    #   fdr_t4_threshold = 0.05 (fixed target FDR cutoff; bin cutoffs derived from fdr_lookup)
    # Also check stability of halfA vs halfB margin/min_seam quantiles on T1/T2 vs T3/T4 elements
    # and exact cross-fit stability of the complete tier rule.
    halfA_el = df_el[df_el["chrom"].isin(ovn.HALF_A_H39)]
    halfB_el = df_el[df_el["chrom"].isin(ovn.HALF_B_H39)]
    t12_A = halfA_el[halfA_el["tier"].isin(["T1", "T2"])]
    t12_B = halfB_el[halfB_el["tier"].isin(["T1", "T2"])]
    res_3c = {
        "parameter_provenance": {
            "T4_margin": {"value": 2.0, "status": "fixed_design_choice", "source": "scripts/02_calibrate_params.py:589,700 (~12% posterior runner-up weight; NOT fit on genome data)"},
            "T4_min_seam": {"value": 0.5, "status": "fixed_design_choice", "source": "scripts/02_calibrate_params.py:590,701 (borderline join score; NOT fit on genome data)"},
            "fdr_t4_threshold": {"value": 0.05, "status": "fixed_target_fdr_with_empirical_bin_lookup", "source": "scripts/02_calibrate_params.py:594,704 (5% empirical FDR target; bin boundaries come from Task-1 fdr_lookup)"},
        },
        "halfA_vs_halfB_fdr_bin_cutoffs_identical_est": _cutoffs(lp_A, False) == _cutoffs(lp_B, False),
        "halfA_vs_halfB_fdr_bin_cutoffs_identical_u95": _cutoffs(lp_A, True) == _cutoffs(lp_B, True),
        "tier_stability_orig_vs_xfit_est": res_3b["frozen_v05_vs_crossfit_halfAB"],
        "tier_stability_full_dev_vs_xfit_est": res_3b["full_h39_dev_vs_crossfit_halfAB"],
        "tier_stability_orig_vs_xfit_u95": res_3b["frozen_v05_vs_crossfit_halfAB_u95"],
        "margin_quantiles_T1T2_halfA_vs_halfB": {
            "halfA_p05_p10_p50": [round(float(x), 3) for x in np.quantile(t12_A["margin_to_best_alternative"].dropna(), [0.05, 0.10, 0.50])],
            "halfB_p05_p10_p50": [round(float(x), 3) for x in np.quantile(t12_B["margin_to_best_alternative"].dropna(), [0.05, 0.10, 0.50])],
        },
        "elapsed_s": round(time.time() - t0, 1),
    }
    ovn.atomic_write_json(res_3c, os.path.join(out_dir, "audit_3c_c4_tier_stability.json"))
    print(
        f"  [3b/3c] Cross-fit fdr_lookup vs frozen v05: "
        f"{res_3b['frozen_v05_vs_crossfit_halfAB']['n_changed']}/{len(df_el):,} tier changes "
        f"({res_3b['frozen_v05_vs_crossfit_halfAB']['pct_changed']:.4f}%), "
        f"transitions={res_3b['frozen_v05_vs_crossfit_halfAB']['transitions']}. "
        f"halfA==halfB cutoffs (est): {res_3c['halfA_vs_halfB_fdr_bin_cutoffs_identical_est']}",
        flush=True,
    )
    return res_3b, res_3c


# ==============================================================================
# PART 3e: E3 AMENDED TSD CHECK (ancestral_shared_tsd)
# ==============================================================================

def _eval_solo_tsd_with_motif(fasta, ev, chrom, s, e, frags, roles, host_strand, shift_bp=0):
    """Evaluate family-length self-TSD (k=4 fixed) and return host-strand-oriented motif."""
    clen = fasta.chrom_len(chrom)
    ss = s + shift_bp
    ee = e + shift_bp
    if ss < 25 or ee > clen - 25:
        return None
    w5, w3 = rec03.outer_wear(frags, roles, frags[0]["strand"])
    k_fam = rec03._get_fam_tsd_k(ev, frags[0])
    tsd = check_erv_tsd(fasta, chrom, ss, ee, compute_null=False)
    ft_tight, ft_exact = rec03._eval_fam_tsd(fasta, chrom, ss, ee, w5, w3, tsd, k_fam, max_wear_4=10, fix_k4=True)

    # Extract exact family-length motif for tight/exact/r7
    r7_ok = False
    motif_r7 = ""
    wmax = max(w5, w3)
    if k_fam == 4:
        ok4, tag4 = check_ltr_self_tsd(fasta, chrom, ss, ee, w5, w3, k=4, delta_out=1, delta_in=0, max_wear=10)
        r7_ok = (wmax <= 10) and (tsd["tsd6_tight"] or ok4)
        if ok4:
            motif_r7 = tag4.split(":")[-1]
        elif tsd["tsd6_tight"]:
            motif_r7 = tsd["tsd_seq"]
    elif k_fam == 5:
        ok5, tag5 = check_ltr_self_tsd(fasta, chrom, ss, ee, w5, w3, k=5, delta_out=2, delta_in=0, max_wear=10)
        r7_ok = (wmax <= 10) and ok5
        if ok5:
            motif_r7 = tag5.split(":")[-1]
    else:
        r7_ok = (wmax <= 15) and tsd["tsd6_tight"]
        if r7_ok:
            motif_r7 = tsd["tsd_seq"]

    # For ft_tight / ft_exact motif: when k_fam==4, _eval_fam_tsd uses check_ltr_self_tsd(k=4, d_out=1, w<=10) or tsd6_tight
    if k_fam == 4:
        ok4f, tag4f = check_ltr_self_tsd(fasta, chrom, ss, ee, w5, w3, k=4, delta_out=1, delta_in=0, max_wear=10)
        motif_fam = tag4f.split(":")[-1] if ok4f else (tsd["tsd_seq"] if tsd["tsd6_tight"] else "")
    else:
        motif_fam = tsd["tsd_seq"] if (ft_tight or ft_exact) else ""

    # Orient motifs on host transcription strand so + and - copies of the same ancestral insertion match!
    if host_strand == "-":
        motif_fam = revcomp(motif_fam) if motif_fam else ""
        motif_r7 = revcomp(motif_r7) if motif_r7 else ""

    return {
        "tight": bool(ft_tight),
        "exact": bool(ft_exact),
        "r7": bool(r7_ok),
        "k_fam": int(k_fam),
        "wmax": int(wmax),
        "motif_fam": motif_fam,
        "motif_r7": motif_r7,
    }


def _run_3e_species(species):
    if species == "human":
        chroms = ovn.DEV_CHROMS_H39
        out_dir_v071 = os.path.join(V05_DIR, "out_v071")
        erv_pkl = os.path.join(V05_DIR, "../neon/work/erv_fragments.pkl")
        ev_pkl = os.path.join(V05_DIR, "work/v06_ev_h39_wg.pkl")
        fa_path = ovn.HFA
        loci_in = os.path.join(V05_DIR, "logs/v08_feas/e3_loci.tsv")
        keys_in = os.path.join(V05_DIR, "logs/v08_feas/e3_keys.tsv")
    else:
        chroms = ovn.MM39_CHROMS
        out_dir_v071 = os.path.join(V05_DIR, "out_v071_mouse")
        erv_pkl = os.path.join(V05_DIR, "data/mouse/mouse_all_erv.pkl")
        ev_pkl = os.path.join(V05_DIR, "work/v07_ev_mm_chr1_3.pkl")
        fa_path = ovn.MFA
        loci_in = os.path.join(V05_DIR, "logs/v08_feas/mm39_e3_loci.tsv")
        keys_in = os.path.join(V05_DIR, "logs/v08_feas/mm39_e3_keys.tsv")

    with open(erv_pkl, "rb") as fh:
        erv_by_chrom = pickle.load(fh)
    with open(ev_pkl, "rb") as fh:
        ev = pickle.load(fh)

    df_loci = pd.read_csv(loci_in, sep="\t", low_memory=False)
    df_keys = pd.read_csv(keys_in, sep="\t", low_memory=False)
    df_el_3e = pd.read_csv(os.path.join(out_dir_v071, "elements.tsv"), sep="\t", low_memory=False, usecols=["element_id", "chrom"])
    el_ids_3e = set(df_el_3e[df_el_3e["chrom"].isin(chroms)]["element_id"])
    df_mem = pd.read_csv(os.path.join(out_dir_v071, "membership.tsv"), sep="\t", low_memory=False)
    df_mem = df_mem[df_mem["element_id"].isin(el_ids_3e)].sort_values(["element_id", "order_in_element"])
    fk_map = {f["fkey"]: f for c in chroms for f in erv_by_chrom.get(c, ())}
    mem_by_el = collections.defaultdict(list)
    for r in df_mem.itertuples(index=False):
        if r.fragment_key in fk_map:
            mem_by_el[r.element_id].append((fk_map[r.fragment_key], r.role))

    fasta = IndexedFasta(fa_path)
    shifts = (-150, -125, -100, -75, -50, -25, 25, 50, 75, 100, 125, 150)

    # Evaluate every keyed locus with motif extraction
    keyed_df = df_loci[df_loci["is_keyed"] == True].copy()
    per_key_obs = collections.defaultdict(list)
    reg_counts = {"obs_n": 0, "obs_tight": 0, "obs_exact": 0, "obs_r7": 0, "null_n": 0, "null_tight": 0, "null_exact": 0, "null_r7": 0}
    for r in keyed_df.itertuples(index=False):
        cfr = mem_by_el.get(r.child_id, [])
        if not cfr:
            continue
        c_frags = [f for f, _ in cfr]
        c_roles = tuple(rl for _, rl in cfr)
        obs = _eval_solo_tsd_with_motif(
            fasta, ev, r.chrom, int(r.child_start), int(r.child_end), c_frags, c_roles, r.host_strand, shift_bp=0
        )
        if obs is None:
            continue
        reg_counts["obs_n"] += 1
        reg_counts["obs_tight"] += int(obs["tight"])
        reg_counts["obs_exact"] += int(obs["exact"])
        reg_counts["obs_r7"] += int(obs["r7"])
        for sh in shifts:
            ns = _eval_solo_tsd_with_motif(
                fasta, ev, r.chrom, int(r.child_start), int(r.child_end), c_frags, c_roles, r.host_strand, shift_bp=sh
            )
            if ns is not None:
                reg_counts["null_n"] += 1
                reg_counts["null_tight"] += int(ns["tight"])
                reg_counts["null_exact"] += int(ns["exact"])
                reg_counts["null_r7"] += int(ns["r7"])
        per_key_obs[str(r.key_id)].append({"row": r, "obs": obs})
    fasta.close()

    # Identify shared ancestral TSD motifs per key (identical host-oriented motif across >=2 loci in the same key)
    am_counts = {"obs_n": 0, "obs_tight": 0, "obs_exact": 0, "obs_r7": 0, "excluded_shared_tight": 0, "excluded_shared_exact": 0, "excluded_shared_r7": 0}
    key_rows = []
    for kr in df_keys.itertuples(index=False):
        kid = str(kr.key_id)
        items = per_key_obs.get(kid, [])
        mot_tight = collections.Counter(x["obs"]["motif_fam"] for x in items if x["obs"]["tight"] and x["obs"]["motif_fam"])
        mot_exact = collections.Counter(x["obs"]["motif_fam"] for x in items if x["obs"]["exact"] and x["obs"]["motif_fam"])
        mot_r7 = collections.Counter(x["obs"]["motif_r7"] for x in items if x["obs"]["r7"] and x["obs"]["motif_r7"])

        shared_tight = {m for m, cnt in mot_tight.items() if cnt >= 2}
        shared_exact = {m for m, cnt in mot_exact.items() if cnt >= 2}
        shared_r7 = {m for m, cnt in mot_r7.items() if cnt >= 2}

        k_reg_t = k_reg_e = k_reg_r7 = 0
        k_am_t = k_am_e = k_am_r7 = 0
        for x in items:
            o = x["obs"]
            am_counts["obs_n"] += 1
            if o["tight"]:
                k_reg_t += 1
                if o["motif_fam"] in shared_tight:
                    am_counts["excluded_shared_tight"] += 1
                else:
                    k_am_t += 1
                    am_counts["obs_tight"] += 1
            if o["exact"]:
                k_reg_e += 1
                if o["motif_fam"] in shared_exact:
                    am_counts["excluded_shared_exact"] += 1
                else:
                    k_am_e += 1
                    am_counts["obs_exact"] += 1
            if o["r7"]:
                k_reg_r7 += 1
                if o["motif_r7"] in shared_r7:
                    am_counts["excluded_shared_r7"] += 1
                else:
                    k_am_r7 += 1
                    am_counts["obs_r7"] += 1

        # Record ancestral_shared_tsd column: modal shared motif(s) formatted as "MOTIF(n/N)"
        shared_all = sorted(
            [(m, mot_tight[m]) for m in shared_tight],
            key=lambda z: (-z[1], z[0]),
        )
        anc_str = ";".join(f"{m}({cnt}/{len(items)})" for m, cnt in shared_all)
        shared_r7_list = sorted([(m, mot_r7[m]) for m in shared_r7], key=lambda z: (-z[1], z[0]))
        anc_r7_str = ";".join(f"{m}({cnt}/{len(items)})" for m, cnt in shared_r7_list)

        d = kr._asdict()
        d["n_eval_loci"] = len(items)
        d["reg_tsd_tight"] = k_reg_t
        d["reg_tsd_exact"] = k_reg_e
        d["reg_tsd_r7"] = k_reg_r7
        d["amended_tsd_tight"] = k_am_t
        d["amended_tsd_exact"] = k_am_e
        d["amended_tsd_r7"] = k_am_r7
        d["ancestral_shared_tsd"] = anc_str if anc_str else anc_r7_str
        d["ancestral_shared_tsd_r7"] = anc_r7_str
        d["top_motifs_tight"] = ";".join(f"{m}:{cnt}" for m, cnt in mot_tight.most_common(4))
        key_rows.append(d)

    def _rates(obs_k, obs_n, null_k, null_n):
        or_ = obs_k / max(1, obs_n)
        nr_ = null_k / max(1, null_n)
        p = float(stats.fisher_exact([[obs_k, obs_n - obs_k], [null_k, null_n - null_k]], alternative="greater")[1]) if obs_n > 0 else 1.0
        return {"obs_k": obs_k, "obs_n": obs_n, "obs_rate": round(or_, 4), "null_rate": round(nr_, 4), "p_gt_null": round(p, 6)}

    out_dir = os.path.join(V05_DIR, "logs/v08_ovn")
    ovn.atomic_write_tsv(pd.DataFrame(key_rows), os.path.join(out_dir, f"audit_3e_e3_keys_{species}.tsv"))

    return {
        "species": species,
        "n_keys": len(key_rows),
        "n_keys_with_ancestral_shared_tsd": sum(1 for r in key_rows if r["ancestral_shared_tsd"]),
        "keys_with_ancestral_shared_tsd": [
            {
                "key_id": r["key_id"], "host_model": r["host_model"], "ltr_model": r["ltr_model"],
                "rel_orient": r["rel_orient"], "med_cons_pos": r["med_cons_pos"],
                "raw_loci": r["raw_loci"], "indep_loci": r["indep_loci"],
                "reg_tsd_tight": r["reg_tsd_tight"], "amended_tsd_tight": r["amended_tsd_tight"],
                "reg_tsd_r7": r["reg_tsd_r7"], "amended_tsd_r7": r["amended_tsd_r7"],
                "ancestral_shared_tsd": r["ancestral_shared_tsd"],
            }
            for r in key_rows if r["ancestral_shared_tsd"]
        ],
        "registered_check": {
            "tight": _rates(reg_counts["obs_tight"], reg_counts["obs_n"], reg_counts["null_tight"], reg_counts["null_n"]),
            "exact": _rates(reg_counts["obs_exact"], reg_counts["obs_n"], reg_counts["null_exact"], reg_counts["null_n"]),
            "r7": _rates(reg_counts["obs_r7"], reg_counts["obs_n"], reg_counts["null_r7"], reg_counts["null_n"]),
        },
        "amended_check_excluding_shared_ancestral_tsd": {
            "excluded_shared_tight": am_counts["excluded_shared_tight"],
            "excluded_shared_exact": am_counts["excluded_shared_exact"],
            "excluded_shared_r7": am_counts["excluded_shared_r7"],
            "tight": _rates(am_counts["obs_tight"], am_counts["obs_n"], reg_counts["null_tight"], reg_counts["null_n"]),
            "exact": _rates(am_counts["obs_exact"], am_counts["obs_n"], reg_counts["null_exact"], reg_counts["null_n"]),
            "r7": _rates(am_counts["obs_r7"], am_counts["obs_n"], reg_counts["null_r7"], reg_counts["null_n"]),
        },
    }


def run_part_3e():
    print("\n=== Block 3e: E3 Amended TSD Check (ancestral_shared_tsd) on Human & Mouse ===", flush=True)
    t0 = time.time()
    h = _run_3e_species("human")
    m = _run_3e_species("mouse")
    res = {"human_h39_dev": h, "mouse_mm39_chr1_3": m, "elapsed_s": round(time.time() - t0, 1)}
    ovn.atomic_write_json(res, os.path.join(V05_DIR, "logs/v08_ovn/audit_3e_e3_amended_tsd.json"))
    print(
        f"  [3e Human] tight: reg={h['registered_check']['tight']['obs_rate']:.4f} -> "
        f"amended={h['amended_check_excluding_shared_ancestral_tsd']['tight']['obs_rate']:.4f} "
        f"(null={h['registered_check']['tight']['null_rate']:.4f}); "
        f"shared_keys={h['n_keys_with_ancestral_shared_tsd']}/{h['n_keys']}",
        flush=True,
    )
    print(
        f"  [3e Mouse] tight: reg={m['registered_check']['tight']['obs_rate']:.4f} -> "
        f"amended={m['amended_check_excluding_shared_ancestral_tsd']['tight']['obs_rate']:.4f} "
        f"(null={m['registered_check']['tight']['null_rate']:.4f}); "
        f"shared_keys={m['n_keys_with_ancestral_shared_tsd']}/{m['n_keys']}",
        flush=True,
    )
    return res


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--parts", default="3a,3b,3c,3e", help="Comma-separated parts to run")
    args = parser.parse_args()
    parts = {p.strip() for p in args.parts.split(",") if p.strip()}

    ovn.set_single_thread_blas()
    wd = ovn.make_v08_ovn_watchdog()
    dp_workers, mem_g, swap_g = ovn.compute_safe_dp_workers(requested=4)
    print(f"[Audit] parts={sorted(parts)}, MemAvail={mem_g}GiB, Swap={swap_g}GiB -> dp_workers={dp_workers}", flush=True)

    if "3e" in parts:
        run_part_3e()
    if "3b" in parts or "3c" in parts:
        run_parts_3b_3c(wd)
    if "3a" in parts:
        run_part_3a_c1(wd, dp_workers)


if __name__ == "__main__":
    main()
