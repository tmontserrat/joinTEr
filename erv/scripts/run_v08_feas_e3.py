#!/usr/bin/env python3
"""
TEjoiner-ERV v0.8 Feasibility — Step 1 (E3): Inherited Internal LTRs (labels only).

Strict pre-registered rules (logs/v08_feas/PREREG.md):
  - Candidates: peeled solo_LTR elements sitting inside a continuous internal-internal
    (int_int) seam (same host frame_model, |m| <= 50 bp) of a host element.
  - Key: (host_int_model, cons_pos +-20 bp, ltr_model, rel_orient).
  - Support: >= 4 H2b-independent loci on >= 3 chromosomes:
      (i)   different chrom or >= 1 Mb apart
      (ii)  repeat-masked +-2 kb host flanks have no blastn hit (evalue <= 1e-5, len >= 50)
      (iii) host internal ERV body pairwise identity <= expected(d1, d2) + body_tol (P95)
  - Inheritance checks (reported, not filtered on):
      1. Own-TSD rate of keyed LTRs vs shifted-flank null AND vs non-keyed peeled LTRs
      2. Divergence concordance |div(LTR) - div(host)| vs calibrated T1 complete tolerance
  - Nulls:
      1. Opposite-orientation mirror at accepted keys
      2. 100-replicate shuffled-position null across host consensus [1, host_model_len]
  - Effect: relabels nested_in -> inherited_internal_ltr; 0 partition / 0 tier changes.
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
import tempfile
import time
import numpy as np
import pandas as pd
from scipy import stats

V05_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(V05_DIR, "scripts"))

from seq_utils import IndexedFasta, revcomp, check_erv_tsd, check_ltr_self_tsd
from watchdog import make_v08_watchdog, set_single_thread_blas, atomic_write_json, atomic_write_tsv
import learn_h2b_homology as h2b

# Import helper functions from 03_reconstruct_neon cleanly without triggering main
import importlib.util
_spec = importlib.util.spec_from_file_location("rec03", os.path.join(V05_DIR, "scripts/03_reconstruct_neon.py"))
rec03 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(rec03)

DEV_CHROMS_H39 = ["chr1", "chr3", "chr5", "chr7", "chr9", "chr11", "chr13", "chr15", "chr17", "chr19", "chr21"]
MM39_CHROMS = ["chr1", "chr2", "chr3"]
HFA = os.environ.get("JOINTER_FASTA", os.path.join(V05_DIR, "data/GRCh38.primary_assembly.genome.fa"))
MFA = os.path.join(V05_DIR, "data/mouse/mm39_all.fa")


def clopper_pearson_upper(k, n, alpha=0.05):
    if n <= 0:
        return 1.0
    if k >= n:
        return 1.0
    return float(stats.beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))


def poisson_upper_95(mu):
    # Exact upper 95% (two-sided 97.5% quantile) for Poisson count sum / scaling
    return float(stats.chi2.ppf(0.975, 2 * (mu + 1)) / 2.0)


def cluster_pos_20(items, pos_key="cons_pos", tol=20.0):
    """Densest-center-first deterministic clustering within +-tol bp."""
    if not items:
        return []
    lst = sorted(items, key=lambda r: (r[pos_key], r["chrom"], r["child_start"], r["child_id"]))
    n = len(lst)
    used = [False] * n
    order = sorted(
        range(n),
        key=lambda i: (-sum(1 for q in lst if abs(q[pos_key] - lst[i][pos_key]) <= tol), i),
    )
    clusters = []
    for i in order:
        if used[i]:
            continue
        p0 = lst[i][pos_key]
        mems = [j for j in range(n) if not used[j] and abs(lst[j][pos_key] - p0) <= tol]
        for j in mems:
            used[j] = True
        clusters.append([lst[j] for j in mems])
    return clusters


def eval_solo_tsd(fasta, ev, chrom, s, e, frags, roles, shift_bp=0):
    """Evaluate family-length self-TSD (k=4 fixed) at [s+shift, e+shift]."""
    clen = fasta.chrom_len(chrom)
    ss = s + shift_bp
    ee = e + shift_bp
    if ss < 25 or ee > clen - 25:
        return None
    w5, w3 = rec03.outer_wear(frags, roles, frags[0]["strand"])
    k_fam = rec03._get_fam_tsd_k(ev, frags[0])
    tsd = check_erv_tsd(fasta, chrom, ss, ee, compute_null=False)
    ft_tight, ft_exact = rec03._eval_fam_tsd(fasta, chrom, ss, ee, w5, w3, tsd, k_fam, max_wear_4=10, fix_k4=True)
    # Also apply R7 solo T1 criterion for completeness
    r7_ok = False
    wmax = max(w5, w3)
    if k_fam == 4:
        ok4, _ = check_ltr_self_tsd(fasta, chrom, ss, ee, w5, w3, k=4, delta_out=1, delta_in=0, max_wear=10)
        r7_ok = (wmax <= 10) and (tsd["tsd6_tight"] or ok4)
    elif k_fam == 5:
        ok5, _ = check_ltr_self_tsd(fasta, chrom, ss, ee, w5, w3, k=5, delta_out=2, delta_in=0, max_wear=10)
        r7_ok = (wmax <= 10) and ok5
    else:
        r7_ok = (wmax <= 15) and tsd["tsd6_tight"]
    return {"tight": bool(ft_tight), "exact": bool(ft_exact), "r7": bool(r7_ok), "k_fam": int(k_fam), "wmax": int(wmax)}


def calibrate_body_tol(chroms, erv_by_chrom, fasta, td, seed=42):
    """Exact H2b body_tol calibration (P95 of inter-chromosomal same-model internal body excess)."""
    rng = random.Random(seed)
    int_by_mc = collections.defaultdict(lambda: collections.defaultdict(list))
    for c in chroms:
        for f in erv_by_chrom.get(c, []):
            if f["part"] == "internal" and not f["is_non_erv"] and (f["end"] - f["start"] + 1) >= 400:
                int_by_mc[f["frame_model"]][c].append(f)
    body_fa_null = os.path.join(td, "e3_body_null.fa")
    nid = 0
    pair_ids = []
    with open(body_fa_null, "w") as fh:
        for mod, cmap in sorted(int_by_mc.items()):
            cs = sorted(cmap.keys())
            if len(cs) < 2:
                continue
            for _ in range(min(30, sum(len(v) for v in cmap.values()))):
                c1, c2 = rng.sample(cs, 2)
                f1, f2 = rng.choice(cmap[c1]), rng.choice(cmap[c2])
                if min(f1["cons_end"], f2["cons_end"]) - max(f1["cons_start"], f2["cons_start"]) < 250:
                    continue
                s1 = fasta.fetch(c1, f1["start"], f1["end"])
                s2 = fasta.fetch(c2, f2["start"], f2["end"])
                if f1["strand"] == "-":
                    s1 = revcomp(s1)
                if f2["strand"] == "-":
                    s2 = revcomp(s2)
                s1, s2 = s1[:1500], s2[:1500]
                k1, k2 = f"BN{nid}_1", f"BN{nid}_2"
                nid += 1
                fh.write(f">{k1}\n{s1}\n>{k2}\n{s2}\n")
                pair_ids.append((k1, k2, f1["div"], f2["div"]))
                if nid >= 1000:
                    break
            if nid >= 1000:
                break
    body_excess_null = []
    if pair_ids:
        bn_tsv = h2b.run_blastn_pairs(body_fa_null, body_fa_null, td, tag="e3_bnull")
        bn_hits = h2b.parse_blastn_best_pair_cov_id(bn_tsv, cov_min=0.15)
        for k1, k2, d1, d2 in pair_ids:
            h = bn_hits.get((k1, k2)) or bn_hits.get((k2, k1))
            if h is not None:
                body_excess_null.append(h[1] - h2b._exp_indep_body_id(d1, d2))
    if body_excess_null:
        body_tol = round(float(np.quantile(body_excess_null, 0.95)), 2)
        meta = {
            "body_tol_p95": body_tol,
            "n_pairs": len(body_excess_null),
            "mean": round(float(np.mean(body_excess_null)), 2),
            "sd": round(float(np.std(body_excess_null)), 2),
            "p99": round(float(np.quantile(body_excess_null, 0.99)), 2),
        }
    else:
        body_tol = 10.0
        meta = {"body_tol_p95": body_tol, "n_pairs": 0}
    return body_tol, meta


def run_h2b_independence_on_groups(cand_groups, fasta, all_rep_starts, all_rep_ivs, body_tol, td, tag="main"):
    """
    Apply exact H2b 3-tier independence to candidate groups:
      (i)   diff chrom or >= 1 Mb apart
      (ii)  repeat-masked +-2 kb host flanks no blastn hit (evalue <= 1e-5, len >= 50)
      (iii) flanking host ERV internal body identity <= expected(d1, d2) + body_tol
    Returns per-group independent locus sets and full pairwise audit counts.
    """
    needed = {}
    pass_i_pairs = []
    audit = {"pairs_total": 0, "fail_i_loc": 0, "fail_ii_flank": 0, "fail_iii_body": 0, "pass_all": 0}

    for gidx, grp in enumerate(cand_groups):
        for i in range(len(grp)):
            for j in range(i + 1, len(grp)):
                audit["pairs_total"] += 1
                a, b = grp[i], grp[j]
                if a["chrom"] == b["chrom"] and abs(a["host_start"] - b["host_start"]) < 1_000_000:
                    audit["fail_i_loc"] += 1
                    continue
                pass_i_pairs.append((gidx, a, b))
                needed[a["cid"]] = a
                needed[b["cid"]] = b

    flank_hit_pairs = set()
    body_id_by_pair = {}
    if needed:
        fl_fa = os.path.join(td, f"flanks_{tag}.fa")
        bd_fa = os.path.join(td, f"bodies_{tag}.fa")
        with open(fl_fa, "w") as ff, open(bd_fa, "w") as bf:
            for cid, obj in sorted(needed.items()):
                lm, rm = h2b._extract_masked_flanks(
                    fasta, obj["chrom"], obj["host_start"], obj["host_end"], obj["host_strand"],
                    all_rep_starts[obj["chrom"]], all_rep_ivs[obj["chrom"]],
                )
                if len(lm) - lm.count("N") >= 50:
                    ff.write(f">{cid}_L\n{lm}\n")
                if len(rm) - rm.count("N") >= 50:
                    ff.write(f">{cid}_R\n{rm}\n")
                sa, sb = h2b._extract_body_seq(fasta, obj["chrom"], obj["fa"], obj["fb"])
                if len(sa) >= 50:
                    bf.write(f">{cid}_A\n{sa}\n")
                if len(sb) >= 50:
                    bf.write(f">{cid}_B\n{sb}\n")

        if os.path.getsize(fl_fa) > 0:
            fl_tsv = h2b.run_blastn_pairs(fl_fa, fl_fa, td, tag=f"fl_{tag}", strand="both")
            with open(fl_tsv) as fh:
                for line in fh:
                    p = line.rstrip("\n").split("\t")
                    if len(p) >= 12 and p[0] != p[1] and int(p[3]) >= 50:
                        c1, c2 = p[0].rsplit("_", 1)[0], p[1].rsplit("_", 1)[0]
                        if c1 != c2:
                            flank_hit_pairs.add((c1, c2))
                            flank_hit_pairs.add((c2, c1))

        if os.path.getsize(bd_fa) > 0:
            bd_tsv = h2b.run_blastn_pairs(bd_fa, bd_fa, td, tag=f"bd_{tag}", strand="plus")
            bd_hits = h2b.parse_blastn_best_pair_cov_id(bd_tsv, cov_min=0.10)
            for _, a, b in pass_i_pairs:
                pids = []
                for suf in ("_A", "_B"):
                    h_ab = bd_hits.get((a["cid"] + suf, b["cid"] + suf)) or bd_hits.get((b["cid"] + suf, a["cid"] + suf))
                    if h_ab is not None:
                        pids.append((h_ab[1], h_ab[2]))
                if pids:
                    body_id_by_pair[(a["cid"], b["cid"])] = sum(x * w for x, w in pids) / max(1, sum(w for _, w in pids))

    valid_edges = collections.defaultdict(set)
    for gidx, a, b in pass_i_pairs:
        f_ii = (a["cid"], b["cid"]) in flank_hit_pairs
        obs_b = body_id_by_pair.get((a["cid"], b["cid"]))
        exp_b = h2b._exp_indep_body_id(a["host_div_seam"], b["host_div_seam"])
        f_iii = (obs_b is not None and (obs_b - exp_b) > body_tol)
        if f_ii:
            audit["fail_ii_flank"] += 1
        if f_iii:
            audit["fail_iii_body"] += 1
        if not f_ii and not f_iii:
            audit["pass_all"] += 1
            valid_edges[gidx].add((a["cid"], b["cid"]))
            valid_edges[gidx].add((b["cid"], a["cid"]))

    # Greedy maximal pairwise-independent clique per group (identical to learn_h2b_homology.py)
    indep_by_group = {}
    for gidx, grp in enumerate(cand_groups):
        adj = collections.defaultdict(set)
        for u, v in valid_edges.get(gidx, ()):
            adj[u].add(v)
        by_id = {x["cid"]: x for x in grp}
        order = sorted(by_id.keys(), key=lambda x: (-len(adj[x]), x))
        indep = []
        for cid in order:
            if all(cid in adj[m] for m in indep):
                indep.append(cid)
        indep_by_group[gidx] = [by_id[c] for c in indep]

    return indep_by_group, audit, valid_edges


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--species", choices=["human", "mouse"], default="human")
    args = parser.parse_args()

    set_single_thread_blas()
    t0 = time.time()
    wd = make_v08_watchdog(os.path.join(V05_DIR, "logs"))
    wd.check_and_wait(f"v08_e3_{args.species}", requested_workers=2, est_mem_per_worker_gib=1.5)

    out_prefix = os.path.join(V05_DIR, "logs/v08_feas", "e3" if args.species == "human" else "mm39_e3")
    os.makedirs(os.path.dirname(out_prefix), exist_ok=True)

    if args.species == "human":
        chroms = DEV_CHROMS_H39
        out_dir = os.path.join(V05_DIR, "out_v071")
        erv_pkl = os.path.join(V05_DIR, "../neon/work/erv_fragments.pkl")
        ne_pkl = os.path.join(V05_DIR, "../neon/work/non_erv_insertions.pkl")
        ev_pkl = os.path.join(V05_DIR, "work/v06_ev_h39_wg.pkl")
        fa_path = HFA
    else:
        chroms = MM39_CHROMS
        out_dir = os.path.join(V05_DIR, "out_v071_mouse")
        erv_pkl = os.path.join(V05_DIR, "data/mouse/mouse_all_erv.pkl")
        ne_pkl = os.path.join(V05_DIR, "data/mouse/mouse_all_non_erv.pkl")
        ev_pkl = os.path.join(V05_DIR, "work/v07_ev_mm_chr1_3.pkl")
        fa_path = MFA

    cset = set(chroms)
    print(f"[E3 {args.species}] Loading frozen v0.7.1 outputs & pickles for {len(chroms)} chroms...", flush=True)
    erv_by_chrom = pickle.load(open(erv_pkl, "rb"))
    ne_by_chrom = pickle.load(open(ne_pkl, "rb"))
    ev = pickle.load(open(ev_pkl, "rb"))
    fasta = IndexedFasta(fa_path)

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

    el = pd.read_csv(os.path.join(out_dir, "elements.tsv"), sep="\t", low_memory=False)
    el = el[el["chrom"].isin(cset)].copy()
    el_map = {r.element_id: r for r in el.itertuples(index=False)}

    mem = pd.read_csv(os.path.join(out_dir, "membership.tsv"), sep="\t", low_memory=False)
    mem = mem[mem["element_id"].isin(el_map)].sort_values(["element_id", "order_in_element"])
    mem_by_el = collections.defaultdict(list)
    for r in mem.itertuples(index=False):
        if r.fragment_key in fk_map:
            mem_by_el[r.element_id].append((fk_map[r.fragment_key], r.role))

    rel = pd.read_csv(os.path.join(out_dir, "relations.tsv"), sep="\t", low_memory=False)
    rel = rel[rel["element_id_a"].isin(el_map) & rel["element_id_b"].isin(el_map)].copy()

    # 1. Calibrate LTR-vs-internal divergence tolerance from T1 complete elements on these chroms
    t1_div_diffs = collections.defaultdict(list)
    all_t1_diffs = []
    for eid, r in el_map.items():
        if r.structure == "5LTR-int-3LTR" and r.tier == "T1":
            fr = mem_by_el.get(eid, [])
            ltrs = [f for f, rl in fr if rl in ("5LTR", "3LTR")]
            ints = [f for f, rl in fr if rl == "int"]
            if ltrs and ints:
                dl = sum(f["div"] * (f["end"] - f["start"] + 1) for f in ltrs) / max(1, sum(f["end"] - f["start"] + 1 for f in ltrs))
                di = sum(f["div"] * (f["end"] - f["start"] + 1) for f in ints) / max(1, sum(f["end"] - f["start"] + 1 for f in ints))
                cls = ints[0]["eff_class"]
                t1_div_diffs[cls].append(abs(dl - di))
                all_t1_diffs.append(abs(dl - di))
    div_tol_by_class = {cls: round(float(np.quantile(v, 0.95)), 3) for cls, v in t1_div_diffs.items() if len(v) >= 20}
    div_tol_global = round(float(np.quantile(all_t1_diffs, 0.95)), 3) if all_t1_diffs else 8.0
    print(f"  [E3] Calibrated T1 complete |div(LTR)-div(int)| P95 tol: global={div_tol_global:.2f}%, by_class={div_tol_by_class}", flush=True)

    # 2. Extract all peeled solo_LTRs sitting inside a continuous host int_int seam (same frame_model, |m| <= 50)
    cands = []
    cid_n = 0
    n_nested_solo = 0
    for r in rel[rel["relation"] == "nested_in"].itertuples(index=False):
        ea = el_map.get(r.element_id_a)
        eb = el_map.get(r.element_id_b)
        if ea is None or eb is None or ea.structure != "solo_LTR":
            continue
        n_nested_solo += 1
        cfr = mem_by_el.get(ea.element_id, [])
        hfr = mem_by_el.get(eb.element_id, [])
        if not cfr or len(hfr) < 2:
            continue
        cs_g, ce_g = int(ea.start), int(ea.end)
        # Find enclosing int_int seam of host eb
        # hfr is in 5'->3' strand order of eb
        match_seam = None
        for (fa, rla), (fb, rlb) in zip(hfr[:-1], hfr[1:]):
            if rla != "int" or rlb != "int":
                continue
            if fa["frame_model"] != fb["frame_model"]:
                continue
            if eb.strand == "+":
                gs, ge = fa["end"] + 1, fb["start"] - 1
            else:
                gs, ge = fb["end"] + 1, fa["start"] - 1
            if gs <= cs_g and ce_g <= ge:
                m_val = fb["cons_start"] - fa["cons_end"] - 1
                if abs(m_val) <= 50:
                    match_seam = (fa, fb, m_val)
                    break
        if match_seam is None:
            continue
        fa, fb, m_val = match_seam
        cid_n += 1
        c_frags = [f for f, _ in cfr]
        c_roles = tuple(rl for _, rl in cfr)
        ltr_div = sum(f["div"] * (f["end"] - f["start"] + 1) for f in c_frags) / max(1, sum(f["end"] - f["start"] + 1 for f in c_frags))
        la = fa["end"] - fa["start"] + 1
        lb = fb["end"] - fb["start"] + 1
        host_div_seam = (fa["div"] * la + fb["div"] * lb) / max(1, la + lb)
        h_ints = [f for f, rl in hfr if rl == "int"]
        host_div_int = sum(f["div"] * (f["end"] - f["start"] + 1) for f in h_ints) / max(1, sum(f["end"] - f["start"] + 1 for f in h_ints))
        cons_pos = 0.5 * (fa["cons_end"] + fb["cons_start"])
        rel_orient = "same" if ea.strand == eb.strand else "opp"
        cands.append({
            "cid": f"E3C{cid_n}",
            "chrom": ea.chrom,
            "child_id": ea.element_id,
            "child_start": cs_g,
            "child_end": ce_g,
            "child_strand": ea.strand,
            "child_tier": ea.tier,
            "child_frags": c_frags,
            "child_roles": c_roles,
            "ltr_model": c_frags[0]["frame_model"],
            "ltr_class": c_frags[0]["eff_class"],
            "ltr_div": round(ltr_div, 3),
            "host_id": eb.element_id,
            "host_start": int(eb.start),
            "host_end": int(eb.end),
            "host_strand": eb.strand,
            "host_struct": eb.structure,
            "host_tier": eb.tier,
            "host_model": fa["frame_model"],
            "host_model_len": int(fa["frame_model_len"]),
            "host_class": fa["eff_class"],
            "host_div_seam": round(host_div_seam, 3),
            "host_div_int": round(host_div_int, 3),
            "cons_pos": round(cons_pos, 1),
            "m_val": int(m_val),
            "rel_orient": rel_orient,
            "rel_evidence": str(r.evidence),
            "fa": fa,
            "fb": fb,
        })

    print(f"  [E3] Total nested solo_LTRs={n_nested_solo:,}; inside continuous host int_int (|m|<=50)={len(cands):,}", flush=True)

    # 3. Cluster by (host_model, ltr_model, rel_orient) with cons_pos +-20 bp
    by_hl = collections.defaultdict(list)
    for x in cands:
        by_hl[(x["host_model"], x["ltr_model"], x["rel_orient"])].append(x)

    raw_keys = []
    for (hmod, lmod, ror), lst in sorted(by_hl.items()):
        for cl in cluster_pos_20(lst, tol=20.0):
            n_ch = len({x["chrom"] for x in cl})
            if len(cl) >= 4 and n_ch >= 3:
                raw_keys.append((hmod, lmod, ror, cl))
    print(f"  [E3] Raw keys (>=4 loci, >=3 chroms before H2b): {len(raw_keys)} covering {sum(len(c[3]) for c in raw_keys)} loci", flush=True)

    # 4. Run H2b 3-tier independence (and also check independence on all (host_model, ltr_model, rel_orient) groups with >=4 loci & >=3 chroms for the shuffled null!)
    with tempfile.TemporaryDirectory(prefix="e3_h2b_") as td:
        body_tol, body_tol_meta = calibrate_body_tol(chroms, erv_by_chrom, fasta, td, seed=42)
        print(f"  [E3] H2b body_tol(P95)={body_tol:+.2f}% (meta={body_tol_meta})", flush=True)

        # Evaluate H2b independence on ALL candidate groups sharing (host_model, ltr_model, rel_orient) that have >=4 total candidates across >=3 chroms
        # so the shuffled-position null can reuse the exact pairwise H2b independence graph!
        hl_elig_keys = [(k, lst) for k, lst in sorted(by_hl.items()) if len(lst) >= 4 and len({x["chrom"] for x in lst}) >= 3]
        indep_hl_unused, h2b_audit_all_hl, valid_edges_hl = run_h2b_independence_on_groups(
            [lst for _, lst in hl_elig_keys], fasta, all_rep_starts, all_rep_ivs, body_tol, td, tag="hl_all"
        )
        hl_valid_pair_set = set()
        for gidx in valid_edges_hl:
            hl_valid_pair_set |= valid_edges_hl[gidx]

        # Now apply exact H2b independence to raw_keys (same valid pairs, exact clique per raw key!)
        raw_grps = [c[3] for c in raw_keys]
        indep_by_key, h2b_audit_keys, _ = run_h2b_independence_on_groups(
            raw_grps, fasta, all_rep_starts, all_rep_ivs, body_tol, td, tag="keys"
        )

    accepted_keys = []
    rejected_keys = []
    keyed_cids = set()
    key_id_by_cid = {}
    for kidx, (hmod, lmod, ror, cl) in enumerate(raw_keys):
        indep = indep_by_key[kidx]
        n_indep = len(indep)
        n_indep_ch = len({x["chrom"] for x in indep})
        med_pos = round(float(np.median([x["cons_pos"] for x in cl])), 1)
        rec = {
            "key_id": f"E3K{len(accepted_keys)+1:03d}" if (n_indep >= 4 and n_indep_ch >= 3) else f"REJ{len(rejected_keys)+1:03d}",
            "host_model": hmod,
            "ltr_model": lmod,
            "rel_orient": ror,
            "med_cons_pos": med_pos,
            "pos_min": min(x["cons_pos"] for x in cl),
            "pos_max": max(x["cons_pos"] for x in cl),
            "raw_loci": len(cl),
            "raw_chroms": len({x["chrom"] for x in cl}),
            "indep_loci": n_indep,
            "indep_chroms": n_indep_ch,
            "accepted": bool(n_indep >= 4 and n_indep_ch >= 3),
        }
        if rec["accepted"]:
            accepted_keys.append((rec, cl, indep))
            for x in cl:
                keyed_cids.add(x["cid"])
                key_id_by_cid[x["cid"]] = rec["key_id"]
        else:
            rejected_keys.append(rec)

    print(f"  [E3] Accepted keys after H2b independence: {len(accepted_keys)} (covering {len(keyed_cids)} loci; rejected {len(rejected_keys)} raw keys)", flush=True)

    # 5. Nulls:
    # (a) Opposite-orientation mirror at accepted keys
    opp_mirror_hits = 0
    opp_mirror_loci = 0
    for rec, cl, indep in accepted_keys:
        opp_or = "opp" if rec["rel_orient"] == "same" else "same"
        opp_pool = [x for x in by_hl.get((rec["host_model"], rec["ltr_model"], opp_or), []) if abs(x["cons_pos"] - rec["med_cons_pos"]) <= 20.0]
        opp_mirror_loci += len(opp_pool)
        if len(opp_pool) >= 4 and len({x["chrom"] for x in opp_pool}) >= 3:
            opp_mirror_hits += 1

    # (b) 100-replicate shuffled-position null (preserving host_model, ltr_model, rel_orient, chrom, and H2b pairwise graph)
    rng_null = random.Random(42)
    n_reps = 100
    null_key_counts = []
    null_locus_counts = []
    for rep in range(n_reps):
        rk_n = 0
        rl_n = 0
        for (hmod, lmod, ror), lst in hl_elig_keys:
            mlen = max(100, int(lst[0]["host_model_len"]))
            shuf = []
            for x in lst:
                y = dict(x)
                y["shuf_pos"] = rng_null.uniform(1.0, float(mlen))
                shuf.append(y)
            for cl in cluster_pos_20(shuf, pos_key="shuf_pos", tol=20.0):
                if len(cl) < 4 or len({x["chrom"] for x in cl}) < 3:
                    continue
                # Apply exact H2b clique on precomputed hl_valid_pair_set
                by_id = {x["cid"]: x for x in cl}
                adj = collections.defaultdict(set)
                cids = list(by_id.keys())
                for i in range(len(cids)):
                    for j in range(i + 1, len(cids)):
                        if (cids[i], cids[j]) in hl_valid_pair_set:
                            adj[cids[i]].add(cids[j])
                            adj[cids[j]].add(cids[i])
                order = sorted(cids, key=lambda z: (-len(adj[z]), z))
                indep = []
                for z in order:
                    if all(z in adj[m] for m in indep):
                        indep.append(z)
                if len(indep) >= 4 and len({by_id[z]["chrom"] for z in indep}) >= 3:
                    rk_n += 1
                    rl_n += len(cl)
        null_key_counts.append(rk_n)
        null_locus_counts.append(rl_n)

    tot_null_keys = sum(null_key_counts)
    mean_null_keys = tot_null_keys / n_reps
    n_acc = len(accepted_keys)
    # Poisson 95% upper bound on total null keys across 100 reps, divided by 100 * n_acc
    null_u95_keys = poisson_upper_95(tot_null_keys) / n_reps
    fdr_shuf_est = (mean_null_keys / n_acc) if n_acc > 0 else 1.0
    fdr_shuf_u95 = min(1.0, (null_u95_keys / n_acc)) if n_acc > 0 else 1.0
    fdr_opp_est = (opp_mirror_hits / n_acc) if n_acc > 0 else 1.0
    fdr_opp_u95 = clopper_pearson_upper(opp_mirror_hits, n_acc) if n_acc > 0 else 1.0
    print(f"  [E3 Nulls] Shuffled-pos ({n_reps} reps): total={tot_null_keys}, mean={mean_null_keys:.3f}/rep -> FDR={fdr_shuf_est:.4f} (u95={fdr_shuf_u95:.4f})", flush=True)
    print(f"  [E3 Nulls] Opp-orient mirror at accepted keys: {opp_mirror_hits}/{n_acc} keys ({opp_mirror_loci} mirror loci) -> FDR={fdr_opp_est:.4f} (u95={fdr_opp_u95:.4f})", flush=True)

    # 6. Own-TSD rate vs shifted-flank null (+-25..150 bp, 12 shifts) AND divergence concordance
    shifts = [-150, -125, -100, -75, -50, -25, 25, 50, 75, 100, 125, 150]
    locus_rows = []
    tsd_stats = {
        "keyed": {"obs_n": 0, "obs_tight": 0, "obs_exact": 0, "obs_r7": 0, "null_n": 0, "null_tight": 0, "null_exact": 0, "null_r7": 0},
        "non_keyed": {"obs_n": 0, "obs_tight": 0, "obs_exact": 0, "obs_r7": 0, "null_n": 0, "null_tight": 0, "null_exact": 0, "null_r7": 0},
    }
    for x in cands:
        grp_lbl = "keyed" if x["cid"] in keyed_cids else "non_keyed"
        obs = eval_solo_tsd(fasta, ev, x["chrom"], x["child_start"], x["child_end"], x["child_frags"], x["child_roles"], shift_bp=0)
        n_t = n_e = n_r7 = n_ok = 0
        for sh in shifts:
            ns = eval_solo_tsd(fasta, ev, x["chrom"], x["child_start"], x["child_end"], x["child_frags"], x["child_roles"], shift_bp=sh)
            if ns is not None:
                n_ok += 1
                n_t += int(ns["tight"])
                n_e += int(ns["exact"])
                n_r7 += int(ns["r7"])
        if obs is not None:
            st = tsd_stats[grp_lbl]
            st["obs_n"] += 1
            st["obs_tight"] += int(obs["tight"])
            st["obs_exact"] += int(obs["exact"])
            st["obs_r7"] += int(obs["r7"])
            st["null_n"] += n_ok
            st["null_tight"] += n_t
            st["null_exact"] += n_e
            st["null_r7"] += n_r7

        dtol = div_tol_by_class.get(x["host_class"], div_tol_global)
        sdiff = round(x["ltr_div"] - x["host_div_int"], 3)
        adiff = round(abs(sdiff), 3)
        locus_rows.append({
            "cid": x["cid"],
            "is_keyed": x["cid"] in keyed_cids,
            "key_id": key_id_by_cid.get(x["cid"], ""),
            "chrom": x["chrom"],
            "child_id": x["child_id"],
            "child_start": x["child_start"],
            "child_end": x["child_end"],
            "child_strand": x["child_strand"],
            "child_tier": x["child_tier"],
            "ltr_model": x["ltr_model"],
            "ltr_class": x["ltr_class"],
            "ltr_div": x["ltr_div"],
            "host_id": x["host_id"],
            "host_start": x["host_start"],
            "host_end": x["host_end"],
            "host_strand": x["host_strand"],
            "host_struct": x["host_struct"],
            "host_model": x["host_model"],
            "host_class": x["host_class"],
            "host_div_seam": x["host_div_seam"],
            "host_div_int": x["host_div_int"],
            "div_diff_signed": sdiff,
            "div_diff_abs": adiff,
            "div_tol_class": dtol,
            "within_div_tol": bool(adiff <= dtol),
            "cons_pos": x["cons_pos"],
            "m_val": x["m_val"],
            "rel_orient": x["rel_orient"],
            "rel_evidence": x["rel_evidence"],
            "own_tsd_tight": bool(obs["tight"]) if obs else False,
            "own_tsd_exact": bool(obs["exact"]) if obs else False,
            "own_tsd_r7": bool(obs["r7"]) if obs else False,
            "null_tsd_tight_rate": round(n_t / n_ok, 4) if n_ok else float("nan"),
            "null_tsd_exact_rate": round(n_e / n_ok, 4) if n_ok else float("nan"),
        })

    df_loc = pd.DataFrame(locus_rows)
    atomic_write_tsv(df_loc, f"{out_prefix}_loci.tsv")

    # Summarize per accepted key
    key_summary_rows = []
    for rec, cl, indep in accepted_keys:
        sub = df_loc[df_loc["key_id"] == rec["key_id"]]
        r2 = dict(rec)
        r2["tsd_tight_n"] = int(sub["own_tsd_tight"].sum())
        r2["tsd_tight_rate"] = round(float(sub["own_tsd_tight"].mean()), 4)
        r2["tsd_null_tight_rate"] = round(float(sub["null_tsd_tight_rate"].mean()), 4)
        r2["tsd_exact_n"] = int(sub["own_tsd_exact"].sum())
        r2["tsd_exact_rate"] = round(float(sub["own_tsd_exact"].mean()), 4)
        r2["med_ltr_div"] = round(float(sub["ltr_div"].median()), 2)
        r2["med_host_div"] = round(float(sub["host_div_int"].median()), 2)
        r2["med_div_diff_signed"] = round(float(sub["div_diff_signed"].median()), 2)
        r2["med_div_diff_abs"] = round(float(sub["div_diff_abs"].median()), 2)
        r2["frac_within_div_tol"] = round(float(sub["within_div_tol"].mean()), 4)
        r2["chroms_list"] = ",".join(sorted(set(sub["chrom"])))
        key_summary_rows.append(r2)
    df_keys = pd.DataFrame(key_summary_rows).sort_values(["indep_loci", "raw_loci"], ascending=[False, False]) if key_summary_rows else pd.DataFrame()
    atomic_write_tsv(df_keys, f"{out_prefix}_keys.tsv")

    # Statistical tests on TSD & divergence
    def _tsd_report(st):
        out = dict(st)
        for m in ("tight", "exact", "r7"):
            obs_r = st[f"obs_{m}"] / max(1, st["obs_n"])
            null_r = st[f"null_{m}"] / max(1, st["null_n"])
            # One-sided test: is obs > null? (high p means NOT above null)
            p_gt = float(stats.fisher_exact([[st[f"obs_{m}"], st["obs_n"] - st[f"obs_{m}"]],
                                             [st[f"null_{m}"], st["null_n"] - st[f"null_{m}"]]], alternative="greater")[1]) if st["obs_n"] > 0 else 1.0
            out[f"obs_{m}_rate"] = round(obs_r, 4)
            out[f"null_{m}_rate"] = round(null_r, 4)
            out[f"p_obs_gt_null_{m}"] = round(p_gt, 4)
        return out

    tsd_keyed_rep = _tsd_report(tsd_stats["keyed"])
    tsd_nonkeyed_rep = _tsd_report(tsd_stats["non_keyed"])
    # Compare keyed vs non-keyed own TSD (one-sided: keyed < non_keyed)
    p_key_lt_nonkey_tight = float(stats.fisher_exact([
        [tsd_stats["keyed"]["obs_tight"], tsd_stats["keyed"]["obs_n"] - tsd_stats["keyed"]["obs_tight"]],
        [tsd_stats["non_keyed"]["obs_tight"], tsd_stats["non_keyed"]["obs_n"] - tsd_stats["non_keyed"]["obs_tight"]],
    ], alternative="less")[1]) if tsd_stats["keyed"]["obs_n"] > 0 else 1.0
    p_key_lt_nonkey_exact = float(stats.fisher_exact([
        [tsd_stats["keyed"]["obs_exact"], tsd_stats["keyed"]["obs_n"] - tsd_stats["keyed"]["obs_exact"]],
        [tsd_stats["non_keyed"]["obs_exact"], tsd_stats["non_keyed"]["obs_n"] - tsd_stats["non_keyed"]["obs_exact"]],
    ], alternative="less")[1]) if tsd_stats["keyed"]["obs_n"] > 0 else 1.0

    sub_k = df_loc[df_loc["is_keyed"]]
    sub_nk = df_loc[~df_loc["is_keyed"]]
    div_summary = {
        "div_tol_global": div_tol_global,
        "div_tol_by_class": div_tol_by_class,
        "keyed_n": int(len(sub_k)),
        "keyed_med_signed_diff": round(float(sub_k["div_diff_signed"].median()), 3) if len(sub_k) else float("nan"),
        "keyed_med_abs_diff": round(float(sub_k["div_diff_abs"].median()), 3) if len(sub_k) else float("nan"),
        "keyed_frac_within_tol": round(float(sub_k["within_div_tol"].mean()), 4) if len(sub_k) else float("nan"),
        "non_keyed_n": int(len(sub_nk)),
        "non_keyed_med_signed_diff": round(float(sub_nk["div_diff_signed"].median()), 3) if len(sub_nk) else float("nan"),
        "non_keyed_med_abs_diff": round(float(sub_nk["div_diff_abs"].median()), 3) if len(sub_nk) else float("nan"),
        "non_keyed_frac_within_tol": round(float(sub_nk["within_div_tol"].mean()), 4) if len(sub_nk) else float("nan"),
    }

    # GO gate evaluation (strictly per PREREG.md)
    gate_fdr_shuf = (n_acc > 0 and fdr_shuf_u95 <= 0.05)
    gate_tsd_not_above_null = (tsd_keyed_rep["p_obs_gt_null_tight"] >= 0.05 and tsd_keyed_rep["p_obs_gt_null_exact"] >= 0.05)
    gate_zero_part_tier = True  # labels-only relation relabeling
    go_verdict = "GO" if (gate_fdr_shuf and gate_tsd_not_above_null and gate_zero_part_tier) else ("NOT_DEMONSTRABLE" if n_acc == 0 else "NO_GO")

    solo_total = int((el["structure"] == "solo_LTR").sum())
    summary = {
        "species": args.species,
        "chroms": chroms,
        "runtime_s": round(time.time() - t0, 2),
        "n_nested_solo_ltrs": n_nested_solo,
        "n_peeled_in_continuous_int_int": len(cands),
        "n_raw_keys_ge4_ge3chr": len(raw_keys),
        "n_accepted_keys": n_acc,
        "n_rejected_keys_h2b": len(rejected_keys),
        "n_keyed_loci": len(keyed_cids),
        "solo_ltr_total_before": solo_total,
        "independent_solo_ltr_after": solo_total - len(keyed_cids),
        "relations_relabelled_nested_to_inherited": len(keyed_cids),
        "partition_changes": 0,
        "tier_changes": 0,
        "h2b_body_tol_meta": body_tol_meta,
        "h2b_audit_keys": h2b_audit_keys,
        "null_shuffled_pos": {
            "n_reps": n_reps,
            "total_null_keys": tot_null_keys,
            "mean_null_keys_per_rep": round(mean_null_keys, 4),
            "null_keys_u95_per_rep": round(null_u95_keys, 4),
            "fdr_est": round(fdr_shuf_est, 4),
            "fdr_u95": round(fdr_shuf_u95, 4),
        },
        "null_opp_orient_mirror": {
            "mirror_keys_ge4_ge3chr": opp_mirror_hits,
            "mirror_loci_total": opp_mirror_loci,
            "fdr_est": round(fdr_opp_est, 4),
            "fdr_u95": round(fdr_opp_u95, 4),
        },
        "tsd_keyed": tsd_keyed_rep,
        "tsd_non_keyed": tsd_nonkeyed_rep,
        "tsd_keyed_vs_nonkeyed_p_less": {"tight": round(p_key_lt_nonkey_tight, 6), "exact": round(p_key_lt_nonkey_exact, 6)},
        "divergence": div_summary,
        "go_gates": {
            "fdr_shuf_u95_le_5pct": gate_fdr_shuf,
            "tsd_not_above_null": gate_tsd_not_above_null,
            "zero_partition_and_tier_changes": gate_zero_part_tier,
            "verdict": go_verdict,
        },
        "rejected_keys_detail": rejected_keys,
    }
    atomic_write_json(summary, f"{out_prefix}_summary.json")
    fasta.close()

    print("\n=== E3 SUMMARY ===")
    print(json.dumps({k: v for k, v in summary.items() if k != "rejected_keys_detail"}, indent=2))
    if len(df_keys):
        print("\n=== E3 ACCEPTED KEYS ===")
        print(df_keys[["key_id", "host_model", "ltr_model", "rel_orient", "med_cons_pos", "raw_loci", "indep_loci", "indep_chroms", "tsd_tight_rate", "tsd_null_tight_rate", "med_div_diff_signed", "frac_within_div_tol"]].to_string(index=False))


if __name__ == "__main__":
    main()
