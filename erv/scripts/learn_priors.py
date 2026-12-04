#!/usr/bin/env python3
"""
Genome-learned priors for Agent Neon v0.5 (zero curated catalogues, zero hard-coded family names).
All priors are learned strictly from the provided (development) chromosomes only!

Currently implements:
  - Phase 1b: Per-family TSD length (4, 5, or 6 bp), shrunk toward the ERV-class mode;
    a family overrides its class mode only with clear enrichment over shifted-flank null.
"""

import argparse
import bisect
import collections
import json
import os
import pickle
import sys
import time

V05_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(V05_DIR, "scripts"))
from seq_utils import IndexedFasta, _is_low_complexity_kmer


def _has_exact_edge_kmer(fasta, chrom, s, e, k, delta_out=1, delta_in=0):
    clen = fasta.chrom_len(chrom)
    if clen == 0 or s <= k + delta_out + 5 or e >= clen - (k + delta_out + 5) or e < s:
        return False
    l_seq = fasta.fetch(chrom, s - delta_out - k, s - 1 + delta_in)
    r_seq = fasta.fetch(chrom, e + 1 - delta_in, e + delta_out + k)
    if len(l_seq) < k or len(r_seq) < k:
        return False
    l_set = {l_seq[i:i + k] for i in range(len(l_seq) - k + 1) if not _is_low_complexity_kmer(l_seq[i:i + k])}
    if not l_set:
        return False
    return any(r_seq[j:j + k] in l_set for j in range(len(r_seq) - k + 1))


def learn_family_tsd_lengths(chroms, erv_by_chrom, x2_by_chrom, fasta_path):
    """
    Learn per-family TSD length (4, 5, or 6 bp) from structurally supported X2 LTR pairs
    and intact low-wear solo LTRs on `chroms` (development chromosomes ONLY), compared
    against 5 shifted-flank nulls, with shrinkage toward the ERV-class mode.
    """
    t0 = time.time()
    fasta = IndexedFasta(fasta_path)
    shifts = (-200, -140, -100, 100, 140)

    obs_cls = collections.defaultdict(lambda: {4: 0, 5: 0, 6: 0, "n": 0})
    null_cls = collections.defaultdict(lambda: {4: 0.0, 5: 0.0, 6: 0.0})
    obs_fam = collections.defaultdict(lambda: {4: 0, 5: 0, 6: 0, "n": 0, "cls": ""})
    null_fam = collections.defaultdict(lambda: {4: 0.0, 5: 0.0, 6: 0.0})

    def record(c, s, e, fam, cls):
        m6 = _has_exact_edge_kmer(fasta, c, s, e, 6)
        m5 = (not m6) and _has_exact_edge_kmer(fasta, c, s, e, 5)
        m4 = (not m6) and (not m5) and _has_exact_edge_kmer(fasta, c, s, e, 4)
        n6 = n5 = n4 = 0.0
        n_sh = 0
        clen = fasta.chrom_len(c)
        for sh in shifts:
            if s + sh > 30 and e + sh < clen - 30:
                n_sh += 1
                s6 = _has_exact_edge_kmer(fasta, c, s + sh, e + sh, 6)
                s5 = (not s6) and _has_exact_edge_kmer(fasta, c, s + sh, e + sh, 5)
                s4 = (not s6) and (not s5) and _has_exact_edge_kmer(fasta, c, s + sh, e + sh, 4)
                n6 += float(s6)
                n5 += float(s5)
                n4 += float(s4)
        if n_sh == 0:
            return
        n6 /= n_sh
        n5 /= n_sh
        n4 /= n_sh
        for do, dn, key in ((obs_cls, null_cls, cls), (obs_fam, null_fam, fam)):
            do[key]["n"] += 1
            do[key][6] += int(m6)
            do[key][5] += int(m5)
            do[key][4] += int(m4)
            dn[key][6] += n6
            dn[key][5] += n5
            dn[key][4] += n4
        obs_fam[fam]["cls"] = cls

    # 1. Structurally supported X2 LTR pairs
    for c in chroms:
        frags = erv_by_chrom.get(c, [])
        if not frags:
            continue
        f_starts = [f["start"] for f in frags]
        seen = set()
        for x in x2_by_chrom.get(c, []):
            if x["similarity"] < 70.0:
                continue
            sk = (x["start"] // 50, x["end"] // 50)
            if sk in seen:
                continue
            lo = bisect.bisect_left(f_starts, x["start"] - 1000)
            hi = bisect.bisect_right(f_starts, x["end"] + 100)
            l_l, r_l = [], []
            for f in frags[lo:hi]:
                if f["part"] == "LTR" and not f["is_non_erv"]:
                    ov_l = min(f["end"], x["ltr5_end"]) - max(f["start"], x["ltr5_start"]) + 1
                    ov_r = min(f["end"], x["ltr3_end"]) - max(f["start"], x["ltr3_start"]) + 1
                    flen = max(1, f["end"] - f["start"] + 1)
                    if ov_l >= 0.5 * min(flen, x["ltr5_end"] - x["ltr5_start"] + 1):
                        l_l.append(f)
                    elif ov_r >= 0.5 * min(flen, x["ltr3_end"] - x["ltr3_start"] + 1):
                        r_l.append(f)
            if not (l_l and r_l):
                continue
            l0 = max(l_l, key=lambda z: z["end"] - z["start"])
            r0 = max(r_l, key=lambda z: z["end"] - z["start"])
            if l0["strand"] != r0["strand"] or l0["eff_class"] != r0["eff_class"]:
                continue
            seen.add(sk)
            record(c, l0["start"], r0["end"], l0["frame_model"], l0["eff_class"])

    # 2. Intact low-wear solo LTRs (wear <= 5 bp, capped at 300/family) for full family coverage
    per_fam = collections.Counter()
    for c in chroms:
        for f in erv_by_chrom.get(c, []):
            if f["part"] != "LTR" or f["is_non_erv"]:
                continue
            w5 = max(0, f["cons_start"] - 1)
            w3 = max(0, f["frame_model_len"] - f["cons_end"])
            if max(w5, w3) <= 5 and per_fam[f["frame_model"]] < 300:
                per_fam[f["frame_model"]] += 1
                record(c, f["start"], f["end"], f["frame_model"], f["eff_class"])

    fasta.close()

    tsd_map = {}
    cls_modes = {}
    for cls, d in sorted(obs_cls.items()):
        n = max(1, d["n"])
        ex = {k: (d[k] - null_cls[cls][k]) / n for k in (4, 5, 6)}
        bk = max((4, 5, 6), key=lambda k: ex[k])
        cls_modes[cls] = bk
        tsd_map[cls] = bk
        print(f"  [TSD prior] {cls:16s} (n={n:6d}): mode={bk} bp (ex4={ex[4]:.3f}, ex5={ex[5]:.3f}, ex6={ex[6]:.3f})", flush=True)

    n_ov = 0
    for fam, d in sorted(obs_fam.items()):
        cls = d["cls"]
        cm = cls_modes.get(cls, 5)
        n = d["n"]
        if n < 20:
            tsd_map[fam] = cm
            continue
        ex = {k: (d[k] - null_fam[fam][k]) / n for k in (4, 5, 6)}
        bk = max((4, 5, 6), key=lambda k: ex[k])
        ratio = d[bk] / max(0.5, null_fam[fam][bk])
        if bk != cm and ex[bk] >= 0.04 and ratio >= 3.0 and (ex[bk] - ex[cm]) >= 0.02:
            tsd_map[fam] = bk
            n_ov += 1
        else:
            tsd_map[fam] = cm

    print(f"  [TSD prior] Learned {len(tsd_map)} entries ({n_ov} family overrides) in {time.time() - t0:.1f}s.", flush=True)
    return tsd_map


def learn_ltr_int_compat_graph(chroms, erv_by_chrom, ne_by_chrom):
    """
    Learn LTR <-> internal model compatibility graph strictly from development chromosomes
    via same-strand vs opposite-strand log-odds of tight adjacency (post-Wave-0-peel
    g_coll <= 50 bp with consensus ends in contact). Zero hand-made lists or family names.
    Returns dict[(int_model, ltr_model)] -> float empirical-Bayes log-odds (>= 1.0).
    """
    import math
    t0 = time.time()
    same = collections.Counter()
    opp = collections.Counter()
    for c in chroms:
        frags = [f for f in erv_by_chrom.get(c, []) if not f["is_non_erv"]]
        ne_list = ne_by_chrom.get(c, [])
        ne_sts = [x[0] for x in ne_list]
        n = len(frags)
        for i in range(n):
            fl = frags[i]
            for j in range(i + 1, min(n, i + 6)):
                fr = frags[j]
                g_raw = fr["start"] - fl["end"] - 1
                if g_raw > 25000:
                    break
                if g_raw < -200 or fl["eff_class"] != fr["eff_class"] or fl["part"] == fr["part"]:
                    continue
                gs, ge = fl["end"] + 1, fr["start"] - 1
                peel_bp = 0
                if ge >= gs and ne_list:
                    idx = bisect.bisect_left(ne_sts, gs - 50)
                    mdiv = max(fl["div"], fr["div"])
                    ivs = []
                    while idx < len(ne_list):
                        beg, end, st, rmid, div, ft, cls, rn, cov, rl, is_mob, is_simp = ne_list[idx]
                        if beg > ge + 50:
                            break
                        os_, oe_ = max(beg, gs), min(end, ge)
                        if oe_ >= os_ and (oe_ - os_ + 1) / max(1, end - beg + 1) >= 0.75:
                            if (is_mob and (div <= mdiv + 6.0 or (cov >= 0.70 and div <= mdiv + 10.0) or (ft in ("SINE", "Retroposon") and div <= 16.0))) or is_simp:
                                ivs.append((os_, oe_))
                        idx += 1
                    if ivs:
                        ivs.sort()
                        m = [list(ivs[0])]
                        for s, e in ivs[1:]:
                            if s <= m[-1][1] + 1:
                                m[-1][1] = max(m[-1][1], e)
                            else:
                                m.append([s, e])
                        peel_bp = sum(e - s + 1 for s, e in m)
                if g_raw - peel_bp > 50:
                    continue
                fa, fb = (fl, fr) if fl["strand"] == "+" else (fr, fl)
                if fa["part"] == "LTR":
                    w_ltr = fa["frame_model_len"] - fa["cons_end"]
                    w_int = fb["cons_start"] - 1
                    key = (fb["frame_model"], fa["frame_model"])
                else:
                    w_int = fa["frame_model_len"] - fa["cons_end"]
                    w_ltr = fb["cons_start"] - 1
                    key = (fa["frame_model"], fb["frame_model"])
                if w_ltr <= 100 and w_int <= 200:
                    if fl["strand"] == fr["strand"]:
                        same[key] += 1
                    else:
                        opp[key] += 1

    compat = {}
    for k in set(same.keys()) | set(opp.keys()):
        ns, no = same[k], opp[k]
        if ns < 1:
            continue
        lo = math.log((ns + 0.5) / (no + 0.5))
        if lo >= 1.0:
            compat[k] = round(lo, 3)
    print(f"  [Compat LTR-int] Learned {len(compat)} enriched pairs (LO>=1.0) in {time.time() - t0:.1f}s.", flush=True)
    return compat


def learn_cross_model_compat_graph(chroms, erv_by_chrom, ne_by_chrom):
    """
    Learn cross-model compatibility graph for same-part (int_int and LTR_LTR) cross-model
    seams strictly from development chromosomes via out-of-fold cross-fitted enrichment
    (same_oof >= 5 and same_oof / (opp_oof + 0.5) >= 10.0) with Empirical-Bayes shrinkage
    toward null for low-count pairs.
    Returns dict[(model_a, model_b)] -> float shrunk log-odds.
    """
    import math
    t0 = time.time()
    fold0_chroms = set(chroms[0::2])
    same0, opp0 = collections.Counter(), collections.Counter()
    same1, opp1 = collections.Counter(), collections.Counter()
    for c in chroms:
        s_cnt, o_cnt = (same0, opp0) if c in fold0_chroms else (same1, opp1)
        frags = [f for f in erv_by_chrom.get(c, []) if not f["is_non_erv"]]
        ne_list = ne_by_chrom.get(c, [])
        ne_sts = [x[0] for x in ne_list]
        n = len(frags)
        for i in range(n):
            fl = frags[i]
            for j in range(i + 1, min(n, i + 6)):
                fr = frags[j]
                g_raw = fr["start"] - fl["end"] - 1
                if g_raw > 25000:
                    break
                if g_raw < -200 or fl["eff_class"] != fr["eff_class"] or fl["part"] != fr["part"]:
                    continue
                if fl["frame_model"] == fr["frame_model"]:
                    continue
                gs, ge = fl["end"] + 1, fr["start"] - 1
                peel_bp = 0
                if ge >= gs and ne_list:
                    idx = bisect.bisect_left(ne_sts, gs - 50)
                    mdiv = max(fl["div"], fr["div"])
                    ivs = []
                    while idx < len(ne_list):
                        beg, end, st, rmid, div, ft, cls, rn, cov, rl, is_mob, is_simp = ne_list[idx]
                        if beg > ge + 50:
                            break
                        os_, oe_ = max(beg, gs), min(end, ge)
                        if oe_ >= os_ and (oe_ - os_ + 1) / max(1, end - beg + 1) >= 0.75:
                            if (is_mob and (div <= mdiv + 6.0 or (cov >= 0.70 and div <= mdiv + 10.0) or (ft in ("SINE", "Retroposon") and div <= 16.0))) or is_simp:
                                ivs.append((os_, oe_))
                        idx += 1
                    if ivs:
                        ivs.sort()
                        m = [list(ivs[0])]
                        for s, e in ivs[1:]:
                            if s <= m[-1][1] + 1:
                                m[-1][1] = max(m[-1][1], e)
                            else:
                                m.append([s, e])
                        peel_bp = sum(e - s + 1 for s, e in m)
                if g_raw - peel_bp > 50:
                    continue
                fa, fb = (fl, fr) if fl["strand"] == "+" else (fr, fl)
                key = (fa["frame_model"], fb["frame_model"])
                if fl["strand"] == fr["strand"]:
                    s_cnt[key] += 1
                else:
                    o_cnt[key] += 1

    compat = {}
    all_keys = set(same0.keys()) | set(opp0.keys()) | set(same1.keys()) | set(opp1.keys())
    two_folds = len(chroms) >= 2
    for k in all_keys:
        if two_folds:
            sel0 = (same0[k] >= 2 and same0[k] / (opp0[k] + 0.5) >= 4.0)
            sel1 = (same1[k] >= 2 and same1[k] / (opp1[k] + 0.5) >= 4.0)
            ns_oof = (same1[k] if sel0 else 0) + (same0[k] if sel1 else 0)
            no_oof = (opp1[k] if sel0 else 0) + (opp0[k] if sel1 else 0)
        else:
            ns_oof, no_oof = same0[k], opp0[k]
        if ns_oof >= 5 and ns_oof / (no_oof + 0.5) >= 10.0:
            # Empirical-Bayes shrinkage toward null for low-count pairs
            lo = math.log((ns_oof + 0.5) / (no_oof + 1.0))
            if lo >= 1.0:
                compat[k] = round(lo, 3)
    print(f"  [Compat cross-model] Learned {len(compat)} cross-fitted enriched pairs (ns_oof>=5, enr>=10) in {time.time() - t0:.1f}s.", flush=True)
    return compat


def learn_recurrent_junctions(chroms, erv_by_chrom, ne_by_chrom, ltr_int_compat, fasta_path, min_indep=3):
    """
    Unified Phase 3 recurrent-junction learner (merges P3a exact cross-model junctions & P3d
    recurrent inherited deletions into one prior):
    Learns exact coordinate junctions (ce_a +-15 bp, cs_b +-15 bp) recurring across >= min_indep
    independent loci (non-homologous +-500 bp host flanks, 12-mer overlap <= 0.15) with 0 opp
    matches (or >=10x enrichment for ni>=5 on inherited deletions).
    Returns dict[(ma, mb)] -> list of (kind, med_ce, med_cs, med_g, scale, ni) where:
      - kind == 'cross': non-sibling ma != mb (g_coll <= 500, |div_a - div_b| <= 8%), lowers S_family only
      - kind == 'del'  : same-model int_int (g_coll <= 300) or compat LTR-int (g_coll <= 50) with m - g_coll >= 150, scales S_del only
    """
    import math
    from seq_utils import revcomp
    t0 = time.time()
    fasta = IndexedFasta(fasta_path)
    same_by_k = collections.defaultdict(list)
    opp_by_k = collections.defaultdict(list)
    for c in chroms:
        frags = [f for f in erv_by_chrom.get(c, []) if not f["is_non_erv"]]
        ne_list = ne_by_chrom.get(c, [])
        ne_sts = [x[0] for x in ne_list]
        n = len(frags)
        for i in range(n):
            fl = frags[i]
            for j in range(i + 1, min(n, i + 5)):
                fr = frags[j]
                g_raw = fr["start"] - fl["end"] - 1
                if g_raw > 25000:
                    break
                if g_raw < -300 or fl["eff_class"] != fr["eff_class"] or (fl["part"] == "LTR" and fr["part"] == "LTR"):
                    continue
                gs, ge = fl["end"] + 1, fr["start"] - 1
                peel_bp = 0
                if ge >= gs and ne_list:
                    idx = bisect.bisect_left(ne_sts, gs - 50)
                    mdiv = max(fl["div"], fr["div"])
                    ivs = []
                    while idx < len(ne_list):
                        beg, end, st, rmid, div, ft, cls, rn, cov, rl, is_mob, is_simp = ne_list[idx]
                        if beg > ge + 50:
                            break
                        os_, oe_ = max(beg, gs), min(end, ge)
                        if oe_ >= os_ and (oe_ - os_ + 1) / max(1, end - beg + 1) >= 0.75:
                            if (is_mob and (div <= mdiv + 6.0 or (cov >= 0.70 and div <= mdiv + 10.0) or (ft in ("SINE", "Retroposon") and div <= 16.0))) or is_simp:
                                ivs.append((os_, oe_))
                        idx += 1
                    if ivs:
                        ivs.sort()
                        mrg = [list(ivs[0])]
                        for s, e in ivs[1:]:
                            if s <= mrg[-1][1] + 1:
                                mrg[-1][1] = max(mrg[-1][1], e)
                            else:
                                mrg.append([s, e])
                        peel_bp = sum(e - s + 1 for s, e in mrg)
                g_coll = max(0, g_raw - peel_bp)
                if g_coll > 10000:
                    continue
                fa, fb = (fl, fr) if fl["strand"] == "+" else (fr, fl)
                same = (fl["strand"] == fr["strand"])
                rec = (c, fl["start"], fr["end"], fl["strand"], fa["cons_end"], fb["cons_start"], g_coll)
                # 1. Cross-model exact junction candidate (P3a)
                if g_coll <= 500 and fa["frame_model"] != fb["frame_model"] and abs(fa["div"] - fb["div"]) <= 8.0:
                    k = ("cross", fa["frame_model"], fb["frame_model"])
                    (same_by_k if same else opp_by_k)[k].append(rec)
                # 2. Inherited deletion candidate (P3d)
                is_del_elig = (
                    (fa["part"] == fb["part"] and fa["frame_model"] == fb["frame_model"] and g_coll <= 300)
                    or (fa["part"] != fb["part"] and g_coll <= 50 and ((fa["frame_model"], fb["frame_model"]) in ltr_int_compat or (fb["frame_model"], fa["frame_model"]) in ltr_int_compat))
                )
                if is_del_elig and g_raw >= -200:
                    m = (fb["cons_start"] - fa["cons_end"] - 1) if fa["part"] == fb["part"] else ((fa["frame_model_len"] - fa["cons_end"]) + (fb["cons_start"] - 1))
                    if m - g_coll >= 150:
                        k = ("del", fa["frame_model"], fb["frame_model"])
                        (same_by_k if same else opp_by_k)[k].append(rec)
                # 3. Recurrent unannotated insertion relative to consensus (H2, third arm of unified prior)
                if (j == i + 1 and fa["part"] == "internal" and fb["part"] == "internal"
                        and fa["frame_model"] == fb["frame_model"] and g_coll >= 300):
                    m_ins = fb["cons_start"] - fa["cons_end"] - 1
                    if abs(m_ins) <= 50:
                        k = ("ins", fa["frame_model"], fb["frame_model"])
                        (same_by_k if same else opp_by_k)[k].append(rec)

    flank_cache = {}
    def flank_k12(c, s, e, st):
        ck = (c, s, e, st)
        if ck not in flank_cache:
            lseq = fasta.fetch(c, max(1, s - 500), s - 1)
            rseq = fasta.fetch(c, e + 1, e + 500)
            seq = (lseq + "N" + rseq) if st == "+" else (revcomp(rseq) + "N" + revcomp(lseq))
            flank_cache[ck] = {seq[i:i + 12] for i in range(0, len(seq) - 11, 2) if "N" not in seq[i:i + 12]}
        return flank_cache[ck]

    def indep_count(members, require_spatial=False):
        indep = []  # list of (chrom, start, kmer_set)
        for m in members:
            c, s, e, st = m[0], m[1], m[2], m[3]
            if require_spatial and any(oc == c and abs(s - os_) < 1_000_000 for oc, os_, _ in indep):
                continue
            km = flank_k12(c, s, e, st)
            if any(min(len(km), len(okm)) > 0 and len(km & okm) / min(len(km), len(okm)) > 0.15 for _, _, okm in indep):
                continue
            indep.append((c, s, km))
        return len(indep)

    out = collections.defaultdict(list)
    near_misses = []
    n_cross = n_del = n_ins = 0
    for (kind, ma, mb), recs in same_by_k.items():
        if len(recs) < min_indep:
            continue
        r_sub = sorted(recs, key=lambda r: (r[4], r[5], r[6]))
        used = [False] * len(r_sub)
        orecs = opp_by_k.get((kind, ma, mb), [])
        if kind == "ins":
            # Order centers by descending neighborhood size so boundary outliers never split a dense cluster
            cand_order = sorted(
                range(len(r_sub)),
                key=lambda idx: (
                    -sum(1 for q in r_sub if abs(q[4] - r_sub[idx][4]) <= 15 and abs(q[5] - r_sub[idx][5]) <= 15 and abs(q[6] - r_sub[idx][6]) <= max(20, int(0.20 * r_sub[idx][6]))),
                    idx,
                ),
            )
        else:
            cand_order = range(len(r_sub))
        for i in cand_order:
            if used[i]:
                continue
            r = r_sub[i]
            ce0, cs0, g0 = r[4], r[5], r[6]
            tol_g = max(20, int(0.20 * g0)) if kind in ("cross", "ins") else 10**9
            if kind == "ins":
                mem_idx = [j for j, q in enumerate(r_sub) if not used[j] and abs(q[4] - ce0) <= 15 and abs(q[5] - cs0) <= 15 and abs(q[6] - g0) <= tol_g]
            else:
                mem_idx = [i]
                for j in range(i + 1, len(r_sub)):
                    if r_sub[j][4] - ce0 > 15:
                        break
                    if not used[j] and abs(r_sub[j][5] - cs0) <= 15 and abs(r_sub[j][6] - g0) <= tol_g:
                        mem_idx.append(j)
            mem = [r_sub[j] for j in mem_idx]
            if len(mem) < min_indep:
                continue
            ni = indep_count(mem, require_spatial=True)
            if ni >= min_indep:
                for j in mem_idx:
                    used[j] = True
                omem = [o for o in orecs if abs(o[4] - ce0) <= 15 and abs(o[5] - cs0) <= 15 and abs(o[6] - g0) <= tol_g]
                noi = indep_count(omem, require_spatial=False) if omem else 0
                enr = ni / (noi + 0.5)
                med_ce = sorted(x[4] for x in mem)[len(mem) // 2]
                med_cs = sorted(x[5] for x in mem)[len(mem) // 2]
                med_g = sorted(x[6] for x in mem)[len(mem) // 2]
                if ni >= min_indep and enr >= 10.0:
                    scale = round(max(0.0, 1.0 - min(1.0, math.log(enr) / 4.0)), 3) if kind in ("del", "ins") else 1.0
                    if kind == "ins":
                        out[(ma, mb)].append((kind, med_ce, med_cs, med_g, scale, ni, "count"))
                        n_ins += 1
                    else:
                        out[(ma, mb)].append((kind, med_ce, med_cs, med_g, scale, ni))
                        if kind == "cross":
                            n_cross += 1
                        else:
                            n_del += 1
                elif kind == "ins" and enr >= 4.0:
                    gs_m = [x[6] for x in mem]
                    near_misses.append({
                        "model": ma, "med_ce": med_ce, "med_cs": med_cs,
                        "len_min": min(gs_m), "len_max": max(gs_m), "med_g": med_g,
                        "n_indep": ni, "n_opp": noi, "enr": round(enr, 2),
                        "n_raw": len(mem), "chroms": sorted({x[0] for x in mem}),
                    })
    fasta.close()
    print(f"  [Recurrent junctions] Learned {n_cross} cross-model + {n_del} inherited-deletion + {n_ins} recurrent-insertion junctions across {len(out)} model pairs ({len(near_misses)} H2 near-misses) in {time.time() - t0:.1f}s.", flush=True)
    return dict(out), near_misses


def learn_promiscuous_models(chroms, erv_by_chrom, max_gap=200):
    """
    v0.5.1 H3: Generic genome-learned detector for promiscuous internal models that capture
    a conserved motif shared across ERV classes (zero hand-made model lists).
    Flags an internal model when it lies tightly adjacent (<=max_gap bp) on the same strand
    to >=6 distinct internal models of a DIFFERENT eff_class, with >=5x partner enrichment
    and >=10x pair enrichment over the opposite-strand expectation.
    """
    t0 = time.time()
    s_p = collections.defaultdict(set)
    o_p = collections.defaultdict(set)
    s_c = collections.Counter()
    o_c = collections.Counter()
    for c in chroms:
        frags = [f for f in erv_by_chrom.get(c, []) if not f["is_non_erv"] and f["part"] == "internal"]
        frags.sort(key=lambda x: (x["start"], x["end"]))
        n = len(frags)
        for i in range(n):
            fa = frags[i]
            ma = fa["frame_model"]
            for j in range(i + 1, min(n, i + 6)):
                fb = frags[j]
                if fb["start"] - fa["end"] - 1 > max_gap:
                    break
                mb = fb["frame_model"]
                if ma == mb or fa["eff_class"] == fb["eff_class"]:
                    continue
                if fa["strand"] == fb["strand"]:
                    s_p[ma].add(mb); s_p[mb].add(ma)
                    s_c[ma] += 1; s_c[mb] += 1
                else:
                    o_p[ma].add(mb); o_p[mb].add(ma)
                    o_c[ma] += 1; o_c[mb] += 1
    prom = set()
    for m in sorted(s_p):
        ns, no = len(s_p[m]), len(o_p[m])
        if ns >= 6 and ns / (no + 0.5) >= 5.0 and s_c[m] / (o_c[m] + 0.5) >= 10.0:
            prom.add(m)
    print(f"  [Promiscuous H3] Learned {len(prom)} cross-class promiscuous internal models ({sorted(prom)}) in {time.time() - t0:.1f}s.", flush=True)
    return prom


def load_consensus_fasta(fa_path, add_int_alias=False):
    seqs = {}
    cur = None
    buf = []
    with open(fa_path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur and buf:
                    s = "".join(buf).upper()
                    seqs[cur] = s
                    if add_int_alias and not cur.endswith("-int"):
                        seqs[cur + "-int"] = s
                cur = line[1:].split()[0].strip()
                buf = []
            else:
                buf.append(line.strip())
    if cur and buf:
        s = "".join(buf).upper()
        seqs[cur] = s
        if add_int_alias and not cur.endswith("-int"):
            seqs[cur + "-int"] = s
    return seqs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chroms", required=True)
    ap.add_argument("--erv-pkl", required=True)
    ap.add_argument("--ne-pkl", default="")
    ap.add_argument("--ev-idx-in", required=True)
    ap.add_argument("--ev-idx-out", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--cons-fa", default="")
    ap.add_argument("--cons-int-alias", action="store_true")
    ap.add_argument("--domains-pkl", default="")
    ap.add_argument("--learn-tsd", action="store_true")
    ap.add_argument("--learn-ltr-int", action="store_true")
    ap.add_argument("--learn-cross", action="store_true")
    ap.add_argument("--learn-junc", action="store_true")
    ap.add_argument("--learn-dels", action="store_true")
    ap.add_argument("--learn-prom", action="store_true")
    args = ap.parse_args()

    chroms = [c.strip() for c in args.chroms.split(",") if c.strip()]
    with open(args.erv_pkl, "rb") as fh:
        erv = pickle.load(fh)
    with open(args.ev_idx_in, "rb") as fh:
        ev = pickle.load(fh)

    if args.learn_tsd:
        ev["family_tsd_len"] = learn_family_tsd_lengths(chroms, erv, ev.get("x2_by_chrom", {}), args.fasta)
    ne = None
    if args.learn_ltr_int or args.learn_cross or args.learn_junc or args.learn_dels:
        with open(args.ne_pkl, "rb") as fh:
            ne = pickle.load(fh)
    if args.learn_ltr_int:
        ev["ltr_int_compat"] = learn_ltr_int_compat_graph(chroms, erv, ne)
        ev["partner_map"] = {}
        ev["int_to_ltrs"] = {}
        ev["ltr_to_ints"] = {}
        # Build top-2 strong internal partners per LTR directly from ltr_int_compat
        l2i = collections.defaultdict(list)
        for (im, lm), lo in ev["ltr_int_compat"].items():
            if lo >= 1.5:
                l2i[lm].append((lo, im))
        ev["ltr_top_ints"] = {lm: [im for _, im in sorted(lst, reverse=True)[:2]] for lm, lst in l2i.items()}
    if args.learn_cross:
        ev["cross_compat"] = learn_cross_model_compat_graph(chroms, erv, ne)
        # Explicitly delete ALL hand-made pair maps, sibling tables, and defect/X4/X1 lookups -> 0 hand-made entries!
        ev["internal_pair_maps"] = {}
        ev["ltr_pair_maps"] = {}
        ev["int_siblings"] = {}
        ev["int_hubs"] = {}
        ev["ltr_siblings"] = {}
        ev["defects_by_model"] = {}
        ev["x4_by_pair"] = {}
        ev["x1_by_pair"] = {}
    if args.learn_junc or args.learn_dels:
        ev["recurrent_junctions"], ev["h2_near_misses"] = learn_recurrent_junctions(
            chroms, erv, ne, ev.get("ltr_int_compat", {}), args.fasta, min_indep=3
        )
    if args.learn_prom:
        ev["promiscuous_models"] = learn_promiscuous_models(chroms, erv)
    if args.cons_fa:
        ev["cons_seqs"] = load_consensus_fasta(args.cons_fa, add_int_alias=args.cons_int_alias)
        print(f"  [Consensi] Loaded {len(ev['cons_seqs'])} consensus sequences from {args.cons_fa}", flush=True)
    if args.domains_pkl:
        with open(args.domains_pkl, "rb") as fh:
            dobj = pickle.load(fh)
        ev["frag_domains"] = dobj.get("frag_domains", {})
        print(f"  [Domains] Loaded {len(ev['frag_domains'])} fragment domain entries from {args.domains_pkl}", flush=True)

    with open(args.ev_idx_out, "wb") as fh:
        pickle.dump(ev, fh, protocol=pickle.HIGHEST_PROTOCOL)
    print(f"Wrote {args.ev_idx_out}", flush=True)


if __name__ == "__main__":
    main()
