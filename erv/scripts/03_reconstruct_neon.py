#!/usr/bin/env python3
"""
Stage 2 (Agent Neon v0.4): Genome-wide ERV reconstruction via
  1. Wave-0 non-ERV TE & bounded microsatellite peeling (from full RepeatMasker .out)
  2. Iterative youngest-first ERV-in-ERV peeling (strict containment, collapsed coordinates)
  3. Task-3 targeted sibling-model relabels (only for clearly mislabelled switch fragments)
  4. Task-2 calibrated self-TSD veto for LTR-internal joins (solo-LTR wins, joined -> alternatives)
  5. Exact K-best laminar provirus-grammar DP ("chain like exons")
  6. Task-1 FDR-anchored confidence grading (T1-T4; seams in >5% FDR bins without independent
     support move to T4 while keeping the join and publishing the alternative)
  7. Global cross-strand non-crossing nesting filter & built-in contract completeness
     (0 missing evidence_source, 0 untraceable T4, 0 geometry/crossing/tx-order violations).

Strictly <= 2 worker processes (local workstation rule).
"""

import argparse
import bisect
import collections
import concurrent.futures
import gc
import hashlib
import json
import math
import os
import pickle
import sys
import time
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from seq_utils import IndexedFasta, check_erv_tsd, check_non_erv_tsd, check_ltr_self_tsd, LTRIdentityScorer
from scoring import evaluate_seam, solve_locus_kbest_dp, lookup_boundary_llr
from watchdog import ResourceWatchdog, atomic_write_json, atomic_write_tsv, run_bounded_pool, set_single_thread_blas
from self_audit_v07 import (
    apply_per_term_demotion,
    build_cons_region_effect_windows,
    compute_a2_per_run,
    compute_element_qa_flags,
    generate_b2_alternatives,
    run_full_self_audit,
    validate_and_prepare_inputs,
)

sys.setrecursionlimit(20000)

NEON_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.environ.get("JOINTER_DATA_ROOT", NEON_DIR)
WORK_DIR = os.path.join(NEON_DIR, "work")
OUT_DIR = os.path.join(NEON_DIR, "out")
FA_PATH = os.environ.get("JOINTER_FASTA", os.path.join(ROOT, "data/GRCh38.primary_assembly.genome.fa"))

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


def lookup_seam_fdr(seam_type, score, fdr_lookup, fam_compat=""):
    if not fdr_lookup:
        return None
    if fam_compat.startswith("cross_compat(") and "cross_compat|all" in fdr_lookup:
        return fdr_lookup["cross_compat|all"].get("fdr_est")
    sgrp = "LTR-int" if seam_type in ("5LTR_int", "int_3LTR") else seam_type
    sb = score_bin_label(score)
    rec = fdr_lookup.get(f"{sgrp}|{sb}")
    return rec.get("fdr_est") if rec is not None else None


def get_structure(roles, frags):
    if len(frags) == 1 and frags[0]["is_non_erv"]:
        return "non_ERV"
    has_5 = "5LTR" in roles
    has_i = "int" in roles
    has_3 = "3LTR" in roles
    if has_5 and has_i and has_3:
        return "5LTR-int-3LTR"
    if has_5 and has_i:
        return "5LTR-int"
    if has_i and has_3:
        return "int-3LTR"
    if has_i:
        return "int_only"
    return "solo_LTR"


def outer_wear(frags, roles, strand):
    first = frags[0]
    last = frags[-1]
    wear5 = max(0, first["cons_start"] - 1) if first["part"] == "LTR" else 9999
    wear3 = max(0, last["frame_model_len"] - last["cons_end"]) if last["part"] == "LTR" else 9999
    return wear5, wear3


def find_matching_x2(x2_list, x2_starts, ltr5_span, ltr3_span):
    if not x2_list:
        return None
    l_s, l_e = min(ltr5_span[0], ltr3_span[0]), max(ltr5_span[1], ltr3_span[1])
    left_ltr = ltr5_span if ltr5_span[0] <= ltr3_span[0] else ltr3_span
    right_ltr = ltr3_span if ltr5_span[0] <= ltr3_span[0] else ltr5_span
    lo = bisect.bisect_left(x2_starts, l_s - 3000)
    best = None
    for idx in range(lo, len(x2_list)):
        c = x2_list[idx]
        if c["start"] > l_e + 500:
            break
        if c["end"] < l_s - 500:
            continue
        ov_l = min(left_ltr[1], c["ltr5_end"]) - max(left_ltr[0], c["ltr5_start"]) + 1
        ov_r = min(right_ltr[1], c["ltr3_end"]) - max(right_ltr[0], c["ltr3_start"]) + 1
        min_l = min(left_ltr[1] - left_ltr[0] + 1, c["ltr5_end"] - c["ltr5_start"] + 1)
        min_r = min(right_ltr[1] - right_ltr[0] + 1, c["ltr3_end"] - c["ltr3_start"] + 1)
        if ov_l >= 0.5 * max(1, min_l) and ov_r >= 0.5 * max(1, min_r):
            rank = (1 if c["finder_agrees"] else 0, 1 if c["tsd5_exact"] else 0, c["similarity"])
            if best is None or rank > best[0]:
                best = (rank, c)
    return best[1] if best else None


def _get_fam_tsd_k(ev, frag):
    ftsd = ev.get("family_tsd_len", {}) if ev else {}
    return int(ftsd.get(frag["frame_model"], ftsd.get(f"CLASS:{frag['eff_class']}", 5)))


def _eval_fam_tsd(fasta, chrom, s, e, w5, w3, tsd, k_fam, max_wear_4=15, fix_k4=False):
    """Evaluate exact/tight TSD match using genome-learned family TSD length (4, 5, or 6 bp)."""
    wmax = max(w5, w3)
    if k_fam == 4:
        ok4 = (wmax <= max_wear_4 and check_ltr_self_tsd(fasta, chrom, s, e, w5, w3, k=4, delta_out=1, delta_in=0, max_wear=max_wear_4)[0])
        if fix_k4:
            return (tsd["tsd6_tight"] or ok4), (tsd["tsd6_exact"] or ok4)
        return (tsd["tsd6_tight"] or tsd["tsd5_tight"] or ok4), (tsd["tsd6_exact"] or tsd["tsd5_exact"] or ok4)
    if k_fam == 6:
        return tsd["tsd6_tight"], tsd["tsd6_exact"]
    return (tsd["tsd6_tight"] or (tsd["tsd5_tight"] and wmax <= 35)), (tsd["tsd6_exact"] or (tsd["tsd5_exact"] and wmax <= 35))


def _lookup_calibrated_end_llr(calib, ltr5_model, ltr3_model, erv_class, avg_ltr_div, ltr_ident, abp, has_x2):
    """
    TEjoiner v0.8 E1: Calibrated outer-end log-likelihood ratio (natural log).
    Combines LTR-pair identity LLR and X2 LLR via max(LLR_identity, LLR_X2) (never their sum).
    """
    llr_id = None
    if ltr_ident is not None and abp is not None and abp >= 80:
        div_bins = calib["div_bins"]
        db = len(div_bins) - 1
        for i, (lo, hi) in enumerate(div_bins):
            if lo <= avg_ltr_div < hi:
                db = i
                break
        id_edges = calib["id_edges"]
        bi = bisect.bisect_right(id_edges, float(ltr_ident)) - 1
        bi = max(0, min(len(calib["id_mids"]) - 1, bi))
        entry = None
        if ltr5_model == ltr3_model:
            entry = calib.get("model_tables", {}).get(f"{ltr5_model}|{db}")
        if entry is None:
            entry = calib.get("class_tables", {}).get(f"{erv_class}|{db}")
        if entry is None:
            entry = calib.get("global_tables", {}).get(str(db))
        if entry is not None:
            llr_id = float(entry["llr"][bi])

    llr_x2 = None
    if has_x2:
        llr_x2 = float(calib.get("llr_x2_by_class", {}).get(erv_class, calib.get("llr_x2_global", 0.0)))

    if llr_id is not None and llr_x2 is not None:
        return max(llr_id, llr_x2), llr_id, llr_x2
    if llr_x2 is not None:
        return llr_x2, llr_id, llr_x2
    if llr_id is not None:
        return llr_id, llr_id, llr_x2
    return 0.0, None, None


def evaluate_outer_ends(fasta, ltr_scorer, chrom, x2_list, x2_starts, chain_frags, roles, params, cache, ev=None):
    strand = chain_frags[0]["strand"]
    ltr5_frags = [f for f, r in zip(chain_frags, roles) if r == "5LTR"]
    ltr3_frags = [f for f, r in zip(chain_frags, roles) if r == "3LTR"]
    if not (ltr5_frags and ltr3_frags):
        return {"end_bonus": 0.0, "tsd_best": "", "tsd5_tight": False, "tsd5_exact": False,
                "tsd6_exact": False, "tsd_fam_tight": False, "tsd_fam_exact": False, "tsd_k": 5,
                "tsd5_null": 1.0, "ltr_ident": None, "ltr_call": "na",
                "x2_id": "", "x2_tsd5": False, "wear_max": 9999}

    l5_s = min(f["start"] for f in ltr5_frags)
    l5_e = max(f["end"] for f in ltr5_frags)
    l3_s = min(f["start"] for f in ltr3_frags)
    l3_e = max(f["end"] for f in ltr3_frags)
    span_s = min(l5_s, l3_s)
    span_e = max(l5_e, l3_e)

    ckey = (l5_s, l5_e, l3_s, l3_e)
    if ckey in cache:
        return cache[ckey]

    tsd = check_erv_tsd(fasta, chrom, span_s, span_e, compute_null=True)
    w5, w3 = outer_wear(chain_frags, roles, strand)
    wmax = max(w5, w3)
    k_fam = _get_fam_tsd_k(ev, ltr5_frags[0])
    fix_k4 = bool(params.get("enable_v07_fix_k4_tsd", False))
    tsd_fam_tight, tsd_fam_exact = _eval_fam_tsd(fasta, chrom, span_s, span_e, w5, w3, tsd, k_fam, max_wear_4=15, fix_k4=fix_k4)

    x2 = find_matching_x2(x2_list, x2_starts, (l5_s, l5_e), (l3_s, l3_e))
    x2_id = x2["x2_id"] if x2 else ""
    x2_tsd5 = bool(x2["tsd5_exact"]) if x2 else False

    seq5 = fasta.fetch(chrom, l5_s, l5_e)
    seq3 = fasta.fetch(chrom, l3_s, l3_e)
    ltr_ident, abp, mlen = ltr_scorer.compare(seq5, seq3)
    avg_ltr_div = 0.5 * (
        sum(f["div"] * (f["end"] - f["start"] + 1) for f in ltr5_frags) / max(1, sum(f["end"] - f["start"] + 1 for f in ltr5_frags))
        + sum(f["div"] * (f["end"] - f["start"] + 1) for f in ltr3_frags) / max(1, sum(f["end"] - f["start"] + 1 for f in ltr3_frags))
    )
    ltr_call = "na"
    if ltr_ident is not None and abp >= 80:
        p90_indep = max(76.0, min(98.0, params["ltr_id_p90_intercept"] - params["ltr_id_p90_slope"] * avg_ltr_div))
        if ltr_ident >= p90_indep:
            ltr_call = "concordant"
        elif ltr_ident <= p90_indep - params["ltr_id_discordant_margin"] and ltr_ident < 75.0:
            ltr_call = "discordant"
        else:
            ltr_call = "neutral"

    bonus = 0.0
    if tsd_fam_tight:
        bonus += params["w_end_tsd_tight"]
    elif tsd_fam_exact:
        bonus += params["w_end_tsd_std"]

    end_id_x2_llr = None
    if params.get("calibrated_end_llr", False) and (ev is not None and ev.get("end_llr_calib") is not None):
        calib = ev["end_llr_calib"]
        end_id_x2_llr, _, _ = _lookup_calibrated_end_llr(
            calib,
            ltr5_frags[0]["frame_model"],
            ltr3_frags[0]["frame_model"],
            ltr5_frags[0]["eff_class"],
            avg_ltr_div,
            ltr_ident,
            abp,
            x2 is not None,
        )
        bonus += end_id_x2_llr
    else:
        if x2 is not None:
            bonus += params["w_end_x2"]
        elif ltr_call == "concordant":
            bonus += params["w_end_ltr_concordant"]
        if ltr_call == "discordant" and x2 is None:
            bonus += params["w_end_ltr_discordant"]

    res = {
        "end_bonus": round(bonus, 3),
        "tsd_best": tsd["tsd_best"],
        "tsd5_tight": tsd["tsd5_tight"],
        "tsd6_tight": tsd["tsd6_tight"],
        "tsd5_exact": tsd["tsd5_exact"],
        "tsd6_exact": tsd["tsd6_exact"],
        "tsd4_exact": tsd["tsd4_exact"],
        "tsd_fam_tight": tsd_fam_tight,
        "tsd_fam_exact": tsd_fam_exact,
        "tsd_k": k_fam,
        "tsd5_null": tsd["tsd5_null"],
        "ltr_ident": ltr_ident,
        "ltr_call": ltr_call,
        "x2_id": x2_id,
        "x2_tsd5": x2_tsd5,
        "wear_max": wmax,
        "end_id_x2_llr": round(end_id_x2_llr, 4) if end_id_x2_llr is not None else None,
    }
    cache[ckey] = res
    return res


def run_strand_dp(strand_frags, ev, params, ne_starts, ne_list,
                  peeled_erv_starts, peeled_erv_spans,
                  pos_by_model_strand, fam_counts, chrom, chrom_len, genome_len,
                  fasta, ltr_scorer, x2_list, x2_starts, end_cache,
                  max_skip_override=None, is_final=False, seam_cache=None, self_tsd_cache=None):
    n = len(strand_frags)
    if n == 0:
        return []

    max_skip = max_skip_override if max_skip_override is not None else params["dp_max_skip"]
    max_raw = params["max_raw_span_cluster"]
    strand = strand_frags[0]["strand"]

    edges_by_i = collections.defaultdict(list)
    all_seams = {}

    for i in range(n):
        fa = strand_frags[i]
        max_j = min(n, i + max_skip + 2)
        for j in range(i + 1, max_j):
            fb = strand_frags[j]
            if strand == "+":
                g_raw = fb["start"] - fa["end"] - 1
                gs, ge = fa["end"] + 1, fb["start"] - 1
            else:
                g_raw = fa["start"] - fb["end"] - 1
                gs, ge = fb["end"] + 1, fa["start"] - 1
            if g_raw > max_raw:
                break
            skipped = strand_frags[i + 1:j] if j > i + 1 else ()
            ckey = None
            if seam_cache is not None:
                lo_p = bisect.bisect_left(peeled_erv_starts, gs - 40000)
                p_ids = []
                while lo_p < len(peeled_erv_spans):
                    es, ee, _, _, eid = peeled_erv_spans[lo_p]
                    if es > ge + 2:
                        break
                    if es >= gs - 2 and ee <= ge + 2:
                        p_ids.append(eid)
                    lo_p += 1
                ckey = (fa["fkey"], fb["fkey"], tuple(sf["fkey"] for sf in skipped), tuple(p_ids))
                if ckey in seam_cache:
                    seam = seam_cache[ckey]
                    if seam is not None and (seam["fam_compat"] != "nonsib_fallback" or seam["score"] > -5.5 or (j == i + 1 and seam["seam_type"] == "int_int" and 300 <= seam["g_coll"] <= 5000)):
                        edges_by_i[i].append((j, seam))
                        all_seams[(i, j)] = seam
                    continue
            seam = evaluate_seam(
                fa, fb, ev, params, ne_starts, ne_list,
                peeled_erv_starts, peeled_erv_spans,
                pos_by_model_strand, fam_counts, chrom_len, genome_len,
                skipped_frags=skipped, fasta=fasta, chrom=chrom, te_tsd_fn=check_non_erv_tsd,
                self_tsd_cache=self_tsd_cache, self_tsd_fn=check_ltr_self_tsd
            )
            if seam_cache is not None:
                seam_cache[ckey] = seam
            if seam is not None and (seam["fam_compat"] != "nonsib_fallback" or seam["score"] > -5.5 or (j == i + 1 and seam["seam_type"] == "int_int" and 300 <= seam["g_coll"] <= 5000)):
                edges_by_i[i].append((j, seam))
                all_seams[(i, j)] = seam

    # F1 (v0.8 overnight, behind internal_ltr_not_end=True): Fix (ii) genome-calibrated boundary
    # plausibility LLR_bnd(u) <= 0.0 applied ONLY to 5LTR_int / int_3LTR seams whose LTR belongs
    # to a block bracketed by a continuous same-model int_int (|m| <= 50) skip edge.
    if params.get("internal_ltr_not_end", False) and (ev is not None and ev.get("f1_bnd_calib") is not None):
        bnd_cal = ev["f1_bnd_calib"]
        bracketed_ltr_idxs = set()
        for (ii, jj), sm in all_seams.items():
            if sm.get("f1_skipped_ltr", False):
                for kk in range(ii + 1, jj):
                    if strand_frags[kk]["part"] == "LTR":
                        bracketed_ltr_idxs.add(kk)
        if bracketed_ltr_idxs:
            for (ii, jj), sm in list(all_seams.items()):
                st_m = sm["seam_type"]
                s_bnd = 0.0
                if st_m == "5LTR_int" and ii in bracketed_ltr_idxs:
                    f_int = strand_frags[jj]
                    u_f = max(0, f_int["cons_start"] - 1) / max(1, f_int["frame_model_len"])
                    s_bnd = lookup_boundary_llr(bnd_cal, "5LTR_int", u_f)
                elif st_m == "int_3LTR" and jj in bracketed_ltr_idxs:
                    f_int = strand_frags[ii]
                    u_f = max(0, f_int["frame_model_len"] - f_int["cons_end"]) / max(1, f_int["frame_model_len"])
                    s_bnd = lookup_boundary_llr(bnd_cal, "int_3LTR", u_f)
                if s_bnd < 0.0:
                    sm_adj = dict(sm)
                    sm_adj["score"] = round(sm["score"] + s_bnd, 4)
                    sm_adj["S_f1_bnd"] = round(s_bnd, 4)
                    all_seams[(ii, jj)] = sm_adj
                    edges_by_i[ii] = [(j2, sm_adj if j2 == jj else s2) for j2, s2 in edges_by_i[ii]]

    loci_ranges = []
    start_l = 0
    max_reach = 0
    for i in range(n):
        for j, _ in edges_by_i.get(i, ()):
            max_reach = max(max_reach, j)
        if i == max_reach:
            loci_ranges.append((start_l, i))
            start_l = i + 1
            max_reach = i + 1

    bounded_ranges = []
    for l0, r0 in loci_ranges:
        if r0 - l0 + 1 <= 40:
            bounded_ranges.append((l0, r0))
        else:
            cur = l0
            while cur <= r0:
                end = min(r0, cur + 35)
                if end < r0:
                    best_cross, best_k = min(
                        (
                            sum(
                                max(0.0, s["score"])
                                for ii in range(cur, k)
                                for jj, s in edges_by_i.get(ii, ())
                                if jj >= k
                            ),
                            k,
                        )
                        for k in range(cur + 20, end + 1)
                    )
                    end = best_k - 1
                bounded_ranges.append((cur, end))
                cur = end + 1

    def end_bonus_fn(cfrags, idxs, roles):
        ch_frags = [cfrags[k] for k in idxs]
        return evaluate_outer_ends(fasta, ltr_scorer, chrom, x2_list, x2_starts, ch_frags, roles, params, end_cache, ev=ev)

    locus_results = []
    for l0, r0 in bounded_ranges:
        cfrags = strand_frags[l0:r0 + 1]
        local_edges = {}
        local_seams = {}
        for i in range(l0, r0 + 1):
            li = i - l0
            le = []
            for j, s in edges_by_i.get(i, ()):
                if j <= r0:
                    lj = j - l0
                    le.append((lj, s))
                    local_seams[(li, lj)] = s
            if le:
                local_edges[li] = le

        kbest = solve_locus_kbest_dp(cfrags, local_edges, end_bonus_fn, params)
        locus_results.append((l0, r0, cfrags, local_seams, kbest))

    return locus_results


def is_peelable_element(elem_frags, roles, fasta, chrom, x2_list, x2_starts, params, ev=None):
    struct = get_structure(roles, elem_frags)
    if struct == "non_ERV":
        return False, "", None
    s = min(f["start"] for f in elem_frags)
    e = max(f["end"] for f in elem_frags)
    strand = elem_frags[0]["strand"]
    w5, w3 = outer_wear(elem_frags, roles, strand)
    k_fam = _get_fam_tsd_k(ev, elem_frags[0])

    fix_k4 = bool(params.get("enable_v07_fix_k4_tsd", False))
    if struct == "5LTR-int-3LTR":
        tsd = check_erv_tsd(fasta, chrom, s, e, compute_null=False)
        ft_tight, ft_exact = _eval_fam_tsd(fasta, chrom, s, e, w5, w3, tsd, k_fam, max_wear_4=15, fix_k4=fix_k4)
        if ft_tight or (k_fam >= 5 and ft_exact):
            return True, "tsd", tsd
        return True, "complete", tsd

    if struct == "solo_LTR":
        min_cs = min(f["cons_start"] for f in elem_frags)
        max_ce = max(f["cons_end"] for f in elem_frags)
        mlen = max(1, elem_frags[0]["frame_model_len"])
        cov = (max_ce - min_cs + 1) / mlen
        max_w = max(params["erv_peel_solo_max_wear"], int(0.15 * mlen) * int(bool(params.get("enable_v06_long_solo_wear", False)) and (e - s + 1) >= 800 and cov >= 0.85))
        if cov >= params["erv_peel_solo_min_cov"] and max(w5, w3) <= max_w:
            tsd = check_erv_tsd(fasta, chrom, s, e, compute_null=False)
            ft_tight, _ = _eval_fam_tsd(fasta, chrom, s, e, w5, w3, tsd, k_fam, max_wear_4=10, fix_k4=fix_k4)
            if ft_tight and (k_fam != 5 or max(w5, w3) <= 15):
                return True, "tsd", tsd
            return True, "complete", tsd
        return True, "weak", None

    return True, "weak", None


def process_chromosome(args):
    if len(args) == 12:
        chrom, frags_all, ne_list, x2_list, ev_lite, params, fam_counts, chrom_len, genome_len, fdr_lookup, switch_status_map, fa_path = args
    else:
        chrom, frags_all, ne_list, x2_list, ev_lite, params, fam_counts, chrom_len, genome_len, fdr_lookup, switch_status_map = args
        fa_path = FA_PATH
    t0 = time.time()
    fasta = IndexedFasta(fa_path)
    ltr_scorer = LTRIdentityScorer()

    ne_starts = [x[0] for x in ne_list]
    x2_starts = [x["start"] for x in x2_list]
    end_cache = {}
    seam_cache = {}
    self_tsd_cache = {}

    pos_by_model_strand = collections.defaultdict(list)
    for f in frags_all:
        if not f["is_non_erv"]:
            pos_by_model_strand[(f["frame_model"], f["strand"])].append(f["start"])
    for k in pos_by_model_strand:
        pos_by_model_strand[k].sort()

    active_map = {f["fkey"]: f for f in frags_all}
    if ev_lite.get("cons_seqs") and not params.get("disable_h4_cross_homology", False):
        from learn_h4_cross_homology import compute_alt_frames
        from scoring import _get_cons_aligner
        for fk, af in compute_alt_frames([chrom], {chrom: frags_all}, _get_cons_aligner(ev_lite), fasta).items():
            active_map[fk]["alt_frame"] = af
    if ev_lite.get("ins_key_cons") and not params.get("disable_f2_hom_key_apply", False):
        from learn_h2b_homology import verify_ins_key_homology
        ev_lite = dict(ev_lite, hom_verified_seams=verify_ins_key_homology(chrom, frags_all, ne_list, ev_lite, fasta))
    peeled_elements = []
    peeled_erv_spans = []
    peeled_erv_starts = []
    peel_temp_counter = 0
    narrow_peel_events = []

    # ==========================================================
    # ITERATIVE PEELING WAVES (skipped if disable_peeling=True)
    # ==========================================================
    max_rounds = 0 if params.get("disable_peeling", False) else params["erv_peel_max_rounds"]
    p1_skip = 2 * int(bool(params.get("enable_v06_peel_skip_and_cost", False)))
    p2_on = bool(params.get("enable_v06_joint_multi_erv_peel", False))
    narrow_peel_on = bool(params.get("enable_narrow_short_flank_peel", False))
    min_narrow_bp = int(params.get("min_narrow_peel_host_frag_bp", 15))
    narrow_max_m = int(params.get("narrow_peel_max_m", 3))
    narrow_max_g = int(params.get("narrow_peel_max_g_coll", 20))
    for rnd in range(1, max_rounds + 1):
        assembled = []
        for strand in ("+", "-"):
            s_frags = [f for f in active_map.values() if f["strand"] == strand]
            if strand == "+":
                s_frags.sort(key=lambda x: (x["start"], x["end"], x["rm_row"]))
            else:
                s_frags.sort(key=lambda x: (-x["end"], -x["start"], x["rm_row"]))
            if not s_frags:
                continue
            lres = run_strand_dp(
                s_frags, ev_lite, params, ne_starts, ne_list,
                peeled_erv_starts, peeled_erv_spans,
                pos_by_model_strand, fam_counts, chrom, chrom_len, genome_len,
                fasta, ltr_scorer, x2_list, x2_starts, end_cache,
                max_skip_override=p1_skip, is_final=False, seam_cache=seam_cache, self_tsd_cache=self_tsd_cache
            )
            for l0, r0, cfrags, local_seams, kbest in lres:
                if not kbest:
                    continue
                best_part = kbest[0][1]
                for idxs, roles, csc, end_ev in best_part:
                    efrags = [cfrags[k] for k in idxs]
                    st_el = get_structure(roles, efrags)
                    s = min(f["start"] for f in efrags)
                    e = max(f["end"] for f in efrags)
                    wdiv = sum(f["div"] * (f["end"] - f["start"] + 1) for f in efrags) / max(1, sum(f["end"] - f["start"] + 1 for f in efrags))
                    assembled.append({
                        "frags": efrags,
                        "roles": roles,
                        "struct": st_el,
                        "score": csc,
                        "end_ev": end_ev,
                        "start": s,
                        "end": e,
                        "strand": strand,
                        "div": wdiv,
                        "eff_class": efrags[0]["eff_class"],
                        "models": set(f["frame_model"] for f in efrags),
                        "fkeys": set(f["fkey"] for f in efrags),
                        "local_seams": [local_seams[(a, b)] for a, b in zip(idxs[:-1], idxs[1:]) if (a, b) in local_seams],
                        "kbest": kbest,
                        "cfrags": cfrags,
                        "all_local_seams": local_seams,
                    })

        if not assembled:
            break

        by_sc = collections.defaultdict(list)
        for f in active_map.values():
            by_sc[(f["strand"], f["eff_class"])].append(f)
        by_sc_starts = {}
        for k in by_sc:
            by_sc[k].sort(key=lambda x: (x["start"], x["end"]))
            by_sc_starts[k] = [x["start"] for x in by_sc[k]]

        # Generalised peeling (P2a + F1): rescue intact single- or multi-fragment LTR roles
        # transiently attached to an adjacent internal piece whenever peeling takes precedence.
        cand_elems = list(assembled)
        f1_on = not params.get("disable_f1_peel_precedence", False)
        for elem in assembled:
            if elem["struct"] in ("5LTR-int", "int-3LTR", "5LTR-int-3LTR"):
                ltr_groups = (
                    [[f for f, r in zip(elem["frags"], elem["roles"]) if r == rl] for rl in ("5LTR", "3LTR")]
                    if f1_on else [[f] for f in elem["frags"] if f["part"] == "LTR"]
                )
                for lfrags in [g for g in ltr_groups if g]:
                    lfks = {f["fkey"] for f in lfrags}
                    lseams = [s for s in elem["local_seams"] if s["fa_key"] in lfks and s["fb_key"] in lfks]
                    cand_elems.append({
                        "frags": lfrags, "roles": tuple("LTR_unknown" for _ in lfrags), "struct": "solo_LTR",
                        "start": min(f["start"] for f in lfrags), "end": max(f["end"] for f in lfrags),
                        "strand": lfrags[0]["strand"], "score": sum(s["score"] for s in lseams), "end_ev": None,
                        "div": sum(f["div"] * (f["end"] - f["start"] + 1) for f in lfrags) / max(1, sum(f["end"] - f["start"] + 1 for f in lfrags)),
                        "eff_class": lfrags[0]["eff_class"], "models": {f["frame_model"] for f in lfrags},
                        "fkeys": lfks, "local_seams": lseams,
                        "kbest": (not f1_on and elem["kbest"]) or [], "cfrags": elem["cfrags"],
                        "all_local_seams": elem["all_local_seams"], "stolen_ltr": True,
                    })

        min_host_bp = params.get("min_peel_host_frag_bp", 40)
        cand_meta = []
        strong_cands = []
        for elem in cand_elems:
            es, ee = elem["start"], elem["end"]
            elen = ee - es + 1
            if elen > 35000:
                continue
            ok_peel, sup_lvl, own_tsd = is_peelable_element(elem["frags"], elem["roles"], fasta, chrom, x2_list, x2_starts, params, ev=ev_lite)
            if not ok_peel:
                continue
            cand_meta.append((elem, es, ee, elen, sup_lvl, own_tsd))
            if p2_on and not elem.get("stolen_ltr", False) and sup_lvl in ("tsd", "complete"):
                strong_cands.append((es, ee, elem, sup_lvl))
        strong_cands.sort(key=lambda x: (x[0], -(x[1] - x[0])))
        strong_starts = [x[0] for x in strong_cands]

        def _host_compat(el, el_sup, is_st, lf, rf, h_strand, h_cls):
            same_sc_l = (el["strand"] == h_strand and el["eff_class"] == h_cls)
            cont_i = (lf["part"] == "internal" and rf["part"] == "internal" and el_sup in ("tsd", "complete"))
            h_mdiv = max(lf["div"], rf["div"])
            d_fam = (not same_sc_l) or (lf["frame_model"] not in el["models"] and rf["frame_model"] not in el["models"])
            p_guard = (
                same_sc_l and el["struct"] == "solo_LTR"
                and any(ev_lite["ltr_int_compat"].get((hm, lm), 0.0) >= 1.5
                        for hm in (lf["frame_model"], rf["frame_model"]) for lm in el["models"])
                and not (el_sup == "tsd" and el["div"] <= h_mdiv - 4.0)
            )
            s_ok = (not is_st) and (not p_guard) and (
                ((not same_sc_l) and el["div"] <= h_mdiv + 3.0) if el_sup == "weak"
                else ((el["div"] <= h_mdiv + params["div_peel_tol"]) or (el_sup == "tsd") or (el_sup == "complete" and d_fam))
            )
            return cont_i, s_ok

        peel_candidates = []
        for elem, es, ee, elen, sup_lvl, own_tsd in cand_meta:
            is_stolen = elem.get("stolen_ltr", False)

            bracketed = False
            narrow_trigger = None
            for (h_strand, h_cls), hlist in by_sc.items():
                same_sc = (elem["strand"] == h_strand and elem["eff_class"] == h_cls)
                if same_sc and (elem["struct"] in ("int_only", "5LTR-int", "int-3LTR") or sup_lvl == "weak"):
                    continue

                hstarts = by_sc_starts[(h_strand, h_cls)]
                pos = bisect.bisect_left(hstarts, es)
                left_cands = [
                    lf for lf in hlist[max(0, pos - 6):pos]
                    if lf["fkey"] not in elem["fkeys"] and (lf["end"] - lf["start"] + 1) >= min_host_bp
                    and lf["end"] < es and (es - lf["end"]) <= 25000
                ]
                if not left_cands:
                    continue
                pos_r = bisect.bisect_right(hstarts, ee)
                right_cands = [
                    rf for rf in hlist[pos_r:min(len(hlist), pos_r + 6)]
                    if rf["fkey"] not in elem["fkeys"] and (rf["end"] - rf["start"] + 1) >= min_host_bp
                    and rf["start"] > ee and (rf["start"] - ee) <= 25000
                ]
                if not right_cands:
                    continue

                for lf in left_cands:
                    for rf in right_cands:
                        raw_g = rf["start"] - lf["end"] - 1
                        if raw_g > params["max_raw_span_cluster"]:
                            continue
                        cont_int, std_ok = _host_compat(elem, sup_lvl, is_stolen, lf, rf, h_strand, h_cls)
                        if (is_stolen and not cont_int) or not (cont_int or std_ok):
                            continue

                        fa_h, fb_h = (lf, rf) if h_strand == "+" else (rf, lf)
                        temp_spans = sorted(peeled_erv_spans + [(es, ee, elem["div"], sup_lvl, "TEST")])
                        temp_starts = [x[0] for x in temp_spans]
                        test_seam = evaluate_seam(
                            fa_h, fb_h, ev_lite, params, ne_starts, ne_list,
                            temp_starts, temp_spans,
                            pos_by_model_strand, fam_counts, chrom_len, genome_len,
                            fasta=fasta, chrom=chrom
                        )
                        min_sc = 0.0 if is_stolen else -0.5
                        if test_seam is not None and test_seam["g_coll"] < raw_g and ((cont_int and abs(test_seam["m"]) <= 100 and test_seam["score"] > min_sc) or (std_ok and test_seam["score"] > min_sc)):
                            bracketed = True
                            break
                        if p2_on and not is_stolen and sup_lvl in ("tsd", "complete"):
                            joint = [(es, ee, elem["div"], sup_lvl, "TEST")]
                            j_idx = bisect.bisect_left(strong_starts, lf["end"] - 1)
                            while j_idx < len(strong_cands) and len(joint) < 6:
                                cs_, ce_, cel, csup = strong_cands[j_idx]
                                j_idx += 1
                                if cs_ > rf["start"] + 1:
                                    break
                                if ce_ <= rf["start"] + 1 and lf["fkey"] not in cel["fkeys"] and rf["fkey"] not in cel["fkeys"] and all(ce_ < js or cs_ > je for js, je, *_ in joint) and any(_host_compat(cel, csup, False, lf, rf, h_strand, h_cls)):
                                    joint.append((cs_, ce_, cel["div"], csup, f"TESTJ{len(joint)}"))
                            if len(joint) > 1:
                                j_spans = sorted(peeled_erv_spans + joint)
                                j_seam = evaluate_seam(
                                    fa_h, fb_h, ev_lite, params, ne_starts, ne_list,
                                    [x[0] for x in j_spans], j_spans,
                                    pos_by_model_strand, fam_counts, chrom_len, genome_len,
                                    fasta=fasta, chrom=chrom
                                )
                                if j_seam is not None and j_seam["g_coll"] < raw_g and ((cont_int and abs(j_seam["m"]) <= 100 and j_seam["score"] > min_sc) or (std_ok and j_seam["score"] > min_sc)):
                                    bracketed = True
                                    break
                    if bracketed:
                        break
                if bracketed:
                    break

            # v0.7 Narrow short-flank peel rule (behind enable_narrow_short_flank_peel, bound from C6 = 15 bp)
            if (not bracketed) and narrow_peel_on and (not is_stolen) and sup_lvl in ("tsd", "complete"):
                for (h_strand, h_cls), hlist in by_sc.items():
                    same_sc = (elem["strand"] == h_strand and elem["eff_class"] == h_cls)
                    if same_sc and elem["struct"] in ("int_only", "5LTR-int", "int-3LTR"):
                        continue
                    hstarts = by_sc_starts[(h_strand, h_cls)]
                    pos = bisect.bisect_left(hstarts, es)
                    left_cands = [
                        lf for lf in hlist[max(0, pos - 6):pos]
                        if lf["fkey"] not in elem["fkeys"] and (lf["end"] - lf["start"] + 1) >= min_narrow_bp
                        and lf["end"] < es and (es - lf["end"]) <= 25000
                    ]
                    if not left_cands:
                        continue
                    pos_r = bisect.bisect_right(hstarts, ee)
                    right_cands = [
                        rf for rf in hlist[pos_r:min(len(hlist), pos_r + 6)]
                        if rf["fkey"] not in elem["fkeys"] and (rf["end"] - rf["start"] + 1) >= min_narrow_bp
                        and rf["start"] > ee and (rf["start"] - ee) <= 25000
                    ]
                    if not right_cands:
                        continue
                    for lf in left_cands:
                        ll = lf["end"] - lf["start"] + 1
                        for rf in right_cands:
                            rl = rf["end"] - rf["start"] + 1
                            if not (min_narrow_bp <= min(ll, rl) < min_host_bp and max(ll, rl) >= min_host_bp):
                                continue
                            if lf["frame_model"] != rf["frame_model"] or lf["part"] != rf["part"]:
                                continue
                            raw_g = rf["start"] - lf["end"] - 1
                            if raw_g > params["max_raw_span_cluster"]:
                                continue
                            cont_int, std_ok = _host_compat(elem, sup_lvl, False, lf, rf, h_strand, h_cls)
                            if not (cont_int or std_ok):
                                continue
                            fa_h, fb_h = (lf, rf) if h_strand == "+" else (rf, lf)
                            temp_spans = sorted(peeled_erv_spans + [(es, ee, elem["div"], sup_lvl, "TEST")])
                            temp_starts = [x[0] for x in temp_spans]
                            test_seam = evaluate_seam(
                                fa_h, fb_h, ev_lite, params, ne_starts, ne_list,
                                temp_starts, temp_spans,
                                pos_by_model_strand, fam_counts, chrom_len, genome_len,
                                fasta=fasta, chrom=chrom,
                            )
                            if (test_seam is not None
                                    and test_seam["g_coll"] < raw_g
                                    and abs(test_seam["m"]) <= narrow_max_m
                                    and test_seam["g_coll"] <= narrow_max_g
                                    and test_seam["score"] > 0.0):
                                bracketed = True
                                narrow_trigger = {
                                    "chrom": chrom, "peel_round": rnd,
                                    "child_start": es, "child_end": ee, "child_strand": elem["strand"],
                                    "child_struct": elem["struct"], "child_sup": sup_lvl,
                                    "child_fkeys": ",".join(sorted(elem["fkeys"])),
                                    "host_fa": fa_h["fkey"], "host_fb": fb_h["fkey"],
                                    "host_model": fa_h["frame_model"], "host_part": fa_h["part"],
                                    "min_flank_bp": min(ll, rl), "max_flank_bp": max(ll, rl),
                                    "m": int(test_seam["m"]), "g_coll": int(test_seam["g_coll"]),
                                    "seam_score": float(test_seam["score"]),
                                }
                                break
                        if bracketed:
                            break
                    if bracketed:
                        break

            if bracketed:
                prio = (0 if sup_lvl == "tsd" else (1 if sup_lvl == "complete" else 2), int(is_stolen), elem["div"], elen)
                peel_candidates.append((prio, sup_lvl, elem, narrow_trigger))

        if not peel_candidates:
            break

        peel_candidates.sort(key=lambda x: x[0])
        newly_peeled = 0
        occupied = []
        for prio, sup_lvl, elem, ntrig in peel_candidates:
            es, ee = elem["start"], elem["end"]
            if any(not (ee < os_ or es > oe_) for os_, oe_ in occupied):
                continue
            occupied.append((es, ee))
            peel_temp_counter += 1
            tid = f"PEEL_{chrom}_{peel_temp_counter}"
            elem["temp_id"] = tid
            elem["peel_round"] = rnd
            elem["peel_support"] = sup_lvl
            if ntrig is not None:
                elem["narrow_peeled"] = True
                ntrig["child_tid"] = tid
                narrow_peel_events.append(ntrig)
            peeled_elements.append(elem)
            peeled_erv_spans.append((es, ee, elem["div"], sup_lvl, tid))
            for fk in elem["fkeys"]:
                active_map.pop(fk, None)
            newly_peeled += 1

        peeled_erv_spans.sort(key=lambda x: (x[0], x[1]))
        peeled_erv_starts = [x[0] for x in peeled_erv_spans]
        if newly_peeled == 0:
            break

    # ==========================================================
    # FINAL EXON-CHAINING PASS on remaining active fragments
    # ==========================================================
    final_elements = []
    evidence_rows = []
    alternatives_rows = []
    alt_covered_fkeys = set()
    relations_raw = []
    shared_tandems = []
    locus_counter = 0
    elem_counter = 0
    elem_by_tid = {}

    for pe in peeled_elements:
        tid = pe["temp_id"]
        pe["margin"] = _compute_element_margin(pe["frags"], pe["roles"], pe["score"], pe["kbest"], pe["cfrags"], pe["all_local_seams"])
        elem_by_tid[tid] = pe
        final_elements.append(pe)
        for s in pe["local_seams"]:
            ev_row = _format_evidence_row(chrom, pe["strand"], s, "joined", pe.get("end_ev"), pe["frags"], fdr_lookup, switch_status_map)
            evidence_rows.append(ev_row)

    for strand in ("+", "-"):
        s_frags = [f for f in active_map.values() if f["strand"] == strand]
        if strand == "+":
            s_frags.sort(key=lambda x: (x["start"], x["end"], x["rm_row"]))
        else:
            s_frags.sort(key=lambda x: (-x["end"], -x["start"], x["rm_row"]))
        if not s_frags:
            continue

        lres = run_strand_dp(
            s_frags, ev_lite, params, ne_starts, ne_list,
            peeled_erv_starts, peeled_erv_spans,
            pos_by_model_strand, fam_counts, chrom, chrom_len, genome_len,
            fasta, ltr_scorer, x2_list, x2_starts, end_cache,
            max_skip_override=params["dp_max_skip"], is_final=True, seam_cache=seam_cache, self_tsd_cache=self_tsd_cache
        )

        for l0, r0, cfrags, local_seams, kbest in lres:
            if not kbest:
                continue
            locus_counter += 1
            locus_id = f"LOC_{chrom}_{'P' if strand == '+' else 'M'}_{locus_counter:06d}"

            best_sc, best_part = kbest[0]

            alt_used_seams = set()
            if len(kbest) > 1:
                for alt_idx, (asc, apart) in enumerate(kbest):
                    part_str = ";".join(
                        "[" + ",".join(f"{cfrags[k]['fkey']}:{r}" for k, r in zip(idxs, roles)) + "]"
                        for idxs, roles, _, _ in apart
                    )
                    alternatives_rows.append({
                        "locus_id": locus_id,
                        "alternative_id": f"{locus_id}_alt{alt_idx}",
                        "partition": part_str,
                        "score": round(asc, 4),
                        "delta_to_best": round(best_sc - asc, 4),
                    })
                    for idxs, _, _, _ in apart:
                        for k in idxs:
                            alt_covered_fkeys.add(cfrags[k]["fkey"])
                    if alt_idx > 0:
                        for idxs, roles, _, _ in apart:
                            for a, b in zip(idxs[:-1], idxs[1:]):
                                alt_used_seams.add((a, b))

            best_used_seams = set()
            locus_elem_objs = []
            for idxs, roles, csc, end_ev in best_part:
                elem_counter += 1
                tid = f"FIN_{chrom}_{elem_counter}"
                efrags = [cfrags[k] for k in idxs]
                s_pos = min(f["start"] for f in efrags)
                e_pos = max(f["end"] for f in efrags)
                wdiv = sum(f["div"] * (f["end"] - f["start"] + 1) for f in efrags) / max(1, sum(f["end"] - f["start"] + 1 for f in efrags))
                ch_seams = []
                for a, b in zip(idxs[:-1], idxs[1:]):
                    best_used_seams.add((a, b))
                    if (a, b) in local_seams:
                        ch_seams.append(local_seams[(a, b)])

                margin_val = _compute_element_margin(efrags, roles, csc, kbest, cfrags, local_seams)
                eobj = {
                    "temp_id": tid,
                    "frags": efrags,
                    "roles": roles,
                    "score": csc,
                    "end_ev": end_ev,
                    "start": s_pos,
                    "end": e_pos,
                    "strand": strand,
                    "div": wdiv,
                    "eff_class": efrags[0]["eff_class"],
                    "local_seams": ch_seams,
                    "margin": margin_val,
                    "locus_id": locus_id,
                    "peel_round": 0,
                    "peel_support": "",
                    "idxs_in_locus": idxs,
                    "all_local_seams": local_seams,
                }
                elem_by_tid[tid] = eobj
                final_elements.append(eobj)
                locus_elem_objs.append(eobj)

                # Strict containment check before recording peeled nested_in!
                for sm in ch_seams:
                    for child_tid in sm["peeled_erv_ids"]:
                        ce = elem_by_tid.get(child_tid)
                        if ce is not None and s_pos <= ce["start"] and ce["end"] <= e_pos:
                            relations_raw.append((child_tid, "nested_in", tid, f"peeled_in_seam:{sm['fa_key']}->{sm['fb_key']};I_erv={sm['I_erv']}"))

            # Laminar nested_in inside locus with strict genomic containment check!
            for e_child in locus_elem_objs:
                c_min, c_max = e_child["idxs_in_locus"][0], e_child["idxs_in_locus"][-1]
                parent = None
                for e_par in locus_elem_objs:
                    if e_par["temp_id"] == e_child["temp_id"]:
                        continue
                    p_min, p_max = e_par["idxs_in_locus"][0], e_par["idxs_in_locus"][-1]
                    if p_min < c_min and c_max < p_max:
                        if e_par["start"] <= e_child["start"] and e_child["end"] <= e_par["end"]:
                            if parent is None or (p_max - p_min) < (parent["idxs_in_locus"][-1] - parent["idxs_in_locus"][0]):
                                parent = e_par
                if parent is not None:
                    relations_raw.append((e_child["temp_id"], "nested_in", parent["temp_id"], f"laminar_dp:{locus_id}"))

            # Log EVERY evaluated seam into evidence_rows
            for (li, lj), sm in sorted(local_seams.items()):
                if (li, lj) in best_used_seams:
                    dec = "joined"
                elif (li, lj) in alt_used_seams:
                    dec = "alternative"
                else:
                    dec = "rejected"
                e_ev = None
                if dec == "joined":
                    for eo in locus_elem_objs:
                        if li in eo["idxs_in_locus"] and lj in eo["idxs_in_locus"]:
                            e_ev = eo.get("end_ev")
                            break
                evidence_rows.append(_format_evidence_row(chrom, strand, sm, dec, e_ev, [cfrags[li], cfrags[lj]], fdr_lookup, switch_status_map))

            # Check shared_ltr and tandem_with
            locus_elem_objs.sort(key=lambda x: x["idxs_in_locus"][0])
            for ea, eb in zip(locus_elem_objs[:-1], locus_elem_objs[1:]):
                sa_struct = get_structure(ea["roles"], ea["frags"])
                sb_struct = get_structure(eb["roles"], eb["frags"])
                if sa_struct in ("5LTR-int-3LTR", "int-3LTR") and sb_struct in ("int_only", "int-3LTR"):
                    ia_last = ea["idxs_in_locus"][-1]
                    ib_first = eb["idxs_in_locus"][0]
                    sm = local_seams.get((ia_last, ib_first))
                    if sm is not None and sm["seam_type"] == "5LTR_int" and sm["score"] > 0.0:
                        relations_raw.append((ea["temp_id"], "shared_ltr", eb["temp_id"],
                                              f"ltr={cfrags[ia_last]['fkey']};owner=a_3LTR;alt_5LTR_score={sm['score']}"))
                        relations_raw.append((ea["temp_id"], "tandem_with", eb["temp_id"],
                                              f"shared_ltr_tandem;gap={sm['g_coll']}"))
                elif sa_struct in ("5LTR-int", "int_only") and sb_struct in ("5LTR-int-3LTR", "5LTR-int"):
                    ia_last = ea["idxs_in_locus"][-1]
                    ib_first = eb["idxs_in_locus"][0]
                    sm = local_seams.get((ia_last, ib_first))
                    if sm is not None and sm["seam_type"] == "int_3LTR" and sm["score"] > 0.0:
                        relations_raw.append((ea["temp_id"], "shared_ltr", eb["temp_id"],
                                              f"ltr={cfrags[ib_first]['fkey']};owner=b_5LTR;alt_3LTR_score={sm['score']}"))
                        relations_raw.append((ea["temp_id"], "tandem_with", eb["temp_id"],
                                              f"shared_ltr_tandem;gap={sm['g_coll']}"))
                elif "int" in ea["roles"] and "int" in eb["roles"]:
                    gap_t = (eb["start"] - ea["end"] - 1) if strand == "+" else (ea["start"] - eb["end"] - 1)
                    if 0 <= gap_t <= 5000 and ea["eff_class"] == eb["eff_class"]:
                        m_a = {f["frame_model"] for f in ea["frags"] if f["part"] == "internal"}
                        m_b = {f["frame_model"] for f in eb["frags"] if f["part"] == "internal"}
                        if m_a & m_b:
                            relations_raw.append((ea["temp_id"], "tandem_with", eb["temp_id"], f"same_family_tandem;gap={gap_t}"))

            # E2 (v0.8 feasibility): allow_shared_ltr tandems (strictly behind flag; 0 changes outside tandems)
            if params.get("allow_shared_ltr", False):
                shared_tandems.extend(
                    apply_shared_ltr_tandems(locus_elem_objs, cfrags, local_seams, ev_lite, chrom, strand)
                )

    # Fallback containment link for peeled elements not yet linked
    recorded_nested = {a for a, rel, _, _ in relations_raw if rel == "nested_in"}
    multi_elems = [e for e in final_elements if len(e["frags"]) >= 2]
    multi_elems.sort(key=lambda x: (x["start"], -x["end"]))
    multi_starts = [e["start"] for e in multi_elems]
    for pe in peeled_elements:
        if pe["temp_id"] in recorded_nested:
            continue
        es, ee = pe["start"], pe["end"]
        pos = bisect.bisect_right(multi_starts, es)
        best_par = None
        for idx in range(max(0, pos - 30), pos):
            cand = multi_elems[idx]
            if cand["temp_id"] == pe["temp_id"]:
                continue
            if cand["start"] <= es and ee <= cand["end"]:
                if best_par is None or (cand["end"] - cand["start"]) < (best_par["end"] - best_par["start"]):
                    best_par = cand
        if best_par is not None:
            relations_raw.append((pe["temp_id"], "nested_in", best_par["temp_id"], f"peel_round={pe['peel_round']};support={pe['peel_support']}"))

    # ==========================================================
    # v0.4 GLOBAL NON-CROSSING LAMINAR FILTER ON nested_in
    # Fixes ALL 76 crossing-nesting & 2 nesting-geometry cases!
    # ==========================================================
    nested_cands = []
    other_rels = []
    for a, rel, b, ev_str in relations_raw:
        if rel != "nested_in":
            other_rels.append((a, rel, b, ev_str))
            continue
        ea, eb = elem_by_tid.get(a), elem_by_tid.get(b)
        if ea is None or eb is None:
            continue
        # Strict containment check
        if not (eb["start"] <= ea["start"] and ea["end"] <= eb["end"]):
            continue
        nested_cands.append((eb["end"] - eb["start"], a, b, ev_str))

    # Deduplicate (a, b) and accept in ascending parent span order, rejecting any crossing interval!
    nested_cands.sort(key=lambda x: (x[0], x[1], x[2]))
    accepted_nest_rels = []
    accepted_spans = {}  # tid -> (start, end)
    seen_nest_pair = set()

    def crosses_any(tid, s, e):
        if tid in accepted_spans:
            return False
        for otid, (os_, oe_) in accepted_spans.items():
            if otid == tid:
                continue
            if (s < os_ <= e < oe_) or (os_ < s <= oe_ < e):
                return True
        return False

    for _, a, b, ev_str in nested_cands:
        if (a, b) in seen_nest_pair:
            continue
        ea, eb = elem_by_tid[a], elem_by_tid[b]
        if crosses_any(a, ea["start"], ea["end"]) or crosses_any(b, eb["start"], eb["end"]):
            continue
        seen_nest_pair.add((a, b))
        accepted_spans[a] = (ea["start"], ea["end"])
        accepted_spans[b] = (eb["start"], eb["end"])
        accepted_nest_rels.append((a, "nested_in", b, ev_str))

    relations_filtered = other_rels + accepted_nest_rels

    # ==========================================================
    # SEPARATE CONFIDENCE GRADING (T1 - T4, FDR-ANCHORED IN v0.4!)
    # ==========================================================
    n_fdr_demoted = 0
    for eobj in final_elements:
        tier, reason = grade_element_tier(eobj, fasta, chrom, params, fdr_lookup, ev=ev_lite)
        eobj["tier"] = tier
        eobj["tier_reason"] = reason
        if reason.startswith("fdr_gt_5pct"):
            n_fdr_demoted += 1

    # Guarantee 100% traceable alternatives for EVERY T4 element (0 untraceable T4s!)
    seam_by_pair = {(r["fragment_a"], r["fragment_b"]): r for r in evidence_rows}
    best_inc_by_fk = {}
    for r in evidence_rows:
        for fk in (r["fragment_a"], r["fragment_b"]):
            prev = best_inc_by_fk.get(fk)
            if prev is None or r["score"] > prev["score"]:
                best_inc_by_fk[fk] = r

    for eobj in final_elements:
        if eobj["tier"] != "T4":
            continue
        efrags = eobj["frags"]
        fks = [f["fkey"] for f in efrags]
        if any(fk in alt_covered_fkeys for fk in fks):
            continue
        roles = eobj["roles"]
        tid = eobj["temp_id"]
        loc_id = f"T4_TRACE_{tid}"
        best_p = "[" + ",".join(f"{fk}:{rl}" for fk, rl in zip(fks, roles)) + "]"
        if len(fks) >= 2:
            # Break at weakest seam (or high-FDR seam) into two blocks / singletons
            weak_idx = None
            weak_sc = None
            for i in range(len(fks) - 1):
                sm = seam_by_pair.get((fks[i], fks[i + 1]))
                if sm is not None and (weak_sc is None or sm["score"] < weak_sc):
                    weak_sc = sm["score"]
                    weak_idx = i
            if weak_idx is not None and len(fks) >= 3:
                lb = "[" + ",".join(f"{fk}:{rl}" for fk, rl in zip(fks[:weak_idx + 1], roles[:weak_idx + 1])) + "]"
                rb = "[" + ",".join(f"{fk}:{rl}" for fk, rl in zip(fks[weak_idx + 1:], roles[weak_idx + 1:])) + "]"
                alt_p = f"{lb};{rb}"
                delta = round(max(0.0, weak_sc), 4) if eobj["tier_reason"].startswith("fdr_gt_5pct") else round(eobj["margin"], 4)
            else:
                alt_p = ";".join(f"[{fk}:{'int' if rl == 'int' else 'LTR_unknown'}]" for fk, rl in zip(fks, roles))
                delta = round(max(0.0, eobj["score"]), 4) if eobj["tier_reason"].startswith("fdr_gt_5pct") else round(eobj["margin"], 4)
            alternatives_rows.append({
                "locus_id": loc_id, "alternative_id": f"{loc_id}_alt0",
                "partition": best_p, "score": round(eobj["score"], 4), "delta_to_best": 0.0,
            })
            alternatives_rows.append({
                "locus_id": loc_id, "alternative_id": f"{loc_id}_alt1_{eobj['tier_reason']}",
                "partition": alt_p, "score": round(eobj["score"] - delta, 4), "delta_to_best": delta,
            })
        else:
            fk0 = fks[0]
            inc = best_inc_by_fk.get(fk0)
            if inc is not None:
                nb = inc["fragment_b"] if inc["fragment_a"] == fk0 else inc["fragment_a"]
                nb_role = "int" if inc["seam_type"] in ("int_int", "5LTR_int") and nb == inc["fragment_b"] else "LTR_unknown"
                alt0 = f"[{fk0}:{roles[0]}];[{nb}:{nb_role}]"
                alt1 = f"[{fk0}:{roles[0]},{nb}:{nb_role}]"
                delta = round(max(0.0, -inc["score"]), 4)
                alternatives_rows.append({
                    "locus_id": loc_id, "alternative_id": f"{loc_id}_alt0",
                    "partition": alt0, "score": 0.0, "delta_to_best": 0.0,
                })
                alternatives_rows.append({
                    "locus_id": loc_id, "alternative_id": f"{loc_id}_alt1_join_rejected_seam",
                    "partition": alt1, "score": round(inc["score"], 4), "delta_to_best": delta,
                })
            else:
                alternatives_rows.append({
                    "locus_id": loc_id, "alternative_id": f"{loc_id}_alt0_T4_rule_{eobj['tier_reason']}",
                    "partition": best_p, "score": round(eobj["score"], 4), "delta_to_best": round(eobj["margin"], 4),
                })
        for fk in fks:
            alt_covered_fkeys.add(fk)

    fasta.close()
    dt = time.time() - t0
    return {
        "chrom": chrom,
        "elements": final_elements,
        "evidence": evidence_rows,
        "alternatives": alternatives_rows,
        "relations": relations_filtered,
        "runtime_s": round(dt, 2),
        "n_peeled": len(peeled_elements),
        "n_fdr_demoted": n_fdr_demoted,
        "narrow_peel_events": narrow_peel_events,
        "shared_tandems": shared_tandems,
    }


def apply_shared_ltr_tandems(locus_elem_objs, cfrags, local_seams, ev, chrom, strand):
    """
    E2 (v0.8 feasibility, strictly behind allow_shared_ltr=True):
    Let adjacent top-level same-strand, same-class, compatible-internal-family proviruses A and B
    share an intervening LTR block L (3LTR of A = 5LTR of B), scoring L once (zero double-counting,
    zero changes outside tandem loci).
    Both int_3LTR (A -> L) and 5LTR_int (L -> B) must have score > 0 and fam_compat != 'nonsib_fallback'.
    """
    if len(locus_elem_objs) < 2:
        return []
    cross_compat = (ev or {}).get("cross_compat", {})
    # Keep top-level (non-contained) elements ordered 5'->3' along strand
    top_elems = []
    for e in locus_elem_objs:
        emin, emax = e["idxs_in_locus"][0], e["idxs_in_locus"][-1]
        contained = False
        for o in locus_elem_objs:
            if o["temp_id"] == e["temp_id"]:
                continue
            if o["idxs_in_locus"][0] < emin and emax < o["idxs_in_locus"][-1]:
                contained = True
                break
        if not contained:
            top_elems.append(e)
    top_elems.sort(key=lambda x: x["idxs_in_locus"][0])

    def _int_models(el):
        return {f["frame_model"] for f, r in zip(el["frags"], el["roles"]) if r == "int"}

    def _compat_ints(ma, mb):
        if ma & mb:
            return True
        return any(((a, b) in cross_compat or (b, a) in cross_compat) for a in ma for b in mb)

    def _append_tag(el, tag):
        prev = el.get("shared_ltr", "")
        el["shared_ltr"] = f"{prev},{tag}" if prev else tag

    tandems = []
    for ea, eb in zip(top_elems[:-1], top_elems[1:]):
        if "int" not in ea["roles"] or "int" not in eb["roles"]:
            continue
        if ea["eff_class"] != eb["eff_class"]:
            continue
        ma, mb = _int_models(ea), _int_models(eb)
        if not _compat_ints(ma, mb):
            continue

        # Case 1: ea owns trailing 3LTR block L; eb starts with int
        if ea["roles"][-1] == "3LTR" and eb["roles"][0] == "int":
            # Collect contiguous trailing 3LTR block of ea
            k = len(ea["roles"]) - 1
            while k > 0 and ea["roles"][k - 1] == "3LTR":
                k -= 1
            if k == 0 or ea["roles"][k - 1] != "int":
                continue
            l_idxs = ea["idxs_in_locus"][k:]
            ia_int_last = ea["idxs_in_locus"][k - 1]
            ib_first = eb["idxs_in_locus"][0]
            sm_own = local_seams.get((ia_int_last, l_idxs[0]))
            sm_alt = local_seams.get((l_idxs[-1], ib_first))
            if (
                sm_own is not None and sm_own["seam_type"] == "int_3LTR" and sm_own["score"] > 0.0
                and sm_own.get("fam_compat") != "nonsib_fallback"
                and sm_alt is not None and sm_alt["seam_type"] == "5LTR_int" and sm_alt["score"] > 0.0
                and sm_alt.get("fam_compat") != "nonsib_fallback"
            ):
                l_frags = [cfrags[i] for i in l_idxs]
                tag = f"{ea['temp_id']}|{eb['temp_id']}"
                _append_tag(ea, tag)
                _append_tag(eb, tag)
                eb["shared_5ltr_frags"] = list(l_frags)
                sa_before = get_structure(ea["roles"], ea["frags"])
                sb_before = get_structure(eb["roles"], eb["frags"])
                eb_roles_sh = ("5LTR",) * len(l_frags) + tuple(eb["roles"])
                eb_frags_sh = list(l_frags) + list(eb["frags"])
                sb_after = get_structure(eb_roles_sh, eb_frags_sh)
                ea.setdefault("struct_with_shared", sa_before)
                eb["struct_with_shared"] = sb_after
                tandems.append({
                    "chrom": chrom, "strand": strand, "eff_class": ea["eff_class"],
                    "owner": "a_3LTR", "partner_a": ea["temp_id"], "partner_b": eb["temp_id"],
                    "struct_a_before": sa_before, "struct_b_before": sb_before,
                    "struct_a_after": ea["struct_with_shared"], "struct_b_after": sb_after,
                    "is_full_tandem": bool(ea["struct_with_shared"] == "5LTR-int-3LTR" and sb_after == "5LTR-int-3LTR"),
                    "tandem_start": min(ea["start"], eb["start"]),
                    "tandem_end": max(ea["end"], eb["end"]),
                    "shared_ltr_fkeys": tuple(f["fkey"] for f in l_frags),
                    "shared_ltr_start": min(f["start"] for f in l_frags),
                    "shared_ltr_end": max(f["end"] for f in l_frags),
                    "a_fkeys": tuple(f["fkey"] for f in ea["frags"]),
                    "a_roles": tuple(ea["roles"]),
                    "b_fkeys": tuple(f["fkey"] for f in eb["frags"]),
                    "b_roles": tuple(eb["roles"]),
                    "int_3ltr_score": round(float(sm_own["score"]), 4),
                    "ltr5_int_score": round(float(sm_alt["score"]), 4),
                    "int_3ltr_compat": sm_own.get("fam_compat", ""),
                    "ltr5_int_compat": sm_alt.get("fam_compat", ""),
                    "families_a": ";".join(dict.fromkeys(f["frame_model"] for f in ea["frags"])),
                    "families_b": ";".join(dict.fromkeys(f["frame_model"] for f in eb["frags"])),
                    "shared_ltr_model": l_frags[0]["frame_model"],
                })
        # Case 2: eb owns leading 5LTR block L; ea ends with int
        elif ea["roles"][-1] == "int" and eb["roles"][0] == "5LTR":
            k = 0
            while k < len(eb["roles"]) - 1 and eb["roles"][k + 1] == "5LTR":
                k += 1
            if k + 1 >= len(eb["roles"]) or eb["roles"][k + 1] != "int":
                continue
            l_idxs = eb["idxs_in_locus"][:k + 1]
            ia_last = ea["idxs_in_locus"][-1]
            ib_int_first = eb["idxs_in_locus"][k + 1]
            sm_alt = local_seams.get((ia_last, l_idxs[0]))
            sm_own = local_seams.get((l_idxs[-1], ib_int_first))
            if (
                sm_own is not None and sm_own["seam_type"] == "5LTR_int" and sm_own["score"] > 0.0
                and sm_own.get("fam_compat") != "nonsib_fallback"
                and sm_alt is not None and sm_alt["seam_type"] == "int_3LTR" and sm_alt["score"] > 0.0
                and sm_alt.get("fam_compat") != "nonsib_fallback"
            ):
                l_frags = [cfrags[i] for i in l_idxs]
                tag = f"{ea['temp_id']}|{eb['temp_id']}"
                _append_tag(ea, tag)
                _append_tag(eb, tag)
                ea["shared_3ltr_frags"] = list(l_frags)
                sa_before = get_structure(ea["roles"], ea["frags"])
                sb_before = get_structure(eb["roles"], eb["frags"])
                ea_roles_sh = tuple(ea["roles"]) + ("3LTR",) * len(l_frags)
                ea_frags_sh = list(ea["frags"]) + list(l_frags)
                sa_after = get_structure(ea_roles_sh, ea_frags_sh)
                ea["struct_with_shared"] = sa_after
                eb.setdefault("struct_with_shared", sb_before)
                tandems.append({
                    "chrom": chrom, "strand": strand, "eff_class": ea["eff_class"],
                    "owner": "b_5LTR", "partner_a": ea["temp_id"], "partner_b": eb["temp_id"],
                    "struct_a_before": sa_before, "struct_b_before": sb_before,
                    "struct_a_after": sa_after, "struct_b_after": eb["struct_with_shared"],
                    "is_full_tandem": bool(sa_after == "5LTR-int-3LTR" and eb["struct_with_shared"] == "5LTR-int-3LTR"),
                    "tandem_start": min(ea["start"], eb["start"]),
                    "tandem_end": max(ea["end"], eb["end"]),
                    "shared_ltr_fkeys": tuple(f["fkey"] for f in l_frags),
                    "shared_ltr_start": min(f["start"] for f in l_frags),
                    "shared_ltr_end": max(f["end"] for f in l_frags),
                    "a_fkeys": tuple(f["fkey"] for f in ea["frags"]),
                    "a_roles": tuple(ea["roles"]),
                    "b_fkeys": tuple(f["fkey"] for f in eb["frags"]),
                    "b_roles": tuple(eb["roles"]),
                    "int_3ltr_score": round(float(sm_alt["score"]), 4),
                    "ltr5_int_score": round(float(sm_own["score"]), 4),
                    "int_3ltr_compat": sm_alt.get("fam_compat", ""),
                    "ltr5_int_compat": sm_own.get("fam_compat", ""),
                    "families_a": ";".join(dict.fromkeys(f["frame_model"] for f in ea["frags"])),
                    "families_b": ";".join(dict.fromkeys(f["frame_model"] for f in eb["frags"])),
                    "shared_ltr_model": l_frags[0]["frame_model"],
                })
    return tandems


def _compute_element_margin(efrags, roles, csc, kbest, cfrags, local_seams):
    my_sig = (tuple(f["fkey"] for f in efrags), roles)
    if kbest and len(kbest) > 1:
        best_sc = kbest[0][0]
        for asc, apart in kbest[1:]:
            alt_sigs = {(tuple(cfrags[k]["fkey"] for k in idxs), rls) for idxs, rls, _, _ in apart}
            if my_sig not in alt_sigs:
                return round(max(0.0, best_sc - asc), 4)
    if len(efrags) > 1:
        return round(max(0.0, csc), 4)
    my_key = efrags[0]["fkey"]
    best_rej = None
    for sm in local_seams.values():
        if sm["fa_key"] == my_key or sm["fb_key"] == my_key:
            if best_rej is None or sm["score"] > best_rej:
                best_rej = sm["score"]
    if best_rej is not None:
        return round(max(0.0, -best_rej), 4)
    return 99.0


def grade_element_tier(eobj, fasta, chrom, params, fdr_lookup=None, ev=None):
    """
    Separate confidence grading (T1-T4) decoupled from reconstruction,
    with Task-4 FDR-anchored demotion of >5% empirical FDR seams lacking independent support.
    """
    frags = eobj["frags"]
    roles = eobj["roles"]
    struct = get_structure(roles, frags)
    margin = eobj["margin"]
    seams = eobj["local_seams"]
    end_ev = eobj.get("end_ev")

    has_x2 = bool(end_ev and end_ev.get("x2_id"))
    has_ltr_conc = bool(end_ev and end_ev.get("ltr_call") == "concordant")
    has_ltr_disc = bool(end_ev and end_ev.get("ltr_call") == "discordant")
    min_seam = min((s["score"] for s in seams), default=99.0)
    any_frame_disagree = any(s["frame_disagree"] for s in seams)

    solo_tsd = None
    solo_fam_tight = False
    solo_fam_exact = False
    fix_k4 = bool(params.get("enable_v07_fix_k4_tsd", False))
    solo_k_fam = 5
    w5 = w3 = 9999
    if struct == "solo_LTR":
        w5, w3 = outer_wear(frags, roles, eobj["strand"])
        wmax = max(w5, w3)
        if wmax <= params["T1_solo_max_wear"]:
            solo_tsd = check_erv_tsd(fasta, chrom, eobj["start"], eobj["end"], compute_null=False)
            solo_k_fam = _get_fam_tsd_k(ev, frags[0])
            solo_fam_tight, solo_fam_exact = _eval_fam_tsd(fasta, chrom, eobj["start"], eobj["end"], w5, w3, solo_tsd, solo_k_fam, max_wear_4=10, fix_k4=fix_k4)
    else:
        wmax = end_ev["wear_max"] if end_ev else 9999

    # T4: Ambiguous (margin or weak seam or discordant LTR)
    if margin < params["T4_margin"]:
        return "T4", f"margin={margin:.2f}"
    if len(frags) > 1 and min_seam < params["T4_min_seam"] and not (has_x2 or has_ltr_conc or (end_ev and end_ev.get("tsd_fam_tight"))):
        return "T4", f"weak_seam={min_seam:.2f}"
    if has_ltr_disc and not has_x2:
        return "T4", "discordant_ltr_pair"

    # T1: Proven outer ends (using genome-learned per-family TSD length)
    if struct == "5LTR-int-3LTR" and end_ev is not None:
        k_end = end_ev.get("tsd_k", 5)
        tsd_proven = (
            (end_ev.get("tsd_fam_tight") and wmax <= params["T1_max_wear"] and (k_end != 5 or end_ev.get("tsd5_null", 1.0) <= 0.40))
            or (end_ev.get("tsd_fam_exact") and k_end >= 5 and has_x2 and wmax <= 35)
        )
        if tsd_proven and not has_ltr_disc:
            return "T1", f"complete_tsd={end_ev['tsd_best']};wear={wmax}"
    elif struct == "solo_LTR" and solo_tsd is not None:
        if params.get("enable_v07_solo_t1_r7", False):
            w4_cap = int(params.get("v07_solo_r7_k4_max_wear", 10))
            d4 = int(params.get("v07_solo_r7_k4_delta_out", 1))
            w5_cap = int(params.get("v07_solo_r7_k5_max_wear", 10))
            d5 = int(params.get("v07_solo_r7_k5_delta_out", 2))
            w6_cap = int(params.get("v07_solo_r7_k6_max_wear", 15))
            r7_ok = False
            r7_tag = solo_tsd["tsd_best"]
            if solo_k_fam == 4:
                ok4_r7, t4 = check_ltr_self_tsd(fasta, chrom, eobj["start"], eobj["end"], w5, w3, k=4, delta_out=d4, delta_in=0, max_wear=w4_cap)
                if wmax <= w4_cap and (solo_tsd["tsd6_tight"] or ok4_r7):
                    r7_ok = True
                    r7_tag = t4 if ok4_r7 else solo_tsd["tsd_best"]
            elif solo_k_fam == 5:
                ok5_r7, t5 = check_ltr_self_tsd(fasta, chrom, eobj["start"], eobj["end"], w5, w3, k=5, delta_out=d5, delta_in=0, max_wear=w5_cap)
                if wmax <= w5_cap and ok5_r7:
                    r7_ok = True
                    r7_tag = t5
            else:
                if wmax <= w6_cap and solo_tsd["tsd6_tight"]:
                    r7_ok = True
            if r7_ok:
                return "T1", f"solo_tsd_r7={r7_tag};wear={wmax}"
        else:
            if solo_fam_tight and (wmax <= 10 or solo_tsd["tsd6_tight"]):
                return "T1", f"solo_tsd={solo_tsd['tsd_best']};wear={wmax}"

    # T2: Coherent with independent support
    indep = []
    if end_ev is not None and end_ev.get("tsd_fam_exact"):
        indep.append(f"tsd:{end_ev['tsd_best']}")
    if solo_tsd is not None and solo_fam_exact:
        indep.append(f"solo_tsd:{solo_tsd['tsd_best']}")
    if has_x2:
        indep.append(f"X2:{end_ev['x2_id']}")
    if has_ltr_conc:
        indep.append(f"ltr_id:{end_ev['ltr_ident']}")
    if indep:
        return "T2", ";".join(indep)

    # Task 4 FDR-anchored tier rule: move unsupported >5% empirical FDR seams to T4 (keep join & alternative)
    fdr_thresh = float(params.get("fdr_t4_threshold", 0.05))
    if fdr_lookup and seams:
        for s in seams:
            fdr_est = lookup_seam_fdr(s["seam_type"], s["score"], fdr_lookup, s.get("fam_compat", ""))
            if fdr_est is not None and fdr_est > fdr_thresh:
                tag = "cross_compat" if s.get("fam_compat", "").startswith("cross_compat(") else s["seam_type"]
                return "T4", f"fdr_gt_5pct({tag}:{fdr_est:.3f})"

    return "T3", "reconstruction_only" + (";frame_disagree" if any_frame_disagree else "")


def _build_evidence_source(sm, end_ev, fdr_est, sw_status):
    parts = ["RM_frag", "Dfam_len", "local_density(2Mb)", "div_zscore"]
    fc = sm["fam_compat"]
    if fc:
        parts.append(f"compat:{fc}")
    if sm["peel_sources"]:
        parts.append(f"peel:{sm['peel_sources']}")
    if sm.get("self_tsd_veto"):
        parts.append(f"self_tsd_veto:{sm.get('self_tsd_tag', '')}")
    if end_ev:
        if end_ev.get("tsd_best"):
            parts.append(f"TSD_scan:{end_ev['tsd_best']}")
        if end_ev.get("ltr_ident") is not None:
            parts.append(f"LTR_global_id:{end_ev['ltr_ident']}")
        if end_ev.get("x2_id"):
            parts.append(f"X2_call:{end_ev['x2_id']}")
    if fdr_est is not None:
        parts.append(f"Task1_opp_FDR:{fdr_est:.4f}")
    if sw_status:
        parts.append(f"Task3_nhmmer:{sw_status}")
    return ";".join(parts)


def _format_evidence_row(chrom, strand, sm, decision, end_ev, frags_pair, fdr_lookup, switch_status_map):
    fa_v11 = frags_pair[0]["v11_element_id"] if len(frags_pair) >= 2 else ""
    fb_v11 = frags_pair[1]["v11_element_id"] if len(frags_pair) >= 2 else ""
    v11_same = bool(fa_v11 and fb_v11 and fa_v11 == fb_v11)
    fdr_est = lookup_seam_fdr(sm["seam_type"], sm["score"], fdr_lookup, sm.get("fam_compat", ""))
    sw_status = switch_status_map.get((sm["fa_key"], sm["fb_key"]), "") if switch_status_map else ""
    ev_source = _build_evidence_source(sm, end_ev, fdr_est, sw_status)
    return {
        "chrom": chrom,
        "strand": strand,
        "seam_type": sm["seam_type"],
        "fragment_a": sm["fa_key"],
        "fragment_b": sm["fb_key"],
        "decision": decision,
        "score": sm["score"],
        "S_base": sm["S_base"],
        "S_chance": sm["S_chance"],
        "S_age": sm["S_age"],
        "S_family": sm["S_family"],
        "S_peel": sm["S_peel"],
        "S_del": sm["S_del"],
        "S_extra": sm["S_extra"],
        "S_restart": sm["S_restart"],
        "S_support": sm["S_support"],
        "S_self_tsd": sm.get("S_self_tsd", 0.0),
        "g_raw": sm["g_raw"],
        "I_nonerv": sm["I_nonerv"],
        "I_erv": sm["I_erv"],
        "I_defect": sm["I_defect"],
        "g_coll": sm["g_coll"],
        "m": sm["m"],
        "D_total": sm["D_total"],
        "D_defect": sm["D_defect"],
        "r_extra": sm["r_extra"],
        "residual": sm["residual"],
        "z_div": sm["z_div"],
        "p_chance": sm["p_chance"],
        "same_rm_id": sm["same_rm_id"],
        "fam_compat": sm["fam_compat"],
        "defect_id": sm["defect_id"],
        "defect_source": sm["defect_source"],
        "x1_own_bp": sm["x1_own_bp"],
        "peel_sources": sm["peel_sources"],
        "support_sources": sm["support_sources"] if sm["support_sources"] else "RM_geometry(v1.6)",
        "self_tsd_veto": sm.get("self_tsd_veto", False),
        "outer_tsd": end_ev["tsd_best"] if end_ev else "",
        "outer_ltr_id": end_ev["ltr_ident"] if (end_ev and end_ev.get("ltr_ident") is not None) else "",
        "outer_x2_id": end_ev["x2_id"] if end_ev else "",
        "fdr_bin_est": round(fdr_est, 4) if fdr_est is not None else "",
        "task3_switch_status": sw_status,
        "frame_disagree": sm["frame_disagree"],
        "v11_same_element": v11_same,
        "evidence_source": ev_source,
    }


def _parse_t4_reason_fields(eobj):
    """Map an element's tier_reason / demotion_reason to structured (reason_code, flagged_term, flagged_term_value, demotion_reason_col)."""
    tr = str(eobj.get("tier_reason", "") or "")
    if eobj.get("demotion_reason"):
        return (
            tr,
            str(eobj.get("demotion_term", "")),
            str(eobj.get("demotion_term_value", "")),
            str(eobj["demotion_reason"]),
        )
    if tr.startswith("fdr_gt_5pct(") and tr.endswith(")"):
        inner = tr[len("fdr_gt_5pct("):-1]
        parts = inner.split(":", 1)
        tag = parts[0]
        val = parts[1] if len(parts) > 1 else ""
        return (f"fdr_bin:{tag}", "fdr_bin_est", val, f"fdr_bin:{tag}")
    if tr.startswith("margin="):
        return ("margin", "margin", tr.split("=", 1)[1], "")
    if tr.startswith("weak_seam="):
        return ("weak_seam", "min_seam_score", tr.split("=", 1)[1], "")
    if tr == "discordant_ltr_pair":
        ev_d = eobj.get("end_ev") or {}
        lid = ev_d.get("ltr_ident")
        return ("discordant_ltr", "ltr_ident", "" if lid is None else str(lid), "")
    return (tr or "t4_other", "", "", "")


def _build_t4_alternative_partition(eobj, seam_by_pair, best_inc_by_fk):
    """Build deterministic alternative partition & delta_to_best for any T4 element."""
    efrags = eobj["frags"]
    fks = [f["fkey"] for f in efrags]
    roles = eobj["roles"]
    if len(fks) >= 2:
        break_idx = eobj.get("demotion_seam_idx")
        break_sc = eobj.get("demotion_seam_score")
        if break_idx is None:
            weak_idx = None
            weak_sc = None
            for i in range(len(fks) - 1):
                sm = seam_by_pair.get((fks[i], fks[i + 1]))
                if sm is not None and (weak_sc is None or sm["score"] < weak_sc):
                    weak_sc = float(sm["score"])
                    weak_idx = i
            break_idx = weak_idx
            break_sc = weak_sc
        if break_idx is not None and len(fks) >= 3:
            lb = "[" + ",".join(f"{fk}:{rl}" for fk, rl in zip(fks[:break_idx + 1], roles[:break_idx + 1])) + "]"
            rb = "[" + ",".join(f"{fk}:{rl}" for fk, rl in zip(fks[break_idx + 1:], roles[break_idx + 1:])) + "]"
            alt_p = f"{lb};{rb}"
            delta = round(max(0.0, float(break_sc)), 4) if break_sc is not None else round(float(eobj["margin"]), 4)
        else:
            alt_p = ";".join(f"[{fk}:{'int' if rl == 'int' else 'LTR_unknown'}]" for fk, rl in zip(fks, roles))
            if break_sc is not None and (eobj.get("demotion_reason") or str(eobj.get("tier_reason", "")).startswith("fdr_gt_5pct")):
                delta = round(max(0.0, float(break_sc)), 4)
            else:
                delta = round(max(0.0, float(eobj["score"])), 4) if str(eobj.get("tier_reason", "")).startswith("fdr_gt_5pct") else round(float(eobj["margin"]), 4)
        return alt_p, delta
    fk0 = fks[0]
    inc = best_inc_by_fk.get(fk0)
    if inc is not None:
        nb = inc["fragment_b"] if inc["fragment_a"] == fk0 else inc["fragment_a"]
        nb_role = "int" if inc["seam_type"] in ("int_int", "5LTR_int") and nb == inc["fragment_b"] else "LTR_unknown"
        return f"[{fk0}:{roles[0]},{nb}:{nb_role}]", round(max(0.0, -float(inc["score"])), 4)
    return "[" + f"{fk0}:{roles[0]}" + "]", round(float(eobj["margin"]), 4)


def _write_sha256_manifest(out_dir, filenames):
    lines = []
    for fn in filenames:
        p = os.path.join(out_dir, fn)
        if not os.path.exists(p):
            continue
        h = hashlib.sha256()
        with open(p, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        lines.append(f"{h.hexdigest()}  {fn}\n")
    tmp = os.path.join(out_dir, "outputs.sha256.tmp")
    with open(tmp, "w") as fh:
        fh.writelines(lines)
    os.replace(tmp, os.path.join(out_dir, "outputs.sha256"))


def main():
    set_single_thread_blas()
    parser = argparse.ArgumentParser(description="HERVarium (Agent Neon) v0.7: Genome-wide ERV reconstruction")
    parser.add_argument("--chroms", default="ALL")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--out-dir", default=OUT_DIR)
    parser.add_argument("--erv-pkl", default=os.path.join(WORK_DIR, "erv_fragments.pkl"))
    parser.add_argument("--ev-idx", default=os.path.join(WORK_DIR, "evidence_index.pkl"))
    parser.add_argument("--ne-pkl", default=os.path.join(WORK_DIR, "non_erv_insertions.pkl"))
    parser.add_argument("--params-json", default=os.path.join(WORK_DIR, "params.json"))
    parser.add_argument("--relabel-map", default="")
    parser.add_argument("--switch-table", default="")
    parser.add_argument("--fdr-lookup", default="")
    parser.add_argument("--summary-json", default=os.path.join(WORK_DIR, "run_summary.json"))
    parser.add_argument("--id-prefix", default="NEON_E")
    parser.add_argument("--fasta", default=FA_PATH)
    parser.add_argument("--no-align-evidence", action="store_true", help="Empty optional .align fields identically to mouse adapter")
    parser.add_argument("--k4-split-alts-tsv", default="", help="Optional v0.6->v0.7 k4_fix_split transition alternatives TSV")
    parser.add_argument("--checkpoint-dir", default="", help="Optional resumable per-chrom checkpoint directory")
    parser.add_argument("--watchdog", action="store_true", help="Enable workstation RAM/load/thermal/disk watchdog")
    parser.add_argument("--skip-self-audit", action="store_true", help="Skip automated end-of-run self_audit/ even if enabled in params")
    parser.add_argument("--write-sha256", action="store_true", help="Write outputs.sha256 inside out-dir")
    args = parser.parse_args()
    if args.workers > 6:
        raise ValueError("Workstation rule: workers must be <= 6")

    t0 = time.time()
    wd = ResourceWatchdog(os.path.join(NEON_DIR, "logs")) if args.watchdog else None
    print(f"[Stage 2 v0.7] Loading indices & parameters (workers={args.workers}, out={args.out_dir}, no_align={args.no_align_evidence})...", flush=True)
    with open(args.params_json, "r") as fh:
        params = json.load(fh)
    with open(args.ev_idx, "rb") as fh:
        ev = pickle.load(fh)
    with open(args.erv_pkl, "rb") as fh:
        erv_by_chrom_raw = pickle.load(fh)
    with open(args.ne_pkl, "rb") as fh:
        non_erv_by_chrom = pickle.load(fh)

    if args.chroms == "ALL":
        target_chroms = [c for c in ev["chrom_order"] if c in erv_by_chrom_raw]
    else:
        req = set(args.chroms.split(","))
        target_chroms = [c for c in ev["chrom_order"] if c in req and c in erv_by_chrom_raw]

    # Startup input contract validation & optional .align layer stripping
    erv_by_chrom, input_contract = validate_and_prepare_inputs(
        erv_by_chrom_raw, ev, target_chroms, no_align_evidence=args.no_align_evidence
    )
    print(f"  Input contract: {input_contract['contract_status']} | align_layer={input_contract['align_layer_present']} | layers={input_contract['present_layers_csv']}", flush=True)

    n_relabelled, switch_status_map = 0, {}

    fdr_lookup = {}
    if args.fdr_lookup and os.path.exists(args.fdr_lookup):
        with open(args.fdr_lookup, "r") as fh:
            fdr_lookup = json.load(fh).get("lookup", {})
        print(f"  Loaded Task-1 FDR lookup ({len(fdr_lookup)} seam-group x score bins).", flush=True)

    genome_len = sum(ev["chrom_len"].values())
    fam_counts = collections.Counter()
    for frags in erv_by_chrom.values():
        for f in frags:
            if not f["is_non_erv"]:
                fam_counts[(f["frame_model"], f["strand"])] += 1

    ev_lite = {
        "model_meta": ev["model_meta"],
        "family_tsd_len": ev.get("family_tsd_len", {}),
        "ltr_int_compat": ev.get("ltr_int_compat", {}),
        "ltr_top_ints": ev.get("ltr_top_ints", {}),
        "cross_compat": ev.get("cross_compat", {}),
        "cons_seqs": ev.get("cons_seqs", {}),
        "frag_domains": ev.get("frag_domains", {}),
        "recurrent_junctions": ev.get("recurrent_junctions", {}),
        "ins_key_cons": ev.get("ins_key_cons", {}),
        "promiscuous_models": ev.get("promiscuous_models", set()),
    }

    chrom_rank = {c: idx for idx, c in enumerate(ev["chrom_order"])}
    ckpt_dir = args.checkpoint_dir
    if ckpt_dir:
        os.makedirs(ckpt_dir, exist_ok=True)

    results_by_chrom = {}
    pending_chroms = []
    for c in target_chroms:
        if ckpt_dir:
            done_m = os.path.join(ckpt_dir, f"{c}.done")
            pkl_p = os.path.join(ckpt_dir, f"{c}.pkl")
            if os.path.exists(done_m) and os.path.exists(pkl_p):
                with open(pkl_p, "rb") as fh:
                    results_by_chrom[c] = pickle.load(fh)
                continue
        pending_chroms.append(c)

    if ckpt_dir and results_by_chrom:
        print(f"  Resumed {len(results_by_chrom)}/{len(target_chroms)} completed chroms from {ckpt_dir}", flush=True)

    # Sort pending largest-first for load balance across workers
    pending_sorted = sorted(pending_chroms, key=lambda c: -len(erv_by_chrom.get(c, ())))
    tasks = [
        (
            c,
            erv_by_chrom[c],
            non_erv_by_chrom.get(c, []),
            ev["x2_by_chrom"].get(c, []),
            ev_lite,
            params,
            fam_counts,
            ev["chrom_len"].get(c, 100_000_000),
            genome_len,
            fdr_lookup,
            switch_status_map,
            args.fasta,
        )
        for c in pending_sorted
    ]

    if tasks:
        print(f"[Stage 2 v0.7] Reconstructing {len(tasks)} chromosomes (requested_workers={args.workers})...", flush=True)

        def _save_ckpt(res):
            results_by_chrom[res["chrom"]] = res
            if ckpt_dir:
                c = res["chrom"]
                tmp_p = os.path.join(ckpt_dir, f"{c}.pkl.tmp")
                fin_p = os.path.join(ckpt_dir, f"{c}.pkl")
                with open(tmp_p, "wb") as fh:
                    pickle.dump(res, fh, protocol=pickle.HIGHEST_PROTOCOL)
                os.replace(tmp_p, fin_p)
                with open(os.path.join(ckpt_dir, f"{c}.done"), "w") as fh:
                    fh.write("ok\n")
            if res["chrom"] in ("chr1", "chr2", "chr3", "chr6", "chr19", "chr22", "chrX", "chrY"):
                print(f"  {res['chrom']:6s}: {len(res['elements']):6d} elems, {res['n_peeled']:4d} peeled, {res['n_fdr_demoted']:4d} FDR->T4 ({res['runtime_s']}s)", flush=True)

        # Sized from v0.7 peak (~1.9 GiB/worker + 25% margin = 2.4 GiB/worker) to keep MemAvailable >= 8 GiB at all times
        run_bounded_pool(
            process_chromosome, tasks, "reconstruct_dp",
            requested_workers=args.workers, est_mem_per_worker_gib=2.4,
            on_result=_save_ckpt, watchdog=wd,
        )

    print("[Stage 2 v0.7] Assigning deterministic IDs and assembling tables...", flush=True)
    all_elems_raw = []
    narrow_peel_events_all = []
    n_fdr_demoted_total = 0
    n_peeled_total = 0
    for c in target_chroms:
        res = results_by_chrom[c]
        narrow_peel_events_all.extend(res.get("narrow_peel_events", []))
        n_fdr_demoted_total += int(res["n_fdr_demoted"])
        n_peeled_total += int(res["n_peeled"])
        for eobj in res["elements"]:
            eobj["chrom"] = c
            eobj["min_rm_row"] = min(f["rm_row"] for f in eobj["frags"])
            all_elems_raw.append(eobj)

    all_elems_raw.sort(key=lambda x: (chrom_rank[x["chrom"]], x["start"], x["end"], 0 if x["strand"] == "+" else 1, x["min_rm_row"]))

    c3_drop_non_erv = bool(params.get("enable_v06_drop_non_erv_singletons", False))
    v07_contract = bool(params.get("enable_v07_output_contract", False))
    v071_contract = bool(params.get("enable_v071_output_contract", False))
    v071_k4_alts = bool(params.get("enable_v071_k4_split_alts", False))
    v07_qa = bool(params.get("enable_v07_qa_columns", False))
    v07_demote = bool(params.get("enable_v07_per_term_demotion", False))
    v07_b2 = bool(params.get("enable_v07_b2_alternatives", False))
    v07_self_audit = bool(params.get("enable_v07_self_audit", False)) and (not args.skip_self_audit)

    tid_to_eid = {}
    published_elems = []
    non_erv_joined = 0
    non_erv_singleton = 0
    frame_disagree_elems = 0
    pub_idx = 0
    for eobj in all_elems_raw:
        frags = eobj["frags"]
        roles = eobj["roles"]
        struct = get_structure(roles, frags)
        if struct == "non_ERV" and c3_drop_non_erv:
            non_erv_singleton += 1
            continue
        pub_idx += 1
        eid = f"{args.id_prefix}{pub_idx:07d}"
        tid_to_eid[eobj["temp_id"]] = eid
        eobj["element_id"] = eid
        eobj["structure"] = struct
        non_erv_singleton += int(struct == "non_ERV")
        non_erv_joined += sum(1 for f in frags if f["is_non_erv"]) * int(struct != "non_ERV")
        if any(s["frame_disagree"] for s in eobj["local_seams"]):
            frame_disagree_elems += 1
        published_elems.append(eobj)

    rel_rows = []
    seen_rel = set()
    for c in target_chroms:
        for tid_a, rel, tid_b, ev_str in results_by_chrom[c]["relations"]:
            ea = tid_to_eid.get(tid_a)
            eb = tid_to_eid.get(tid_b)
            if ea and eb and ea != eb:
                rk = (ea, rel, eb)
                if rk not in seen_rel:
                    seen_rel.add(rk)
                    rel_rows.append({
                        "element_id_a": ea,
                        "relation": rel,
                        "element_id_b": eb,
                        "evidence": ev_str,
                    })

    ev_rows = []
    raw_alt_rows = []
    for c in target_chroms:
        ev_rows.extend(results_by_chrom[c]["evidence"])
        raw_alt_rows.extend(results_by_chrom[c]["alternatives"])

    # Free per-chrom containers before forking self-audit workers (reclaims ~2-3 GiB parent RAM)
    del results_by_chrom, all_elems_raw
    gc.collect()

    # ==========================================================
    # v0.7 SECOND PASS: PER-TERM T3 -> T4 DEMOTION (TIERS ONLY)
    # ==========================================================
    a2_precomputed = None
    demotion_summary = None
    if v07_demote:
        print("[Stage 2 v0.7] Running per-run A2 audit & per-term T3->T4 demotion (tiers only, partitions frozen)...", flush=True)
        a2_precomputed = compute_a2_per_run(
            target_chroms, published_elems, ev_rows, rel_rows,
            erv_by_chrom, non_erv_by_chrom, ev, ev_lite, params,
            fam_counts, genome_len, args.fasta, workers=args.workers, watchdog=wd,
        )
        demotion_summary, _ = apply_per_term_demotion(published_elems, a2_precomputed, params)
        print(
            f"  Per-term demotion: {demotion_summary['n_flagged_cells']} flagged cells -> "
            f"{demotion_summary['n_t3_demoted_to_t4']:,} T3->T4 ({demotion_summary['n_t3_complete_demoted_to_t4']:,} complete) | "
            f"fixed-v0.6 human list would demote {demotion_summary['fixed_v06_human_list_would_demote']['all']:,} "
            f"({demotion_summary['fixed_v06_human_list_would_demote']['complete']:,} complete)",
            flush=True,
        )

    # ==========================================================
    # v0.7 QA-ONLY COLUMNS (member_div_range & cons_region_effect_flag)
    # ==========================================================
    flagged_windows = set()
    flagged_models = {}
    qa_win_bp = int(params.get("v07_cons_reg_win_bp", 100))
    if v07_qa:
        flagged_windows, flagged_models = build_cons_region_effect_windows(erv_by_chrom, target_chroms, params)

    elem_rows = []
    mem_rows = []
    n_cons_reg_flagged_elems = 0
    for eobj in published_elems:
        eid = eobj["element_id"]
        frags = eobj["frags"]
        roles = eobj["roles"]
        struct = eobj["structure"]
        fams = []
        seen_f = set()
        for f in frags:
            fm = f["frame_model"] if not (struct == "non_ERV") else f["rm_name"]
            if fm not in seen_f:
                seen_f.add(fm)
                fams.append(fm)

        row_el = {
            "element_id": eid,
            "chrom": eobj["chrom"],
            "start": eobj["start"],
            "end": eobj["end"],
            "strand": eobj["strand"],
            "structure": struct,
            "families": ";".join(fams),
            "n_fragments": len(frags),
            "tier": eobj["tier"],
            "score": round(eobj["score"], 4),
            "margin_to_best_alternative": round(eobj["margin"], 4),
        }
        if v07_contract:
            _, _, _, dem_col = _parse_t4_reason_fields(eobj)
            row_el["demotion_reason"] = dem_col
        if v07_qa or v07_contract:
            div_rng, reg_flg = compute_element_qa_flags(frags, flagged_windows, win_bp=qa_win_bp)
            row_el["member_div_range"] = div_rng
            row_el["cons_region_effect_flag"] = bool(reg_flg)
            if reg_flg:
                n_cons_reg_flagged_elems += 1
        elem_rows.append(row_el)

        for order_i, (f, r) in enumerate(zip(frags, roles), start=1):
            mem_rows.append({
                "element_id": eid,
                "fragment_key": f["fkey"],
                "role": r,
                "order_in_element": order_i,
            })

    # ==========================================================
    # ALTERNATIVES TABLE (exact v0.6 when v07_contract=False;
    # enriched with primary_element_id/reason_code/flagged_term + B2 when v07_contract=True;
    # plus alt_source + v06_to_v07_transition k4_fix_split rows when v071_contract=True)
    # ==========================================================
    alt_rows = []
    eobj_by_eid = {e["element_id"]: e for e in published_elems}
    covered_t4_primary_eids = set()

    for ar_in in raw_alt_rows:
        ar = dict(ar_in)
        lid = ar["locus_id"]
        if lid.startswith("T4_TRACE_"):
            tid = lid[len("T4_TRACE_"):]
            if tid not in tid_to_eid:
                continue
            eid = tid_to_eid[tid]
            ar["locus_id"] = f"T4_TRACE_{eid}"
            ar["alternative_id"] = ar["alternative_id"].replace(tid, eid, 1)
            if v07_contract:
                eo = eobj_by_eid[eid]
                rcode, fterm, fval, _ = _parse_t4_reason_fields(eo)
                ar["primary_element_id"] = eid
                ar["reason_code"] = rcode
                ar["flagged_term"] = fterm
                ar["flagged_term_value"] = fval
                if v071_contract:
                    ar["alt_source"] = "engine_t4_trace"
                covered_t4_primary_eids.add(eid)
        elif v07_contract:
            ar["primary_element_id"] = ""
            ar["reason_code"] = "dp_kbest"
            ar["flagged_term"] = ""
            ar["flagged_term_value"] = ""
            if v071_contract:
                ar["alt_source"] = "engine_dp"
        alt_rows.append(ar)

    if v07_contract:
        # Ensure EVERY T4 element (including all per-term-demoted & LOC-covered T4s) has >= 1 row with primary_element_id
        seam_by_pair = {(r["fragment_a"], r["fragment_b"]): r for r in ev_rows}
        best_inc_by_fk = {}
        for r in ev_rows:
            for fk in (r["fragment_a"], r["fragment_b"]):
                prev = best_inc_by_fk.get(fk)
                if prev is None or float(r["score"]) > float(prev["score"]):
                    best_inc_by_fk[fk] = r

        for eo in published_elems:
            if eo["tier"] != "T4":
                continue
            eid = eo["element_id"]
            if eid in covered_t4_primary_eids:
                continue
            rcode, fterm, fval, _ = _parse_t4_reason_fields(eo)
            alt_p, delta = _build_t4_alternative_partition(eo, seam_by_pair, best_inc_by_fk)
            lid = f"T4_TRACE_{eid}"
            row_t4 = {
                "locus_id": lid,
                "alternative_id": f"{lid}_alt1_{rcode}",
                "primary_element_id": eid,
                "reason_code": rcode,
                "flagged_term": fterm,
                "flagged_term_value": fval,
                "partition": alt_p,
                "score": round(float(eo["score"]) - delta, 4),
                "delta_to_best": delta,
            }
            if v071_contract:
                row_t4["alt_source"] = "engine_t4_trace"
            alt_rows.append(row_t4)
            covered_t4_primary_eids.add(eid)

    b2_rows = []
    if v07_b2:
        print("[Stage 2 v0.7] Generating B2 HERVd-style alternatives (primary calls untouched)...", flush=True)
        b2_rows = generate_b2_alternatives(
            target_chroms, published_elems, rel_rows, ev_rows,
            erv_by_chrom, non_erv_by_chrom, params, args.fasta,
        )
        if v07_contract:
            for br in b2_rows:
                if v071_contract:
                    br = dict(br, alt_source="engine_b2")
                alt_rows.append(br)
        else:
            for br in b2_rows:
                alt_rows.append({k: br[k] for k in ("locus_id", "alternative_id", "partition", "score", "delta_to_best")})
        print(f"  Generated {len(b2_rows):,} B2 alternative rows.", flush=True)

    k4_split_alt_rows = []
    if v071_k4_alts and args.k4_split_alts_tsv and os.path.exists(args.k4_split_alts_tsv):
        fk_to_cur_eid = {f["fkey"]: e["element_id"] for e in published_elems for f in e["frags"]}
        target_cset = set(target_chroms)
        df_k4_in = pd.read_csv(args.k4_split_alts_tsv, sep="\t", low_memory=False)
        for kr in df_k4_in.to_dict("records"):
            if str(kr["chrom"]) not in target_cset:
                continue
            fks = [x for x in str(kr["v06_fkeys"]).split(",") if x]
            cur_eids = []
            for fk in fks:
                ce = fk_to_cur_eid.get(fk)
                if ce and ce not in cur_eids:
                    cur_eids.append(ce)
            if not cur_eids:
                continue
            row_k4 = {
                "locus_id": str(kr["locus_id"]),
                "alternative_id": str(kr["alternative_id"]),
                "primary_element_id": ";".join(cur_eids),
                "reason_code": "k4_fix_split",
                "flagged_term": str(kr.get("flagged_term", "k4_tsd_bonus_removed")),
                "flagged_term_value": str(kr["flagged_term_value"]),
                "partition": str(kr["partition"]),
                "score": round(float(kr["score"]), 4),
                "delta_to_best": round(float(kr["delta_to_best"]), 4),
            }
            if v071_contract:
                row_k4["alt_source"] = "v06_to_v07_transition"
            k4_split_alt_rows.append(row_k4)
        alt_rows.extend(k4_split_alt_rows)
        print(f"  Added {len(k4_split_alt_rows):,} k4_fix_split transition alternatives from {args.k4_split_alts_tsv}.", flush=True)

    os.makedirs(args.out_dir, exist_ok=True)
    df_el = pd.DataFrame(elem_rows)
    df_mem = pd.DataFrame(mem_rows)
    df_rel = pd.DataFrame(rel_rows, columns=["element_id_a", "relation", "element_id_b", "evidence"])
    if v071_contract:
        alt_cols = ["locus_id", "alternative_id", "primary_element_id", "reason_code", "alt_source", "flagged_term", "flagged_term_value", "partition", "score", "delta_to_best"]
    elif v07_contract:
        alt_cols = ["locus_id", "alternative_id", "primary_element_id", "reason_code", "flagged_term", "flagged_term_value", "partition", "score", "delta_to_best"]
    else:
        alt_cols = ["locus_id", "alternative_id", "partition", "score", "delta_to_best"]
    df_alt = pd.DataFrame(alt_rows, columns=alt_cols)
    df_ev = pd.DataFrame(ev_rows)

    expected_frags = sum(len(erv_by_chrom[c]) for c in target_chroms) - (non_erv_singleton * int(c3_drop_non_erv))
    assert len(df_mem) == expected_frags, f"Membership count mismatch: {len(df_mem)} vs {expected_frags}"
    assert df_mem["fragment_key"].nunique() == expected_frags, "Duplicate fragment_key!"
    assert (df_el["start"] <= df_el["end"]).all(), "Invalid coordinates!"
    assert df_el["tier"].isin(["T1", "T2", "T3", "T4"]).all(), "Invalid tier!"
    assert df_mem["role"].isin(["5LTR", "int", "3LTR", "LTR_unknown"]).all(), "Invalid role!"
    if len(df_ev):
        assert (df_ev["evidence_source"].fillna("") != "").all(), "Empty evidence_source!"
    if v07_contract:
        t4_eids = set(df_el[df_el["tier"] == "T4"]["element_id"])
        alt_peids = set()
        for val in df_alt["primary_element_id"].fillna(""):
            for tok in str(val).split(";"):
                if tok:
                    alt_peids.add(tok)
        missing_t4 = t4_eids - alt_peids
        assert not missing_t4, f"v0.7 contract violation: {len(missing_t4)} T4 elements missing primary_element_id in alternatives.tsv!"

    if wd is not None:
        wd.check_and_wait("write_tables", requested_workers=1, est_mem_per_worker_gib=0.5, need_disk_write=True)
    atomic_write_tsv(df_el, os.path.join(args.out_dir, "elements.tsv"))
    atomic_write_tsv(df_mem, os.path.join(args.out_dir, "membership.tsv"))
    atomic_write_tsv(df_rel, os.path.join(args.out_dir, "relations.tsv"))
    atomic_write_tsv(df_alt, os.path.join(args.out_dir, "alternatives.tsv"))
    atomic_write_tsv(df_ev, os.path.join(args.out_dir, "evidence.tsv"))

    run_status_row = None
    if v07_self_audit:
        print("[Stage 2 v0.7] Running automated end-of-run self_audit/ (A2-A6)...", flush=True)
        run_status_row = run_full_self_audit(
            args.out_dir, target_chroms, published_elems, ev_rows, rel_rows,
            erv_by_chrom, non_erv_by_chrom, ev, ev_lite, params,
            fam_counts, genome_len, args.fasta, input_contract,
            a2_precomputed=a2_precomputed, demotion_summary=demotion_summary,
            workers=args.workers, watchdog=wd, fdr_lookup=fdr_lookup,
        )
        print(f"  Self-audit status: {run_status_row['run_status']} ({run_status_row['self_audit_runtime_s']}s)", flush=True)

    dt = time.time() - t0
    summary = {
        "chroms": args.chroms,
        "runtime_s": round(dt, 2),
        "n_fragments": int(len(df_mem)),
        "n_elements": int(len(df_el)),
        "n_task3_relabelled_frags": n_relabelled,
        "n_fdr_demoted_T4": n_fdr_demoted_total,
        "n_self_tsd_veto_seams": int(df_ev["self_tsd_veto"].sum()) if len(df_ev) else 0,
        "structure_counts": df_el["structure"].value_counts().to_dict(),
        "tier_counts": df_el["tier"].value_counts().to_dict(),
        "tier_by_structure": df_el.groupby(["structure", "tier"]).size().unstack(fill_value=0).to_dict(),
        "n_relations": int(len(df_rel)),
        "relation_counts": df_rel["relation"].value_counts().to_dict() if len(df_rel) else {},
        "n_alternatives_rows": int(len(df_alt)),
        "n_loci_with_alternatives": int(df_alt["locus_id"].nunique()) if len(df_alt) else 0,
        "n_seams_evaluated": int(len(df_ev)),
        "seam_decisions": df_ev["decision"].value_counts().to_dict() if len(df_ev) else {},
        "n_peeled_erv_elements": n_peeled_total,
        "non_erv_joined": non_erv_joined,
        "non_erv_singleton": non_erv_singleton,
        "frame_disagree_elements": frame_disagree_elems,
        "frame_disagree_joined_seams": int(df_ev[(df_ev["decision"] == "joined") & (df_ev["frame_disagree"])].shape[0]) if len(df_ev) else 0,
        "input_contract": input_contract,
    }
    if v07_contract or v07_demote or v07_b2 or v07_qa or narrow_peel_events_all:
        summary["v07"] = {
            "narrow_peel_events_n": len(narrow_peel_events_all),
            "b2_alternatives_n": len(b2_rows),
            "per_term_demotion": demotion_summary or {},
            "qa_cons_region_flagged_models_n": len(flagged_models),
            "qa_cons_region_flagged_elements_n": n_cons_reg_flagged_elems,
            "run_status": run_status_row or {},
        }
        if v071_contract or v071_k4_alts:
            summary["v07"]["k4_fix_split_alternatives_n"] = len(k4_split_alt_rows)
    if args.summary_json:
        atomic_write_json(summary, args.summary_json)

    if args.write_sha256 or v07_contract:
        sum_fn = os.path.basename(args.summary_json) if (args.summary_json and os.path.dirname(os.path.abspath(args.summary_json)) == os.path.abspath(args.out_dir)) else "summary.json"
        _write_sha256_manifest(args.out_dir, ["elements.tsv", "membership.tsv", "evidence.tsv", "alternatives.tsv", "relations.tsv", sum_fn])

    print(f"\n[Stage 2 v0.7] COMPLETED in {dt:.1f}s!")
    print(f"  Elements: {len(df_el):,} | Fragments: {len(df_mem):,}")
    print(f"  Structures: {summary['structure_counts']}")
    print(f"  Tiers:      {summary['tier_counts']} (bin FDR->T4: {summary['n_fdr_demoted_T4']:,})")
    print(f"  Self-TSD veto seams evaluated: {summary['n_self_tsd_veto_seams']:,}")
    print(f"  Relations:  {summary['relation_counts']} (peeled ERVs: {summary['n_peeled_erv_elements']:,}, narrow-peeled: {len(narrow_peel_events_all):,})")
    print(f"  Loci w/ alts: {summary['n_loci_with_alternatives']:,} ({len(df_alt):,} rows; B2: {len(b2_rows):,})")
    print(f"  Seams:      {summary['seam_decisions']}")
    print(f"  Non-ERV competition rows: {non_erv_joined} joined, {non_erv_singleton} non_ERV singletons")
    print(f"  Frame disagreements: {summary['frame_disagree_joined_seams']:,} joined seams across {frame_disagree_elems:,} elements")


if __name__ == "__main__":
    main()
