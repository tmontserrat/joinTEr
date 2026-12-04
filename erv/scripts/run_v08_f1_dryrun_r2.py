#!/usr/bin/env python3
"""
TEjoiner-ERV v0.8 Design — Second-Pass Layer Dry Run (Part A) + R2 Census (Part B).
Read-only, zero DP runs with new flags, zero engine/parameter edits, h39_dev ONLY,
R3 halfB never touched, blind to comparators.

Part A: Pure table classification on logs/v08_f1_design/f1_atlas_cases.tsv (+ f1_atlas_opp6.tsv)
  - Main rule (base):
      H_end    = exact family-length TSD around A ending at L  OR  B starts <= 200 bp
      H_inside = |m| <= 50 AND (L own TSD OR L younger > div_peel_tol OR recurrent >= k_model OR exact TSD around A+B)
      Outcome  = corrected (H_inside & not H_end, protected if A complete w/ exact outer TSD)
                 | flagged_with_alternative (conflict OR continuity-only OR protected complete)
                 | untouched (no continuity)
  - Sensitivity 1 (sens1_pit75): H_end also counts high 5'-3' LTR identity (PIT >= 0.75 vs f0)
  - Sensitivity 2 (sens2_cont_only): continuity alone (|m| <= 50) counts as H_inside
  - Local rescoring next to v0.7.1 split (frozen evaluate_seam across L as insert; no DP).

Part B: R2 Census — L1-mediated retrotransposed ERV copies (structure ONLY, zero family names in detector!)
  Pre-registered structural thresholds (fixed before counting):
    - 5' LTR start truncation : cons_start(5LTR) >= 100 bp AND cons_start(5LTR) / ltr5_len >= 0.15
    - 3' LTR end truncation   : (ltr3_len - cons_end(3LTR)) >= 100 bp AND (ltr3_len - cons_end(3LTR)) / ltr3_len >= 0.15
    - Poly(A) tract           : within 30 bp downstream of 3' end (in RNA/transcription strand sense),
                                a window of length 10..30 bp with >= 10 A's and >= 80% A.
    - L1-style TSD (7-20 bp)  : exact direct repeat of length 7..20 bp (non-homopolymer, non-dinuc,
                                not >= 80% A/T) matching between [5'_end - 25, 5'_end + 5] and
                                [polyA_end - 3, polyA_end + 25].
  Evaluates BOTH strict complete (5LTR-int-3LTR, both LTRs truncated) AND 5'-truncated partials
  (int-3LTR, 3'LTR truncated) + controls (12 shifted flanks +-25..150 bp; opposite-strand LTR pairs),
  and checks overlap with E1-broken HERV-W primate-empty-site elements (logs/v08_feas/e1_lost_joins.tsv).

Outputs under logs/v08_f1_design/:
  - layer_dryrun_cases.tsv
  - layer_dryrun_summary.json
  - r2_census.tsv
  - r2_summary.json
"""

import collections
import json
import math
import os
import pickle
import sys
import time
import numpy as np
import pandas as pd
from scipy import stats

V05_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(V05_DIR, "scripts"))

import v08_ovn_common as ovn
from seq_utils import IndexedFasta, revcomp

# Pre-registered R2 structural thresholds (fixed before counting; ZERO family names)
R2_LTR5_MIN_START_BP = 100
R2_LTR5_MIN_START_FRAC = 0.15
R2_LTR3_MIN_END_TRUNC_BP = 100
R2_LTR3_MIN_END_TRUNC_FRAC = 0.15
R2_POLYA_SEARCH_BP = 30
R2_POLYA_MIN_A = 10
R2_POLYA_MIN_FRAC = 0.80
R2_TSD_MIN_K = 7
R2_TSD_MAX_K = 20
R2_SHIFTS = (-150, -125, -100, -75, -50, -25, 25, 50, 75, 100, 125, 150)


# ==============================================================================
# PART A: SECOND-PASS LAYER DRY RUN (PURE TABLE CLASSIFICATION)
# ==============================================================================

def classify_row(row, variant="base"):
    """Pure table classification under base / sens1_pit75 / sens2_cont_only."""
    cont = bool(row["h_in_cont_m50"])
    if not cont:
        return "untouched", "no_continuity"

    a_tsd = bool(row["h_end_a_outer_tsd_exact"] or row["h_end_a_outer_tsd_tight"])
    b_tsd_prot = bool(row.get("h_end_b_complete", False) and row.get("h_end_b_outer_tsd_exact", False))
    any_comp_prot = bool((row["h_end_a_complete_at_l"] and a_tsd) or b_tsd_prot)
    b_st200 = bool(row["h_end_b_starts_le200"])
    pit_val = row["h_end_a_ltr_pit_f0"]
    high_pit = bool(pd.notna(pit_val) and str(pit_val) != "" and float(pit_val) >= 0.75)

    h_end = a_tsd or b_st200
    if variant == "sens1_pit75":
        h_end = h_end or high_pit

    l_tsd = bool(row["h_in_l_own_tsd_exact"] or row["h_in_l_own_tsd_tight"])
    l_yng = bool(row["h_in_l_younger_gt_peel_tol"])
    l_rec = bool(row["h_in_rec_pass"])
    ab_tsd = bool(row["h_in_ab_outer_tsd_exact"] or row["h_in_ab_outer_tsd_tight"])
    h_in_extra = l_tsd or l_yng or l_rec or ab_tsd

    if variant == "sens2_cont_only":
        h_in = cont
    else:
        h_in = cont and h_in_extra

    if h_in and not h_end:
        if any_comp_prot:
            return "flagged_with_alternative", "protected_complete_with_outer_tsd"
        return "corrected", "h_inside_only"
    if h_in and h_end:
        return "flagged_with_alternative", "conflict_both_sides"
    if (not h_in) and h_end:
        return "flagged_with_alternative", "continuity_plus_h_end"
    return "flagged_with_alternative", "continuity_only"


def classify_opp6_row(row, variant="base"):
    """Classify last night's 6 opp-strand false joins under the exact same provisional rules."""
    # All 6 opp-strand joins from last night had |m| <= 50 (required by _opp_f1_new_joins_worker)
    cont = True
    is_later = bool(row.get("is_later_insertion", False))
    ab_tsd = bool(row.get("outer_tsd_exact", False) or row.get("outer_tsd_tight", False))
    # None were in a recurrent key (verified in Block 1: recurrent=0)
    h_in_extra = is_later or ab_tsd
    h_in = cont if variant == "sens2_cont_only" else (cont and h_in_extra)
    # Conservatively assume H_end = False unless known (worst-case upper bound for opp-strand false corrections!)
    if h_in:
        return "corrected"
    return "flagged_with_alternative"


def run_part_a():
    print("\n=== Part A: Second-Pass Layer Dry Run (Pure Table Classification, No DP) ===", flush=True)
    out_dir = os.path.join(V05_DIR, "logs/v08_f1_design")
    df = pd.read_csv(os.path.join(out_dir, "f1_atlas_cases.tsv"), sep="\t", low_memory=False)
    opp6_path = os.path.join(out_dir, "f1_atlas_opp6.tsv")
    df_opp6 = pd.read_csv(opp6_path, sep="\t") if os.path.exists(opp6_path) and os.path.getsize(opp6_path) > 5 else pd.DataFrame()

    variants = ("base", "sens1_pit75", "sens2_cont_only")
    for v in variants:
        outs = [classify_row(r, v) for r in df.to_dict("records")]
        df[f"outcome_{v}"] = [x[0] for x in outs]
        df[f"reason_{v}"] = [x[1] for x in outs]

    ovn.atomic_write_tsv(df, os.path.join(out_dir, "layer_dryrun_cases.tsv"))

    summary = {"n_union_cases": int(len(df)), "n_opp6": int(len(df_opp6)), "variants": {}}
    for v in variants:
        col = f"outcome_{v}"
        rcol = f"reason_{v}"

        def _cnts(sub):
            c = collections.Counter(sub[col])
            return {
                "n": int(len(sub)),
                "corrected": int(c["corrected"]),
                "flagged_with_alternative": int(c["flagged_with_alternative"]),
                "untouched": int(c["untouched"]),
            }

        corr_df = df[df[col] == "corrected"]
        # Local rescoring summary for corrected cases
        j_ins = pd.to_numeric(corr_df["ctx_join_as_insert_score"], errors="coerce").dropna()
        j_unp = pd.to_numeric(corr_df["ctx_join_unpeeled_score"], errors="coerce").dropna()
        sp_sc = pd.to_numeric(corr_df["ctx_split_seam_score"], errors="coerce").dropna()

        # Opp6 classification
        opp6_cls = collections.Counter(classify_opp6_row(r, v) for r in df_opp6.to_dict("records")) if len(df_opp6) > 0 else collections.Counter()

        # Broken 3 check
        b3_df = df[df["is_broken_supported3"] == True]
        b3_details = [
            {
                "case_id": r["case_id"], "igv": r["igv_coords_2kb"],
                "elem_a_tier": r["elem_a_tier"], "outcome": r[col], "reason": r[rcol],
                "h_end_a_tsd": bool(r["h_end_a_outer_tsd_exact"] or r["h_end_a_outer_tsd_tight"]),
            }
            for r in b3_df.to_dict("records")
        ]

        summary["variants"][v] = {
            "overall_union": _cnts(df),
            "false_completes_23": _cnts(df[df["strict_has_false_complete"] == True]),
            "strict32": _cnts(df[df["in_strict32"] == True]),
            "changed58": _cnts(df[df["in_changed58"] == True]),
            "broken_supported3": _cnts(b3_df),
            "broken_supported3_details": b3_details,
            "broken_supported3_any_broken": any(x["outcome"] == "corrected" for x in b3_details),
            "opp6_classification": dict(opp6_cls),
            "eval_only_named3": _cnts(df[df["in_named3"] == True]),
            "eval_only_chat15": _cnts(df[df["in_chat15"] == True]),
            "eval_only_split44": _cnts(df[df["in_split44"] == True]),
            "by_class": {str(k): _cnts(g) for k, g in df.groupby("erv_class")},
            "by_tier_A": {str(k): _cnts(g) for k, g in df.groupby("elem_a_tier")},
            "local_rescoring_corrected": {
                "n_scored_join_as_insert": int(len(j_ins)),
                "n_join_as_insert_gt0": int((j_ins > 0).sum()),
                "med_join_as_insert": round(float(j_ins.median()), 3) if len(j_ins) else None,
                "med_join_unpeeled": round(float(j_unp.median()), 3) if len(j_unp) else None,
                "med_split_seam": round(float(sp_sc.median()), 3) if len(sp_sc) else None,
            },
        }
        print(
            f"  [Part A {v:15s}] union corr={summary['variants'][v]['overall_union']['corrected']}, "
            f"flag={summary['variants'][v]['overall_union']['flagged_with_alternative']}, "
            f"false23 corr={summary['variants'][v]['false_completes_23']['corrected']}/{summary['variants'][v]['false_completes_23']['n']}, "
            f"broken3_safe={not summary['variants'][v]['broken_supported3_any_broken']}, "
            f"opp6_corr={opp6_cls.get('corrected', 0)}/{len(df_opp6)}, "
            f"named3={summary['variants'][v]['eval_only_named3']['corrected']}/3, "
            f"chat15={summary['variants'][v]['eval_only_chat15']['corrected']}/15, "
            f"split44={summary['variants'][v]['eval_only_split44']['corrected']}/44",
            flush=True,
        )

    ovn.atomic_write_json(summary, os.path.join(out_dir, "layer_dryrun_summary.json"))
    return summary


# ==============================================================================
# PART B: R2 CENSUS — L1-MEDIATED RETROTRANSPOSED ERVS (STRUCTURE ONLY)
# ==============================================================================

def _is_low_comp_or_at_rich(km):
    if "N" in km or len(set(km)) <= 1:
        return True
    if len(set(km[::2])) == 1 and len(set(km[1::2])) == 1:
        return True
    # Exclude >=80% A or >=80% T kmers so poly(A)/poly(T) tracts cannot self-match as a TSD
    a_cnt = km.count("A")
    t_cnt = km.count("T")
    if a_cnt / len(km) >= 0.80 or t_cnt / len(km) >= 0.80:
        return True
    return False


def find_polya_after_3p(seq_downstream):
    """
    Search RNA-sense downstream sequence (length ~60 bp, starting at 1 bp after 3' end)
    for a poly(A) run (>=10 A, >=80% A) starting within the first R2_POLYA_SEARCH_BP (30 bp).
    Returns (found, start_offset_0b, end_offset_0b_excl, n_A, frac_A, run_seq).
    """
    n = len(seq_downstream)
    if n < R2_POLYA_MIN_A:
        return False, -1, -1, 0, 0.0, ""
    best = None
    max_start = min(R2_POLYA_SEARCH_BP, n - R2_POLYA_MIN_A + 1)
    for s in range(max_start):
        if seq_downstream[s] != "A":
            continue
        # Extend greedily up to 35 bp while maintaining >= 80% A
        a_cnt = 0
        best_e = -1
        best_a = 0
        for e in range(s, min(n, s + 40)):
            if seq_downstream[e] == "A":
                a_cnt += 1
            ln = e - s + 1
            if ln >= R2_POLYA_MIN_A and a_cnt >= R2_POLYA_MIN_A and (a_cnt / ln) >= R2_POLYA_MIN_FRAC:
                best_e = e + 1
                best_a = a_cnt
        if best_e != -1:
            # Trim trailing non-A bases
            while best_e > s and seq_downstream[best_e - 1] != "A":
                best_e -= 1
            ln = best_e - s
            a_cnt = seq_downstream[s:best_e].count("A")
            if ln >= R2_POLYA_MIN_A and a_cnt >= R2_POLYA_MIN_A and (a_cnt / ln) >= R2_POLYA_MIN_FRAC:
                cand = (a_cnt, -s, s, best_e, a_cnt / ln)
                if best is None or cand > best:
                    best = cand
    if best is None:
        return False, -1, -1, 0, 0.0, ""
    a_cnt, _, s, e, frac = best
    return True, s, e, a_cnt, round(frac, 3), seq_downstream[s:e]


def find_l1_tsd(left_rna_flank, right_rna_flank, min_k=R2_TSD_MIN_K, max_k=R2_TSD_MAX_K):
    """
    Find longest exact non-low-complexity, non-poly(A/T) direct repeat of length k in [min_k, max_k]
    shared between left_rna_flank (5' flank in RNA sense) and right_rna_flank (right flank after poly(A) in RNA sense).
    """
    if len(left_rna_flank) < min_k or len(right_rna_flank) < min_k:
        return False, 0, ""
    # Check longest k first down to min_k
    for k in range(min(max_k, len(left_rna_flank), len(right_rna_flank)), min_k - 1, -1):
        l_set = set()
        for i in range(len(left_rna_flank) - k + 1):
            km = left_rna_flank[i:i + k]
            if not _is_low_comp_or_at_rich(km):
                l_set.add(km)
        if not l_set:
            continue
        for j in range(len(right_rna_flank) - k + 1):
            km = right_rna_flank[j:j + k]
            if km in l_set:
                return True, k, km
    return False, 0, ""


def eval_r2_flanks(fasta, chrom, s, e, strand, shift_bp=0):
    """
    Evaluate R2 poly(A) + L1-style 7-20 bp TSD at [s + shift_bp, e + shift_bp] in RNA (transcription) sense.
    Returns dict with has_polya, has_tsd, has_both, tsd_k, tsd_motif, polya_len, polya_offset.
    """
    clen = fasta.chrom_len(chrom)
    ss = s + shift_bp
    ee = e + shift_bp
    if ss < 100 or ee > clen - 100 or ee <= ss:
        return None
    if strand == "+":
        fl5 = fasta.fetch(chrom, ss - 25, ss + 5)
        dn = fasta.fetch(chrom, ee + 1, ee + 70)
    else:
        fl5 = revcomp(fasta.fetch(chrom, ee - 5, ee + 25))
        dn = revcomp(fasta.fetch(chrom, ss - 70, ss - 1))

    has_pa, pa_s, pa_e, pa_na, pa_frac, pa_seq = find_polya_after_3p(dn)
    if not has_pa:
        return {
            "has_polya": False, "has_tsd": False, "has_both": False,
            "tsd_k": 0, "tsd_motif": "", "polya_offset": -1, "polya_len": 0, "polya_nA": 0, "polya_frac": 0.0,
        }
    # Right flank anchored right after poly(A) tract: [pa_e - 3, pa_e + 25]
    if strand == "+":
        r_start = ee + 1 + max(0, pa_e - 3)
        r_end = ee + 1 + pa_e + 25
        fl3 = fasta.fetch(chrom, r_start, r_end)
    else:
        # On '-' strand, offset pa_e downstream of ss-1 is genomic ss - 1 - pa_e
        r_hi = ss - 1 - max(0, pa_e - 3)
        r_lo = ss - 1 - (pa_e + 25)
        fl3 = revcomp(fasta.fetch(chrom, r_lo, r_hi))

    has_tsd, tsd_k, tsd_m = find_l1_tsd(fl5, fl3)
    return {
        "has_polya": True, "has_tsd": bool(has_tsd), "has_both": bool(has_tsd),
        "tsd_k": int(tsd_k), "tsd_motif": tsd_m,
        "polya_offset": int(pa_s), "polya_len": int(pa_e - pa_s),
        "polya_nA": int(pa_na), "polya_frac": float(pa_frac),
    }


def run_part_b():
    print("\n=== Part B: R2 Census — L1-Mediated HERV-W-like Copies (Structure ONLY, Zero Family Names) ===", flush=True)
    t0 = time.time()
    out_dir = os.path.join(V05_DIR, "logs/v08_f1_design")
    chroms = ovn.DEV_CHROMS_H39

    erv_by_chrom = pickle.load(open(os.path.join(V05_DIR, "../neon/work/erv_fragments.pkl"), "rb"))
    base_elems_by_c, _ = ovn.load_v071_baseline(os.path.join(V05_DIR, "out_v071"), chroms, erv_by_chrom)
    fk_map = {f["fkey"]: f for c in chroms for f in erv_by_chrom.get(c, ())}
    fasta = IndexedFasta(ovn.HFA)

    # Scan ALL v0.7.1 elements (complete 5LTR-int-3LTR AND partials 5LTR-int / int-3LTR)
    # STRICTLY BY STRUCTURE (ZERO family names checked anywhere in detector!)
    struct_cands = {"complete_both_ltr_trunc": [], "partial_int_3ltr_trunc": [], "partial_5ltr_int_trunc": []}
    n_scanned = collections.Counter()

    for c in chroms:
        for e in base_elems_by_c[c]:
            st_type = e["struct"]
            if st_type not in ("5LTR-int-3LTR", "int-3LTR", "5LTR-int"):
                continue
            n_scanned[st_type] += 1
            l5 = [fk_map[k] for k, rl in zip(e["fkeys"], e["roles"]) if rl == "5LTR" and k in fk_map]
            l3 = [fk_map[k] for k, rl in zip(e["fkeys"], e["roles"]) if rl == "3LTR" and k in fk_map]

            ltr5_trunc = False
            l5_start_bp = 0
            l5_start_frac = 0.0
            if l5:
                f5 = l5[0]  # 5'-most fragment of 5LTR (in transcription order)
                l5_len = max(1, int(f5["frame_model_len"]))
                l5_start_bp = max(0, int(f5["cons_start"]) - 1)
                l5_start_frac = round(l5_start_bp / l5_len, 4)
                ltr5_trunc = (l5_start_bp >= R2_LTR5_MIN_START_BP) and (l5_start_frac >= R2_LTR5_MIN_START_FRAC)

            ltr3_trunc = False
            l3_end_bp = 0
            l3_end_frac = 0.0
            if l3:
                f3 = l3[-1]  # 3'-most fragment of 3LTR (in transcription order)
                l3_len = max(1, int(f3["frame_model_len"]))
                l3_end_bp = max(0, l3_len - int(f3["cons_end"]))
                l3_end_frac = round(l3_end_bp / l3_len, 4)
                ltr3_trunc = (l3_end_bp >= R2_LTR3_MIN_END_TRUNC_BP) and (l3_end_frac >= R2_LTR3_MIN_END_TRUNC_FRAC)

            if st_type == "5LTR-int-3LTR" and ltr5_trunc and ltr3_trunc:
                cat = "complete_both_ltr_trunc"
            elif st_type == "int-3LTR" and ltr3_trunc:
                cat = "partial_int_3ltr_trunc"
            elif st_type == "5LTR-int" and ltr5_trunc:
                cat = "partial_5ltr_int_trunc"
            else:
                continue

            struct_cands[cat].append({
                "elem": e, "cat": cat,
                "l5_start_bp": l5_start_bp, "l5_start_frac": l5_start_frac,
                "l3_end_bp": l3_end_bp, "l3_end_frac": l3_end_frac,
            })

    # Evaluate poly(A) + L1-style 7-20 bp TSD + 12 shifted flanks on every structurally truncated candidate!
    r2_rows = []
    stats_by_cat = {}
    for cat, clist in struct_cands.items():
        n_struct = len(clist)
        obs_pa = obs_both = 0
        sh_pa = sh_both = sh_n = 0
        fam_counts_both = collections.Counter()
        cls_counts_both = collections.Counter()
        tier_counts_both = collections.Counter()
        tsd_k_hist = collections.Counter()

        for item in clist:
            e = item["elem"]
            obs = eval_r2_flanks(fasta, e["chrom"], int(e["start"]), int(e["end"]), e["strand"], shift_bp=0)
            if obs is None:
                continue
            if obs["has_polya"]:
                obs_pa += 1
            if obs["has_both"]:
                obs_both += 1
                # Record family/class/tier AFTER detection (interpretation only!)
                fams = str(e["families"])
                top_fam = fams.split(";")[0] if fams else "unknown"
                fam_counts_both[fams] += 1
                cls_counts_both[ovn.CLASS_MAP.get(e["eff_class"], e["eff_class"])] += 1
                tier_counts_both[e["tier"]] += 1
                tsd_k_hist[obs["tsd_k"]] += 1
                r2_rows.append({
                    "element_id": e["element_id"],
                    "igv_coords_2kb": f"{e['chrom']}:{max(1, int(e['start']) - 2000)}-{int(e['end']) + 2000}",
                    "chrom": e["chrom"],
                    "start": int(e["start"]),
                    "end": int(e["end"]),
                    "strand": e["strand"],
                    "r2_category": cat,
                    "v071_structure": e["struct"],
                    "v071_tier": e["tier"],
                    "erv_class": ovn.CLASS_MAP.get(e["eff_class"], e["eff_class"]),
                    "families_post_hoc": fams,
                    "is_hervw_post_hoc": bool("HERV17" in fams or "LTR17" in fams),
                    "l5_start_trunc_bp": item["l5_start_bp"],
                    "l5_start_trunc_frac": item["l5_start_frac"],
                    "l3_end_trunc_bp": item["l3_end_bp"],
                    "l3_end_trunc_frac": item["l3_end_frac"],
                    "polya_offset_bp": obs["polya_offset"],
                    "polya_len_bp": obs["polya_len"],
                    "polya_nA": obs["polya_nA"],
                    "polya_frac": obs["polya_frac"],
                    "tsd_k": obs["tsd_k"],
                    "tsd_motif": obs["tsd_motif"],
                })

            for sh in R2_SHIFTS:
                sr = eval_r2_flanks(fasta, e["chrom"], int(e["start"]), int(e["end"]), e["strand"], shift_bp=sh)
                if sr is None:
                    continue
                sh_n += 1
                if sr["has_polya"]:
                    sh_pa += 1
                if sr["has_both"]:
                    sh_both += 1

        mean_sh_pa = sh_pa / float(len(R2_SHIFTS))
        mean_sh_both = sh_both / float(len(R2_SHIFTS))
        fdr_both = min(1.0, mean_sh_both / obs_both) if obs_both > 0 else 1.0
        # Exact Poisson 95% upper bound on shifted-flank false hits divided by obs_both
        u95_sh_both = float(stats.chi2.ppf(0.975, 2 * (sh_both + 1)) / 2.0) / float(len(R2_SHIFTS))
        fdr_u95 = min(1.0, u95_sh_both / obs_both) if obs_both > 0 else 1.0
        enrich_both = (obs_both / mean_sh_both) if mean_sh_both > 0 else float("inf")
        n_hervw = sum(v for k, v in fam_counts_both.items() if ("HERV17" in k or "LTR17" in k))

        stats_by_cat[cat] = {
            "n_struct_truncated": n_struct,
            "obs_polya": obs_pa,
            "obs_polya_and_tsd": obs_both,
            "shift12_mean_polya": round(mean_sh_pa, 2),
            "shift12_mean_both": round(mean_sh_both, 3),
            "shift12_total_both": sh_both,
            "enrich_vs_shift_both": round(enrich_both, 2) if math.isfinite(enrich_both) else None,
            "fdr_vs_shift_est": round(fdr_both, 4),
            "fdr_vs_shift_u95": round(fdr_u95, 4),
            "n_hervw_post_hoc": int(n_hervw),
            "frac_hervw_post_hoc": round(n_hervw / max(1, obs_both), 4),
            "by_class_post_hoc": dict(cls_counts_both),
            "by_tier_v071": dict(tier_counts_both),
            "top_families_post_hoc": dict(fam_counts_both.most_common(12)),
            "tsd_k_hist": {str(k): int(v) for k, v in sorted(tsd_k_hist.items())},
        }
        print(
            f"  [R2 {cat:24s}] trunc={n_struct:,}, polyA={obs_pa}, polyA+TSD7_20={obs_both} "
            f"(shift_mean={mean_sh_both:.2f}, enrich={enrich_both:.1f}x, FDR={fdr_both:.4f}, u95={fdr_u95:.4f}), "
            f"HERV-W={n_hervw}/{obs_both} ({100*n_hervw/max(1,obs_both):.1f}%)",
            flush=True,
        )

    # Opposite-strand control: pair a 5'-truncated LTR on strand s with a 3'-truncated LTR on strand -s
    # within 2..12 kb on the same chrom (exact structural analog of complete_both_ltr_trunc, opposite strands!)
    opp_tested = opp_pa = opp_both = 0
    for c in chroms:
        ltrs = [f for f in erv_by_chrom.get(c, ()) if not f["is_non_erv"] and f["part"] == "LTR"]
        ltrs.sort(key=lambda x: x["start"])
        n = len(ltrs)
        for i in range(n):
            fl = ltrs[i]
            fl_len = max(1, int(fl["frame_model_len"]))
            # Check if fl is 5'-truncated in its own strand sense
            if fl["strand"] == "+":
                fl_tr5 = (max(0, fl["cons_start"] - 1) >= R2_LTR5_MIN_START_BP) and (max(0, fl["cons_start"] - 1) / fl_len >= R2_LTR5_MIN_START_FRAC)
            else:
                fl_tr5 = (max(0, fl_len - fl["cons_end"]) >= R2_LTR3_MIN_END_TRUNC_BP) and (max(0, fl_len - fl["cons_end"]) / fl_len >= R2_LTR3_MIN_END_TRUNC_FRAC)
            if not fl_tr5:
                continue
            for j in range(i + 1, n):
                fr = ltrs[j]
                span = fr["end"] - fl["start"] + 1
                if span > 12000:
                    break
                if span < 2000:
                    continue
                if fr["strand"] == fl["strand"] or fr["eff_class"] != fl["eff_class"]:
                    continue
                fr_len = max(1, int(fr["frame_model_len"]))
                # Project fr onto fl's strand: test 3'-truncation on right end
                if fl["strand"] == "+":
                    fr_tr3 = (max(0, fr_len - fr["cons_end"]) >= R2_LTR3_MIN_END_TRUNC_BP) and (max(0, fr_len - fr["cons_end"]) / fr_len >= R2_LTR3_MIN_END_TRUNC_FRAC)
                else:
                    fr_tr3 = (max(0, fr["cons_start"] - 1) >= R2_LTR5_MIN_START_BP) and (max(0, fr["cons_start"] - 1) / fr_len >= R2_LTR5_MIN_START_FRAC)
                if not fr_tr3:
                    continue
                opp_tested += 1
                res_o = eval_r2_flanks(fasta, c, fl["start"], fr["end"], fl["strand"], shift_bp=0)
                if res_o is not None:
                    if res_o["has_polya"]:
                        opp_pa += 1
                    if res_o["has_both"]:
                        opp_both += 1
                break  # 1-to-1 per left truncated LTR

    # Cross-check E1-broken HERV-W primate-empty-site elements (logs/v08_feas/e1_lost_joins.tsv)
    df_e1 = pd.read_csv(os.path.join(V05_DIR, "logs/v08_feas/e1_lost_joins.tsv"), sep="\t", low_memory=False)
    e1_hervw_prim = df_e1[
        (df_e1["mode"] == "e1_xfit")
        & (df_e1["effect"] == "broken_lost_complete")
        & (df_e1["has_primate_empty_site"] == True)
        & (df_e1["families"].str.contains("HERV17|LTR17", na=False))
    ].copy()

    r2_el_ids = {r["element_id"] for r in r2_rows}
    e1_hervw_details = []
    for r in e1_hervw_prim.itertuples(index=False):
        eid = str(r.v071_element_id)
        e_obj = next((x for x in base_elems_by_c[r.chrom] if x["element_id"] == eid), None)
        l5_tr = l3_tr = False
        l5_bp = l3_bp = 0
        obs_e1 = None
        if e_obj is not None:
            l5 = [fk_map[k] for k, rl in zip(e_obj["fkeys"], e_obj["roles"]) if rl == "5LTR" and k in fk_map]
            l3 = [fk_map[k] for k, rl in zip(e_obj["fkeys"], e_obj["roles"]) if rl == "3LTR" and k in fk_map]
            if l5:
                l5_bp = max(0, int(l5[0]["cons_start"]) - 1)
                l5_tr = (l5_bp >= R2_LTR5_MIN_START_BP) and (l5_bp / max(1, int(l5[0]["frame_model_len"])) >= R2_LTR5_MIN_START_FRAC)
            if l3:
                l3_bp = max(0, int(l3[-1]["frame_model_len"]) - int(l3[-1]["cons_end"]))
                l3_tr = (l3_bp >= R2_LTR3_MIN_END_TRUNC_BP) and (l3_bp / max(1, int(l3[-1]["frame_model_len"])) >= R2_LTR3_MIN_END_TRUNC_FRAC)
            obs_e1 = eval_r2_flanks(fasta, r.chrom, int(r.start), int(r.end), e_obj["strand"], shift_bp=0)
        e1_hervw_details.append({
            "element_id": eid,
            "igv": str(r.igv_coords_2kb),
            "families": str(r.families),
            "ltr_ident": float(r.ltr_ident) if pd.notna(r.ltr_ident) else None,
            "l5_start_trunc_bp": l5_bp, "ltr5_trunc": l5_tr,
            "l3_end_trunc_bp": l3_bp, "ltr3_trunc": l3_tr,
            "has_polya": bool(obs_e1 and obs_e1["has_polya"]),
            "has_l1_tsd": bool(obs_e1 and obs_e1["has_tsd"]),
            "tsd_k": obs_e1["tsd_k"] if obs_e1 else 0,
            "tsd_motif": obs_e1["tsd_motif"] if obs_e1 else "",
            "is_full_r2_candidate": eid in r2_el_ids,
        })

    fasta.close()

    # Combined R2 totals (complete_both + partial_int_3ltr, and complete_both alone)
    c_comp = stats_by_cat["complete_both_ltr_trunc"]
    c_p3 = stats_by_cat["partial_int_3ltr_trunc"]
    tot_comp_plus_p3 = c_comp["obs_polya_and_tsd"] + c_p3["obs_polya_and_tsd"]
    tot_sh_comp_plus_p3 = c_comp["shift12_mean_both"] + c_p3["shift12_mean_both"]
    tot_fdr_comp_p3 = min(1.0, tot_sh_comp_plus_p3 / tot_comp_plus_p3) if tot_comp_plus_p3 > 0 else 1.0

    # Pre-registered discard criterion: >= 50 loci at FDR < 5% against shifted flanks
    pass_complete_only = (c_comp["obs_polya_and_tsd"] >= 50) and (c_comp["fdr_vs_shift_est"] < 0.05)
    pass_complete_plus_p3 = (tot_comp_plus_p3 >= 50) and (tot_fdr_comp_p3 < 0.05)

    ovn.atomic_write_tsv(pd.DataFrame(r2_rows), os.path.join(out_dir, "r2_census.tsv"))
    r2_summary = {
        "chroms": chroms,
        "thresholds_fixed_before_counting": {
            "ltr5_min_start_bp": R2_LTR5_MIN_START_BP,
            "ltr5_min_start_frac": R2_LTR5_MIN_START_FRAC,
            "ltr3_min_end_trunc_bp": R2_LTR3_MIN_END_TRUNC_BP,
            "ltr3_min_end_trunc_frac": R2_LTR3_MIN_END_TRUNC_FRAC,
            "polya_search_bp": R2_POLYA_SEARCH_BP,
            "polya_min_A": R2_POLYA_MIN_A,
            "polya_min_frac": R2_POLYA_MIN_FRAC,
            "tsd_k_range": [R2_TSD_MIN_K, R2_TSD_MAX_K],
            "detector_uses_family_names": False,
        },
        "n_v071_elements_scanned": dict(n_scanned),
        "by_category": stats_by_cat,
        "combined_complete_plus_int3ltr": {
            "obs_both": int(tot_comp_plus_p3),
            "shift12_mean_both": round(tot_sh_comp_plus_p3, 3),
            "fdr_vs_shift_est": round(tot_fdr_comp_p3, 4),
            "n_hervw_post_hoc": int(c_comp["n_hervw_post_hoc"] + c_p3["n_hervw_post_hoc"]),
            "frac_hervw_post_hoc": round((c_comp["n_hervw_post_hoc"] + c_p3["n_hervw_post_hoc"]) / max(1, tot_comp_plus_p3), 4),
        },
        "opposite_strand_control": {
            "n_pairs_tested": int(opp_tested),
            "obs_polya": int(opp_pa),
            "obs_polya_and_tsd": int(opp_both),
            "rate_both": round(opp_both / max(1, opp_tested), 5),
            "complete_rate_both": round(c_comp["obs_polya_and_tsd"] / max(1, c_comp["n_struct_truncated"]), 5),
            "rate_enrich_complete_vs_opp": round(
                (c_comp["obs_polya_and_tsd"] / max(1, c_comp["n_struct_truncated"]))
                / max(1e-9, opp_both / max(1, opp_tested)),
                2,
            ) if opp_both > 0 else None,
        },
        "e1_broken_hervw_primate_empty_sites": {
            "n_e1_broken_hervw_primate_empty": len(e1_hervw_details),
            "n_matching_full_r2": sum(1 for x in e1_hervw_details if x["is_full_r2_candidate"]),
            "n_with_both_ltr_trunc": sum(1 for x in e1_hervw_details if x["ltr5_trunc"] and x["ltr3_trunc"]),
            "n_with_polya": sum(1 for x in e1_hervw_details if x["has_polya"]),
            "n_with_l1_tsd": sum(1 for x in e1_hervw_details if x["has_l1_tsd"]),
            "details": e1_hervw_details,
        },
        "discard_criterion": {
            "rule": ">= 50 loci at FDR < 5% vs shifted flanks (else metadata only)",
            "pass_complete_both_ltr_trunc": bool(pass_complete_only),
            "pass_complete_plus_int3ltr": bool(pass_complete_plus_p3),
        },
        "elapsed_s": round(time.time() - t0, 1),
    }
    ovn.atomic_write_json(r2_summary, os.path.join(out_dir, "r2_summary.json"))
    print(f"[Part B R2] Done in {time.time() - t0:.1f}s -> logs/v08_f1_design/r2_summary.json", flush=True)
    return r2_summary


def main():
    ovn.set_single_thread_blas()
    wd = ovn.make_v08_ovn_watchdog()
    wd.check_and_wait("v08_f1_dryrun_r2", requested_workers=1, est_mem_per_worker_gib=2.5)
    run_part_a()
    run_part_b()


if __name__ == "__main__":
    main()
