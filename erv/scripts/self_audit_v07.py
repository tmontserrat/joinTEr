#!/usr/bin/env python3
"""
HERVarium v0.7 Self-Audit, Per-Term Demotion Helper, B2 Alternatives, and QA Module.

Ported from poc_reconstruction/v06_quick_audits/scripts/:
  - common.py, run_a1_a2.py, run_a3_a4.py, run_a5.py, run_a6.py, run_a7.py, run_b_passes.py
  - Source repo state: neon_v05 git tag v0.6 (commit 172c5a2) + v06_quick_audits (2026-11-26)

Provides:
  1. Startup input contract check & optional `.align` layer stripping (--no-align-evidence).
  2. QA-only consensus-region-effect index per 100 bp window (from `.out` divergence, never a scoring term).
  3. A2 score-bin & per-term opposite-strand FDR audit + per-run flagged cell discovery
     (and fixed-v0.6 audit list comparison for reporting).
  4. B2 HERVd-style alternatives generator (short-flank near-misses + complementary-LTR exact-break pairs;
     never alters primary calls).
  5. Automated end-of-run self-audit written to `<out_dir>/self_audit/`:
       - a2_score_bin_fdr.tsv
       - a2_per_term_fdr.tsv
       - a3_tsd_null_by_k.tsv & a3_tsd_null_by_gc.tsv
       - a4_ltr_concordance.tsv
       - a5_hotspot_by_model.tsv
       - run_status.tsv & run_status.json (PASS / DEGRADED / UNCALIBRATED)
"""

import bisect
import collections
import concurrent.futures
import json
import math
import os
import random
import time
import numpy as np
import pandas as pd
from scipy.stats import beta as beta_dist

from scoring import compute_peeled_insertions, evaluate_seam
from seq_utils import IndexedFasta, LTRIdentityScorer, check_erv_tsd, check_ltr_self_tsd, check_non_erv_tsd, revcomp
from watchdog import atomic_write_json, atomic_write_tsv, run_bounded_pool, set_single_thread_blas

SOURCE_PROVENANCE = {
    "ported_from": "poc_reconstruction/v06_quick_audits/scripts/{common,run_a1_a2,run_a3_a4,run_a5,run_a6,run_a7,run_b_passes}.py",
    "base_engine_commit": "172c5a2 (tag: v0.6)",
    "port_date": "2026-11-26",
}

REQUIRED_ERV_FIELDS = (
    "fkey", "rm_row", "piece", "chrom", "start", "end", "strand",
    "rm_name", "rm_class", "eff_class", "is_non_erv", "rm_id",
    "div", "sw_score", "part", "frame_model", "frame_model_len",
    "cons_start", "cons_end",
)

OPTIONAL_ALIGN_DEFAULTS = {
    "subfamily": None,  # defaults to frame_model
    "ambiguous_model": False,
    "unexplained_frame": False,
    "frame_fallback": False,
    "competition_relabel": False,
    "relabel_host_bits": 0.0,
    "relabel_own_bits": 0.0,
    "align_donor_model": "",
    "align_donor_eq_frame": None,
    "align_compatible_models": [],
    "v11_element_id": "",
}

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

# Fixed v0.6 audit flagged cell lists (for side-by-side reporting in v0.7)
FIXED_V06_FLAGGED_HUMAN = {
    ("LTR-int", "S_del"),
    ("LTR-int", "S_extra"),
    ("LTR_LTR", "S_extra"),
    ("int_int", "S_extra"),
    ("LTR-int", "S_peel"),
    ("int_int", "prior_cross_compat"),
    ("LTR_LTR", "prior_cross_compat"),
    ("LTR_LTR", "S_family"),
    ("LTR-int", "S_family"),
}
FIXED_V06_FLAGGED_MOUSE = FIXED_V06_FLAGGED_HUMAN | {
    ("LTR_LTR", "prior_single_cons"),
}

# Terms eligible for per-term T3->T4 demotion (excludes universal baseline S_base/S_chance and redundant peel decompositions)
DEMOTION_SCORE_TERMS = ("S_age", "S_family", "S_peel", "S_del", "S_extra", "S_restart", "S_self_tsd")
DEMOTION_RULE_TERMS = (
    "n_skip_any_gt0",
    "n_skip_int_gt0",
    "self_tsd_veto",
    "prior_compat_lo_lt3",
    "prior_single_cons",
    "prior_single_cons_partner",
    "prior_cross_compat",
    "prior_dom_order",
    "prior_exact_junc",
    "prior_nonsib_fallback",
    "prior_recur_del",
    "prior_recur_ins_h4",
    "prior_h3_promiscuous",
)

ALL_A2_SCORE_TERMS = [
    ("S_base", "score_term"),
    ("S_chance", "score_term"),
    ("S_age", "score_term"),
    ("S_family", "score_term"),
    ("S_peel", "score_term"),
    ("S_peel_excision", "score_term_decomp"),
    ("S_skip", "score_term_decomp"),
    ("S_del", "score_term"),
    ("S_extra", "score_term"),
    ("S_restart", "score_term"),
    ("S_self_tsd", "score_term"),
]

ALL_A2_RULE_TERMS = [
    ("n_skip_any_gt0", "skip_rule", lambda d: d["n_skip_any"] > 0),
    ("n_skip_int_gt0", "skip_rule", lambda d: d["n_skip_int"] > 0),
    ("ltr_wear_gt40", "wear_cap", lambda d: d["ltr_wear_gt40"]),
    ("ltr_wear_gt25", "wear_cap", lambda d: d["ltr_wear_gt25"]),
    ("peel_solo_wear_gt40", "wear_cap_P3", lambda d: d["peel_solo_wear_gt40"]),
    ("self_tsd_veto", "own_tsd_rule", lambda d: d["self_tsd_veto"]),
    ("prior_compat_lo_lt3", "prior", lambda d: d["prior_compat_lo_lt3"]),
    ("prior_compat_lo_ge3", "prior", lambda d: d["prior_compat_lo_ge3"]),
    ("prior_single_cons", "prior", lambda d: d["prior_single_cons"]),
    ("prior_single_cons_partner", "prior", lambda d: d["prior_single_cons_partner"]),
    ("prior_cross_compat", "prior", lambda d: d["prior_cross_compat"]),
    ("prior_dom_order", "prior", lambda d: d["prior_dom_order"]),
    ("prior_exact_junc", "prior", lambda d: d["prior_exact_junc"]),
    ("prior_nonsib_fallback", "prior", lambda d: d["prior_nonsib_fallback"]),
    ("prior_recur_del", "prior", lambda d: d["prior_recur_del"]),
    ("prior_recur_ins_h4", "prior", lambda d: d["prior_recur_ins_h4"]),
    ("prior_h3_promiscuous", "prior", lambda d: d["prior_h3_promiscuous"]),
]

SHIFTS = (-500, -350, -200, 200, 350, 500)
GC_BINS = [
    (0.0, 0.35, "<35%"),
    (0.35, 0.40, "35-40%"),
    (0.40, 0.45, "40-45%"),
    (0.45, 0.50, "45-50%"),
    (0.50, 0.55, "50-55%"),
    (0.55, 1.01, ">=55%"),
]


def score_bin_label(val):
    for lo, hi, lbl in SCORE_BINS:
        if lo <= val < hi:
            return lbl
    return SCORE_BINS[-1][2]


def clopper_pearson_ci(k, n, alpha=0.05):
    if n <= 0:
        return (float("nan"), float("nan"))
    k = max(0.0, min(float(k), float(n)))
    lo = 0.0 if k <= 0.0 else float(beta_dist.ppf(alpha / 2.0, k, n - k + 1.0))
    hi = 1.0 if k >= n else float(beta_dist.ppf(1.0 - alpha / 2.0, k + 1.0, n - k))
    return (round(lo, 6), round(hi, 6))


def poisson_ratio_ci(k, m, alpha=0.05):
    if m <= 0:
        return (float("nan"), float("nan"))
    if k == 0:
        p_hi = float(beta_dist.ppf(1.0 - alpha / 2.0, 1, m))
        return (0.0, round(p_hi / max(1e-12, 1.0 - p_hi), 6))
    p_lo = float(beta_dist.ppf(alpha / 2.0, k, m + 1))
    p_hi = float(beta_dist.ppf(1.0 - alpha / 2.0, k + 1, m))
    r_lo = p_lo / max(1e-12, 1.0 - p_lo)
    r_hi = p_hi / max(1e-12, 1.0 - p_hi)
    return (round(r_lo, 6), round(r_hi, 6))


def opp_same_metrics(n_opp, n_same):
    """Exact Poisson-ratio upper 95% FDR bound (matching evaluate.fdr_stats) + Clopper-Pearson & Poisson-ratio 95% CIs."""
    n_opp = int(n_opp)
    n_same = int(n_same)
    if n_same <= 0:
        return {
            "n_opp": n_opp, "n_same": 0,
            "raw_ratio": float("nan") if n_opp == 0 else float("inf"),
            "fdr_est": float("nan") if n_opp == 0 else 1.0,
            "fdr_u95": float("nan") if n_opp == 0 else 1.0,
            "cp_lo95": float("nan"), "cp_hi95": float("nan"),
            "pr_lo95": float("nan"), "pr_hi95": float("nan"),
        }
    raw_r = n_opp / n_same
    fdr_est = min(1.0, raw_r)
    p95 = float(beta_dist.ppf(0.95, n_opp + 1, n_same))
    fdr_u95 = min(1.0, p95 / max(1e-12, 1.0 - p95))
    cp_lo, cp_hi = clopper_pearson_ci(min(n_opp, n_same), n_same)
    pr_lo, pr_hi = poisson_ratio_ci(n_opp, n_same)
    return {
        "n_opp": n_opp, "n_same": n_same,
        "raw_ratio": round(raw_r, 6),
        "fdr_est": round(fdr_est, 4),
        "fdr_u95": round(fdr_u95, 4),
        "cp_lo95": cp_lo, "cp_hi95": cp_hi,
        "pr_lo95": pr_lo, "pr_hi95": pr_hi,
    }


# ==============================================================================
# 1. STARTUP INPUT CONTRACT CHECK & --no-align-evidence LAYER STRIPPING
# ==============================================================================
def validate_and_prepare_inputs(erv_by_chrom, ev, target_chroms, no_align_evidence=False):
    """
    Validate required RepeatMasker .out / rmsk fields on every fragment in target_chroms,
    optionally strip .align-derived fields identically to the mouse adapter (--no-align-evidence),
    and return (prepared_erv_by_chrom, contract_report_dict).
    """
    n_checked = 0
    n_align_donor = 0
    n_align_eq_set = 0
    n_align_eq_false = 0
    n_align_compat = 0
    n_comp_relabel = 0
    n_non_erv = 0

    out_erv = {}
    for c in target_chroms:
        flist = erv_by_chrom.get(c, [])
        new_fl = []
        for idx, f in enumerate(flist):
            n_checked += 1
            for req in REQUIRED_ERV_FIELDS:
                if req not in f or f[req] is None:
                    raise ValueError(f"Input contract violation on {c}[{idx}] ({f.get('fkey', '?')}): missing required field '{req}'")
            if f["start"] < 1 or f["start"] > f["end"]:
                raise ValueError(f"Input contract violation on {c}[{idx}] ({f['fkey']}): invalid coords {f['start']}..{f['end']}")
            if f["strand"] not in ("+", "-"):
                raise ValueError(f"Input contract violation on {c}[{idx}] ({f['fkey']}): invalid strand {f['strand']!r}")
            if (not f["is_non_erv"]) and f["part"] not in ("LTR", "internal"):
                raise ValueError(f"Input contract violation on {c}[{idx}] ({f['fkey']}): invalid part {f['part']!r}")
            if f["frame_model_len"] < 1:
                raise ValueError(f"Input contract violation on {c}[{idx}] ({f['fkey']}): invalid frame_model_len {f['frame_model_len']}")

            if no_align_evidence:
                nf = dict(f)
                nf["subfamily"] = nf["frame_model"]
                nf["ambiguous_model"] = False
                nf["unexplained_frame"] = False
                nf["frame_fallback"] = False
                nf["competition_relabel"] = False
                nf["relabel_host_bits"] = 0.0
                nf["relabel_own_bits"] = 0.0
                nf["align_donor_model"] = ""
                nf["align_donor_eq_frame"] = None
                nf["align_compatible_models"] = []
                nf["v11_element_id"] = ""
            else:
                nf = f
                # Fill missing optional keys cleanly without mutating required ones
                if any(k not in nf for k in OPTIONAL_ALIGN_DEFAULTS):
                    nf = dict(f)
                    for k, dv in OPTIONAL_ALIGN_DEFAULTS.items():
                        if k not in nf:
                            nf[k] = nf["frame_model"] if k == "subfamily" else (list(dv) if isinstance(dv, list) else dv)

            if nf.get("is_non_erv"):
                n_non_erv += 1
            if nf.get("align_donor_model"):
                n_align_donor += 1
            if nf.get("align_donor_eq_frame") is not None:
                n_align_eq_set += 1
                if nf.get("align_donor_eq_frame") is False:
                    n_align_eq_false += 1
            if nf.get("align_compatible_models"):
                n_align_compat += 1
            if nf.get("competition_relabel"):
                n_comp_relabel += 1
            new_fl.append(nf)
        out_erv[c] = new_fl

    # Preserve non-target chroms untouched if callers inspect full erv_by_chrom (e.g. fam_counts)
    for c, fl in erv_by_chrom.items():
        if c not in out_erv:
            out_erv[c] = fl

    opt_layers = {
        "align_donor_model": n_align_donor > 0,
        "align_donor_eq_frame": n_align_eq_set > 0,
        "align_compatible_models": n_align_compat > 0,
        "competition_relabel": n_comp_relabel > 0,
        "x2_calls": any(len(ev.get("x2_by_chrom", {}).get(c, ())) > 0 for c in target_chroms),
        "cons_seqs": bool(ev.get("cons_seqs")),
        "frag_domains": bool(ev.get("frag_domains")),
        "ins_key_cons": bool(ev.get("ins_key_cons")),
    }
    has_any_align = any(opt_layers[k] for k in ("align_donor_model", "align_donor_eq_frame", "align_compatible_models", "competition_relabel"))
    report = {
        "contract_status": "OK",
        "no_align_evidence_flag": bool(no_align_evidence),
        "align_layer_present": has_any_align,
        "n_target_chroms": len(target_chroms),
        "n_fragments_checked": n_checked,
        "n_non_erv_input": n_non_erv,
        "optional_counts": {
            "align_donor_model": n_align_donor,
            "align_donor_eq_frame_set": n_align_eq_set,
            "align_donor_eq_frame_false": n_align_eq_false,
            "align_compatible_models": n_align_compat,
            "competition_relabel": n_comp_relabel,
        },
        "optional_layers_present": opt_layers,
        "present_layers_csv": ",".join(sorted(k for k, v in opt_layers.items() if v)) or "none",
    }
    return out_erv, report


# ==============================================================================
# 2. QA-ONLY CONSENSUS REGION EFFECT INDEX (FROM .out DIVERGENCE; NEVER SCORING)
# ==============================================================================
def build_cons_region_effect_windows(erv_by_chrom, target_chroms, params):
    """
    Compute per-100bp consensus window median .out divergence per frame_model across target_chroms.
    Flags windows where window_median >= model_median + excess_pp (default 5.0 pp) for models
    with >= min_wins qualifying windows (each >= min_frags fragments overlapping >= 40 bp of the window).
    Purely descriptive QA; NEVER enters any scoring term.
    """
    win_bp = int(params.get("v07_cons_reg_win_bp", 100))
    min_frags = int(params.get("v07_cons_reg_min_frags", 30))
    min_wins = int(params.get("v07_cons_reg_min_wins", 5))
    excess_pp = float(params.get("v07_cons_reg_excess_pp", 5.0))

    win_divs = collections.defaultdict(list)
    for c in target_chroms:
        for f in erv_by_chrom.get(c, ()):
            if f["is_non_erv"]:
                continue
            mod = f["frame_model"]
            cs, ce = int(f["cons_start"]), int(f["cons_end"])
            if ce < cs:
                cs, ce = ce, cs
            div = float(f["div"])
            w0 = (cs - 1) // win_bp
            w1 = (ce - 1) // win_bp
            for w in range(w0, w1 + 1):
                ws = w * win_bp + 1
                we = (w + 1) * win_bp
                ov = min(ce, we) - max(cs, ws) + 1
                if ov >= 40:
                    win_divs[(mod, w)].append(div)

    by_model = collections.defaultdict(list)
    for (mod, w), vals in win_divs.items():
        if len(vals) >= min_frags:
            by_model[mod].append((w, float(np.median(vals))))

    flagged_windows = set()
    flagged_models = {}
    for mod, wlist in by_model.items():
        if len(wlist) < min_wins:
            continue
        med_m = float(np.median([v for _, v in wlist]))
        bad_w = [w for w, v in wlist if (v - med_m) >= excess_pp]
        if bad_w:
            flagged_models[mod] = {
                "model_median_div": round(med_m, 3),
                "n_qual_wins": len(wlist),
                "n_flagged_wins": len(bad_w),
                "max_excess_pp": round(max(v - med_m for _, v in wlist), 3),
            }
            for w in bad_w:
                flagged_windows.add((mod, w))
    return flagged_windows, flagged_models


def compute_element_qa_flags(frags, flagged_windows, win_bp=100):
    """Return (member_div_range, cons_region_effect_flag) for one element."""
    if not frags:
        return 0.0, False
    divs = [float(f["div"]) for f in frags]
    div_range = round(max(divs) - min(divs), 3) if len(divs) >= 2 else 0.0
    reg_flag = False
    if flagged_windows:
        for f in frags:
            if f["is_non_erv"]:
                continue
            mod = f["frame_model"]
            cs, ce = int(f["cons_start"]), int(f["cons_end"])
            if ce < cs:
                cs, ce = ce, cs
            w0 = (cs - 1) // win_bp
            w1 = (ce - 1) // win_bp
            for w in range(w0, w1 + 1):
                if (mod, w) in flagged_windows:
                    ws = w * win_bp + 1
                    we = (w + 1) * win_bp
                    if (min(ce, we) - max(cs, ws) + 1) >= 40:
                        reg_flag = True
                        break
            if reg_flag:
                break
    return div_range, reg_flag


# ==============================================================================
# 3. A2 PER-TERM OPPOSITE-STRAND FDR & PER-RUN FLAGGED CELLS
# ==============================================================================
def _frag_outer_wear(f):
    if f["part"] != "LTR":
        return 0
    return max(max(0, f["cons_start"] - 1), max(0, f["frame_model_len"] - f["cons_end"]))


def extract_seam_features(sm, fa, fb, n_skip_any, n_skip_int, peeled_solo_wear_map, params):
    score = float(sm["score"])
    sgrp = "LTR-int" if sm["seam_type"] in ("5LTR_int", "int_3LTR") else sm["seam_type"]
    la = fa["end"] - fa["start"] + 1
    lb = fb["end"] - fb["start"] + 1
    min_flank = min(la, lb)

    s_peel = float(sm["S_peel"])
    s_skip = round(-float(params.get("w_skip_unpeeled_int", 3.0)) * n_skip_int, 3)
    s_peel_excision = round(s_peel - s_skip, 3)

    d_tot = int(sm["D_total"])
    s_del = float(sm["S_del"])
    recur_del_fired = False
    if d_tot > params["d_free_jitter"]:
        undisc = -(params["w_del_open"] + params["w_del_log_kb"] * math.log(1.0 + d_tot / 500.0))
        if s_del > undisc + 0.05:
            recur_del_fired = True

    fc = str(sm.get("fam_compat", "") or "")
    ssrc = str(sm.get("support_sources", "") or "")
    psrc = str(sm.get("peel_sources", "") or "")

    ltr_wear = 0
    if fa["part"] == "LTR":
        ltr_wear = max(ltr_wear, _frag_outer_wear(fa))
    if fb["part"] == "LTR":
        ltr_wear = max(ltr_wear, _frag_outer_wear(fb))

    peel_solo_gt40 = False
    if psrc and peeled_solo_wear_map:
        for tok in psrc.split(";"):
            if tok.startswith("ERV:"):
                eid = tok[4:].split("(", 1)[0]
                if peeled_solo_wear_map.get(eid, 0) > 40:
                    peel_solo_gt40 = True
                    break

    compat_lo_val = None
    if fc.startswith("compat_lo(") and fc.endswith(")"):
        try:
            compat_lo_val = float(fc[len("compat_lo("):-1])
        except ValueError:
            compat_lo_val = None

    return {
        "seam_type": sm["seam_type"],
        "seam_grp": sgrp,
        "score": score,
        "score_bin": score_bin_label(score),
        "min_flank_bp": min_flank,
        "has_peeled_erv": int(sm["I_erv"]) > 0,
        "I_erv": int(sm["I_erv"]),
        "I_nonerv": int(sm["I_nonerv"]),
        "S_base": float(sm["S_base"]),
        "S_chance": float(sm["S_chance"]),
        "S_age": float(sm["S_age"]),
        "S_family": float(sm["S_family"]),
        "S_peel": s_peel,
        "S_peel_excision": s_peel_excision,
        "S_skip": s_skip,
        "S_del": s_del,
        "S_extra": float(sm["S_extra"]),
        "S_restart": float(sm["S_restart"]),
        "S_self_tsd": float(sm.get("S_self_tsd", 0.0)),
        "self_tsd_veto": bool(sm.get("self_tsd_veto", False)),
        "n_skip_any": n_skip_any,
        "n_skip_int": n_skip_int,
        "ltr_wear_gt40": ltr_wear > 40,
        "ltr_wear_gt25": ltr_wear > 25,
        "peel_solo_wear_gt40": peel_solo_gt40,
        "prior_compat_lo_lt3": (compat_lo_val is not None and compat_lo_val < 3.0),
        "prior_compat_lo_ge3": (compat_lo_val is not None and compat_lo_val >= 3.0),
        "prior_single_cons": fc.startswith("single_cons("),
        "prior_single_cons_partner": fc.startswith("single_cons_partner("),
        "prior_cross_compat": fc.startswith("cross_compat("),
        "prior_dom_order": fc.startswith("dom_order("),
        "prior_exact_junc": fc.startswith("exact_junc("),
        "prior_nonsib_fallback": (fc == "nonsib_fallback"),
        "prior_recur_del": recur_del_fired,
        "prior_recur_ins_h4": ("recur_ins" in ssrc or "recur_cross_ins" in ssrc or "h4b_recentre" in ssrc or fc.startswith("cross_hom(")),
        "prior_h3_promiscuous": ("h3_promiscuous" in ssrc),
    }


def _eval_opp_chrom(args):
    set_single_thread_blas()
    (
        chrom, frags, ne_list, pe_spans, peeled_fkeys, peeled_solo_wear_map,
        ev_lite, params, fam_counts, chrom_len, genome_len, fasta_path,
    ) = args
    fasta = IndexedFasta(fasta_path)
    ne_starts = [x[0] for x in ne_list]
    pe_starts = [x[0] for x in pe_spans]

    pos_by_ms = collections.defaultdict(list)
    for f in frags:
        if not f["is_non_erv"]:
            pos_by_ms[(f["frame_model"], f["strand"])].append(f["start"])
    for k in pos_by_ms:
        pos_by_ms[k].sort()

    ev_local = dict(ev_lite)
    frags_local = [dict(f) for f in frags]
    if ev_local.get("cons_seqs") and not params.get("disable_h4_cross_homology", False):
        from learn_h4_cross_homology import compute_alt_frames
        from scoring import _get_cons_aligner
        af_map = compute_alt_frames([chrom], {chrom: frags_local}, _get_cons_aligner(ev_local), fasta)
        for f in frags_local:
            if f["fkey"] in af_map:
                f["alt_frame"] = af_map[f["fkey"]]
    if ev_local.get("ins_key_cons") and not params.get("disable_f2_hom_key_apply", False):
        from learn_h2b_homology import verify_ins_key_homology
        ev_local["hom_verified_seams"] = verify_ins_key_homology(chrom, frags_local, ne_list, ev_local, fasta)

    max_raw = params["max_raw_span_cluster"]
    max_skip = params["dp_max_skip"]
    self_tsd_cache = {}
    p1_on = bool(params.get("enable_v06_peel_skip_and_cost", False))

    edges_sym = []
    n = len(frags_local)
    for i in range(n):
        fl = frags_local[i]
        if fl["is_non_erv"]:
            continue
        unpeeled_between = []
        for j in range(i + 1, n):
            fr = frags_local[j]
            if fr["start"] - fl["end"] - 1 > max_raw:
                break
            if fr["strand"] == fl["strand"]:
                if fr["fkey"] not in peeled_fkeys:
                    unpeeled_between.append(fr)
                if len(unpeeled_between) > max_skip:
                    break
                continue
            if fr["is_non_erv"] or fr["eff_class"] != fl["eff_class"]:
                continue

            fr_flip = dict(fr)
            fr_flip["strand"] = fl["strand"]
            fa, fb = (fl, fr_flip) if fl["strand"] == "+" else (fr_flip, fl)

            sk = tuple(unpeeled_between)
            sm = evaluate_seam(
                fa, fb, ev_local, params, ne_starts, ne_list,
                pe_starts, pe_spans, pos_by_ms, fam_counts,
                chrom_len, genome_len, skipped_frags=sk,
                fasta=fasta, chrom=chrom, te_tsd_fn=check_non_erv_tsd,
                self_tsd_cache=self_tsd_cache, self_tsd_fn=check_ltr_self_tsd,
            )
            if sm is not None and sm["score"] > 0.0:
                gs, ge = fl["end"] + 1, fr["start"] - 1
                pe_in = [(es, ee) for es, ee, *_ in pe_spans if es >= gs - 2 and ee <= ge + 2]
                n_sk_any = 0
                n_sk_int = 0
                for sf in sk:
                    if sf["end"] >= gs and sf["start"] <= ge:
                        if p1_on and any(es - 2 <= sf["start"] and sf["end"] <= ee + 2 for es, ee in pe_in):
                            continue
                        n_sk_any += 1
                        if sf["part"] == "internal" and sf["eff_class"] == fa["eff_class"]:
                            n_sk_int += 1
                feat = extract_seam_features(sm, fa, fb, n_sk_any, n_sk_int, peeled_solo_wear_map, params)
                feat["fa_key"] = fa["fkey"]
                feat["fb_key"] = fb["fkey"]
                feat["chrom"] = chrom
                edges_sym.append(feat)

    edges_sym.sort(key=lambda x: -x["score"])
    used_out, used_in = set(), set()
    matched_sym = []
    for e in edges_sym:
        if e["fa_key"] not in used_out and e["fb_key"] not in used_in:
            used_out.add(e["fa_key"])
            used_in.add(e["fb_key"])
            matched_sym.append(e)

    fasta.close()
    return chrom, matched_sym


def compute_a2_per_run(
    target_chroms, all_elems, ev_rows, rel_rows,
    erv_by_chrom, non_erv_by_chrom, ev, ev_lite, params,
    fam_counts, genome_len, fasta_path, workers=2, watchdog=None,
):
    """
    Compute exact per-run A2 score-bin and per-term opposite-strand FDR tables.
    Returns dict with:
      - df_bins, df_terms
      - healthy_bins: set of (seam_grp, score_bin)
      - flagged_cells: dict[(seam_grp, term)] -> {fdr_est, fdr_u95, n_opp, n_same}
      - same_feat_by_pair: dict[(chrom, fa_key, fb_key)] -> feat dict
    """
    t0 = time.time()
    chroms_str = ",".join(target_chroms)
    mat_frac = float(params.get("v07_demote_material_frac", 0.25))
    min_same = int(params.get("v07_demote_min_same", 15))
    u95_thresh = float(params.get("v07_demote_fdr_u95_thresh", 0.05))

    fk_meta = {f["fkey"]: f for c in target_chroms for f in erv_by_chrom.get(c, ())}

    # Identify peeled / nested_in elements directly from in-memory elements & relations
    peeled_ids = {r["element_id_a"] for r in rel_rows if r["relation"] == "nested_in"}
    el_by_eid = {e["element_id"]: e for e in all_elems if e.get("element_id")}
    peeled_by_chrom = collections.defaultdict(list)
    peeled_fkeys_by_chrom = collections.defaultdict(set)
    peeled_solo_wear_map = {}

    for eid in peeled_ids:
        e = el_by_eid.get(eid)
        if e is None:
            continue
        sup = "tsd" if e["tier"] == "T1" else ("complete" if e["structure"] in ("5LTR-int-3LTR", "solo_LTR") else "weak")
        peeled_by_chrom[e["chrom"]].append((int(e["start"]), int(e["end"]), 15.0, sup, eid))
        for f in e["frags"]:
            peeled_fkeys_by_chrom[e["chrom"]].add(f["fkey"])
        if e["structure"] == "solo_LTR" and e["frags"]:
            first, last = e["frags"][0], e["frags"][-1]
            w5 = max(0, first["cons_start"] - 1) if first["part"] == "LTR" else 9999
            w3 = max(0, last["frame_model_len"] - last["cons_end"]) if last["part"] == "LTR" else 9999
            peeled_solo_wear_map[eid] = max(w5, w3)
    for c in peeled_by_chrom:
        peeled_by_chrom[c].sort(key=lambda x: (x[0], x[1]))

    unpeeled_by_cs = collections.defaultdict(list)
    unpeeled_starts_cs = {}
    for c in target_chroms:
        pfks = peeled_fkeys_by_chrom[c]
        for f in erv_by_chrom.get(c, ()):
            if f["fkey"] not in pfks:
                unpeeled_by_cs[(c, f["strand"])].append(f)
    for k, lst in unpeeled_by_cs.items():
        lst.sort(key=lambda x: (x["start"], x["end"]))
        unpeeled_starts_cs[k] = [x["start"] for x in lst]

    p1_on = bool(params.get("enable_v06_peel_skip_and_cost", False))
    same_feats = []
    same_feat_by_pair = {}
    for r in ev_rows:
        if r["decision"] != "joined" or float(r["score"]) <= 0.0:
            continue
        fa = fk_meta.get(r["fragment_a"])
        fb = fk_meta.get(r["fragment_b"])
        if fa is None or fb is None:
            continue
        c = r["chrom"]
        gs = min(fa["end"], fb["end"]) + 1
        ge = max(fa["start"], fb["start"]) - 1
        n_sk_any = 0
        n_sk_int = 0
        if ge >= gs and r["fragment_a"] not in peeled_fkeys_by_chrom[c] and r["fragment_b"] not in peeled_fkeys_by_chrom[c]:
            ulst = unpeeled_by_cs.get((c, r["strand"]), [])
            usts = unpeeled_starts_cs.get((c, r["strand"]), [])
            lo = bisect.bisect_left(usts, gs - 20000)
            pe_in = [(es, ee) for es, ee, *_ in peeled_by_chrom.get(c, []) if es >= gs - 2 and ee <= ge + 2]
            for sf in ulst[lo:]:
                if sf["start"] > ge:
                    break
                if sf["fkey"] in (r["fragment_a"], r["fragment_b"]):
                    continue
                if sf["end"] >= gs and sf["start"] <= ge:
                    if p1_on and any(es - 2 <= sf["start"] and sf["end"] <= ee + 2 for es, ee in pe_in):
                        continue
                    n_sk_any += 1
                    if sf["part"] == "internal" and sf["eff_class"] == fa["eff_class"]:
                        n_sk_int += 1
        feat = extract_seam_features(r, fa, fb, n_sk_any, n_sk_int, peeled_solo_wear_map, params)
        feat["chrom"] = c
        feat["fa_key"] = r["fragment_a"]
        feat["fb_key"] = r["fragment_b"]
        same_feats.append(feat)
        same_feat_by_pair[(c, r["fragment_a"], r["fragment_b"])] = feat

    opp_tasks = [
        (
            c, erv_by_chrom.get(c, []), non_erv_by_chrom.get(c, []),
            peeled_by_chrom.get(c, []), peeled_fkeys_by_chrom.get(c, set()),
            peeled_solo_wear_map, ev_lite, params, fam_counts,
            ev["chrom_len"].get(c, 100_000_000), genome_len, fasta_path,
        )
        for c in target_chroms
    ]
    opp_feats = []
    # Sized from v0.7 peak (~2.5 GiB/worker + 25% margin = 3.1 GiB/worker) to keep MemAvailable >= 8 GiB at all times
    opp_results = run_bounded_pool(
        _eval_opp_chrom, opp_tasks, "self_audit_a2_opp",
        requested_workers=min(workers, 2) if len(opp_tasks) > 3 else workers,
        est_mem_per_worker_gib=3.1, watchdog=watchdog,
    )
    for _, ms in opp_results:
        opp_feats.extend(ms)

    df_s = pd.DataFrame(same_feats) if same_feats else pd.DataFrame(columns=["seam_grp", "score", "score_bin"])
    df_o = pd.DataFrame(opp_feats) if opp_feats else pd.DataFrame(columns=["seam_grp", "score", "score_bin"])

    bin_rows = []
    healthy_bins = set()
    bin_fdr_map = {}
    for sgrp in ("int_int", "LTR_LTR", "LTR-int"):
        s_g = df_s[df_s["seam_grp"] == sgrp] if len(df_s) else df_s
        o_g = df_o[df_o["seam_grp"] == sgrp] if len(df_o) else df_o
        for _, _, sb in SCORE_BINS:
            if sb == "<0":
                continue
            ns = int((s_g["score_bin"] == sb).sum()) if len(s_g) else 0
            no = int((o_g["score_bin"] == sb).sum()) if len(o_g) else 0
            if ns == 0 and no == 0:
                continue
            m = opp_same_metrics(no, ns)
            is_healthy = (ns > 0 and not math.isnan(m["fdr_est"]) and m["fdr_est"] < 0.05)
            if is_healthy:
                healthy_bins.add((sgrp, sb))
            bin_fdr_map[(sgrp, sb)] = m["fdr_est"]
            bin_rows.append({"chroms": chroms_str, "seam_grp": sgrp, "score_bin": sb, "bin_healthy_lt5pct": is_healthy, **m})
        m_all = opp_same_metrics(len(o_g), len(s_g))
        bin_rows.append({
            "chroms": chroms_str, "seam_grp": sgrp, "score_bin": "ALL_POS",
            "bin_healthy_lt5pct": (not math.isnan(m_all["fdr_est"]) and m_all["fdr_est"] < 0.05), **m_all,
        })

    if len(df_s):
        df_s["in_healthy_bin"] = [((g, b) in healthy_bins) for g, b in zip(df_s["seam_grp"], df_s["score_bin"])]
    else:
        df_s["in_healthy_bin"] = pd.Series(dtype=bool)
    if len(df_o):
        df_o["in_healthy_bin"] = [((g, b) in healthy_bins) for g, b in zip(df_o["seam_grp"], df_o["score_bin"])]
    else:
        df_o["in_healthy_bin"] = pd.Series(dtype=bool)

    uncal_on = bool(params.get("enable_v071_uncalibrated_cells", False))
    term_rows = []
    flagged_cells = {}
    uncalibrated_cells = {}
    demotion_eligible = set(DEMOTION_SCORE_TERMS) | set(DEMOTION_RULE_TERMS)

    def eval_term(term_name, term_cat, mask_s_all, mask_o_all):
        for scope, extra_s, extra_o in [
            ("all_pos", np.ones(len(df_s), dtype=bool), np.ones(len(df_o), dtype=bool)),
            ("healthy_bins_only", df_s["in_healthy_bin"].values.astype(bool), df_o["in_healthy_bin"].values.astype(bool)),
        ]:
            for sgrp in ("ALL", "int_int", "LTR_LTR", "LTR-int"):
                gs = np.ones(len(df_s), dtype=bool) if sgrp == "ALL" else (df_s["seam_grp"].values == sgrp)
                go = np.ones(len(df_o), dtype=bool) if sgrp == "ALL" else (df_o["seam_grp"].values == sgrp)
                ms = mask_s_all & extra_s & gs
                mo = mask_o_all & extra_o & go
                ns = int(ms.sum())
                no = int(mo.sum())
                if ns == 0 and no == 0:
                    continue
                m = opp_same_metrics(no, ns)
                if ns > 0:
                    sub_s = df_s[ms]
                    w_bin_fdr = float(np.mean([bin_fdr_map.get((g, b), float("nan")) for g, b in zip(sub_s["seam_grp"], sub_s["score_bin"])]))
                    max_bin_fdr = float(np.max([bin_fdr_map.get((g, b), 0.0) for g, b in zip(sub_s["seam_grp"], sub_s["score_bin"])]))
                else:
                    w_bin_fdr = float("nan")
                    max_bin_fdr = float("nan")
                u95_gt = (not math.isnan(m["fdr_u95"]) and m["fdr_u95"] > u95_thresh)
                pt_gt = (not math.isnan(m["fdr_est"]) and m["fdr_est"] > u95_thresh)
                hidden_flag = (scope == "healthy_bins_only" and u95_gt)
                hidden_kind = (
                    "HIDDEN_POINT_GT5PCT" if (hidden_flag and pt_gt)
                    else ("HIDDEN_U95_GT5PCT_LOW_N" if (hidden_flag and ns < 60)
                          else ("HIDDEN_U95_GT5PCT" if hidden_flag else ""))
                )
                is_elig_healthy = (scope == "healthy_bins_only" and sgrp != "ALL" and term_name in demotion_eligible)
                is_uncal_cell = (is_elig_healthy and 0 < ns < min_same)
                demote_flag = (hidden_flag and is_elig_healthy and ns >= min_same)
                if demote_flag:
                    flagged_cells[(sgrp, term_name)] = {
                        "seam_grp": sgrp,
                        "term": term_name,
                        "category": term_cat,
                        "n_opp": no,
                        "n_same": ns,
                        "fdr_est": m["fdr_est"],
                        "fdr_u95": m["fdr_u95"],
                    }
                elif is_uncal_cell:
                    uncalibrated_cells[(sgrp, term_name)] = {
                        "seam_grp": sgrp,
                        "term": term_name,
                        "category": term_cat,
                        "n_opp": no,
                        "n_same": ns,
                        "fdr_est": m["fdr_est"],
                        "fdr_u95": m["fdr_u95"],
                        "would_have_flagged_u95_gt5": bool(u95_gt),
                        "cell_status": "UNCALIBRATED",
                    }
                row_t = {
                    "chroms": chroms_str, "scope": scope, "seam_grp": sgrp,
                    "term": term_name, "category": term_cat,
                    "weighted_bin_fdr": round(w_bin_fdr, 4) if not math.isnan(w_bin_fdr) else float("nan"),
                    "max_bin_fdr": round(max_bin_fdr, 4) if not math.isnan(max_bin_fdr) else float("nan"),
                    "hidden_subpop_flag": hidden_flag,
                    "hidden_subpop_kind": hidden_kind,
                    "demotion_flagged": demote_flag,
                    **m,
                }
                if uncal_on:
                    row_t["cell_status"] = "FLAGGED" if demote_flag else ("UNCALIBRATED" if is_uncal_cell else "OK")
                term_rows.append(row_t)

    for col, cat in ALL_A2_SCORE_TERMS:
        ms = (df_s[col].abs().values > 1e-9) & (df_s[col].abs().values >= mat_frac * df_s["score"].values) if len(df_s) else np.zeros(0, dtype=bool)
        mo = (df_o[col].abs().values > 1e-9) & (df_o[col].abs().values >= mat_frac * df_o["score"].values) if len(df_o) else np.zeros(0, dtype=bool)
        eval_term(col, cat, ms, mo)
    for name, cat, fn in ALL_A2_RULE_TERMS:
        ms = fn(df_s).values.astype(bool) if len(df_s) else np.zeros(0, dtype=bool)
        mo = fn(df_o).values.astype(bool) if len(df_o) else np.zeros(0, dtype=bool)
        eval_term(name, cat, ms, mo)

    return {
        "df_bins": pd.DataFrame(bin_rows),
        "df_terms": pd.DataFrame(term_rows),
        "df_s": df_s,
        "df_o": df_o,
        "bin_fdr_map": bin_fdr_map,
        "healthy_bins": healthy_bins,
        "flagged_cells": flagged_cells,
        "uncalibrated_cells": uncalibrated_cells,
        "same_feat_by_pair": same_feat_by_pair,
        "runtime_s": round(time.time() - t0, 2),
        "n_same_pos": len(df_s),
        "n_opp_pos": len(df_o),
    }


def seam_matches_cell(feat, sgrp, term, healthy_bins, mat_frac=0.25):
    """Return (matched_bool, term_value) for a seam feature dict in healthy_bins."""
    if feat is None:
        return False, None
    if feat["seam_grp"] != sgrp:
        return False, None
    if (feat["seam_grp"], feat["score_bin"]) not in healthy_bins:
        return False, None
    if term in DEMOTION_SCORE_TERMS:
        val = float(feat.get(term, 0.0))
        if abs(val) > 1e-9 and abs(val) >= mat_frac * float(feat["score"]):
            return True, round(val, 4)
        return False, None
    if term == "n_skip_any_gt0":
        return (feat["n_skip_any"] > 0), int(feat["n_skip_any"])
    if term == "n_skip_int_gt0":
        return (feat["n_skip_int"] > 0), int(feat["n_skip_int"])
    val = bool(feat.get(term, False))
    return val, (1 if val else 0)


def apply_per_term_demotion(all_elems, a2_res, params):
    """
    Second pass after DP (tiers only, NEVER partitions):
    Demote T3 -> T4 for any element whose joined seam hits a per-run flagged cell
    inside healthy score bins. T1 and T2 are NEVER touched.
    Also evaluates (without applying) what the fixed v0.6 human/mouse audit lists would demote.
    Returns summary dict + list of newly demoted element records for alternatives emission.
    """
    healthy_bins = a2_res["healthy_bins"]
    flagged_cells = a2_res["flagged_cells"]
    same_feat_by_pair = a2_res["same_feat_by_pair"]
    mat_frac = float(params.get("v07_demote_material_frac", 0.25))

    # Order flagged cells by descending fdr_u95 then cell name for deterministic primary tag
    ordered_cells = sorted(flagged_cells.items(), key=lambda kv: (-kv[1]["fdr_u95"], kv[0][0], kv[0][1]))

    demoted_records = []
    by_cell_counts = collections.Counter()
    n_t3_demoted = 0
    n_t3_complete_demoted = 0

    # Counterfactual counts under fixed v0.6 lists (for reporting per brief §2.1 #1)
    cf_human_all = 0
    cf_human_complete = 0
    cf_mouse_all = 0
    cf_mouse_complete = 0

    for eobj in all_elems:
        if eobj["tier"] != "T3":
            continue
        seams = eobj.get("local_seams", [])
        if not seams:
            continue
        c = eobj["chrom"]

        # Check counterfactual fixed v0.6 lists first
        hit_cf_h = False
        hit_cf_m = False
        for s in seams:
            ft = same_feat_by_pair.get((c, s["fa_key"], s["fb_key"]))
            if ft is None:
                continue
            if not hit_cf_h:
                for sg, tm in FIXED_V06_FLAGGED_HUMAN:
                    if seam_matches_cell(ft, sg, tm, healthy_bins, mat_frac)[0]:
                        hit_cf_h = True
                        break
            if not hit_cf_m:
                for sg, tm in FIXED_V06_FLAGGED_MOUSE:
                    if seam_matches_cell(ft, sg, tm, healthy_bins, mat_frac)[0]:
                        hit_cf_m = True
                        break
        if hit_cf_h:
            cf_human_all += 1
            if eobj["structure"] == "5LTR-int-3LTR":
                cf_human_complete += 1
        if hit_cf_m:
            cf_mouse_all += 1
            if eobj["structure"] == "5LTR-int-3LTR":
                cf_mouse_complete += 1

        # Apply per-run flagged cells
        hits = []
        for s_idx, s in enumerate(seams):
            ft = same_feat_by_pair.get((c, s["fa_key"], s["fb_key"]))
            if ft is None:
                continue
            for (sg, tm), meta in ordered_cells:
                ok, val = seam_matches_cell(ft, sg, tm, healthy_bins, mat_frac)
                if ok:
                    hits.append((meta["fdr_u95"], sg, tm, val, s_idx, s))
        if hits:
            hits.sort(key=lambda x: (-x[0], x[1], x[2], x[4]))
            _, top_sg, top_tm, top_val, top_sidx, top_seam = hits[0]
            uniq_cells = []
            for _, sg, tm, *_ in hits:
                lbl = f"{sg}:{tm}"
                if lbl not in uniq_cells:
                    uniq_cells.append(lbl)
            eobj["tier"] = "T4"
            eobj["tier_reason"] = f"demoted_term:{top_sg}:{top_tm}"
            eobj["demotion_reason"] = ";".join(f"demoted_term:{lbl}" for lbl in uniq_cells)
            eobj["demotion_term"] = f"{top_sg}:{top_tm}"
            eobj["demotion_term_value"] = top_val
            eobj["demotion_seam_idx"] = top_sidx
            eobj["demotion_seam_score"] = float(top_seam["score"])
            n_t3_demoted += 1
            if eobj["structure"] == "5LTR-int-3LTR":
                n_t3_complete_demoted += 1
            by_cell_counts[f"{top_sg}:{top_tm}"] += 1
            demoted_records.append(eobj)

    summary = {
        "n_flagged_cells": len(flagged_cells),
        "flagged_cells": [
            {"cell": f"{sg}:{tm}", **meta}
            for (sg, tm), meta in ordered_cells
        ],
        "n_t3_demoted_to_t4": n_t3_demoted,
        "n_t3_complete_demoted_to_t4": n_t3_complete_demoted,
        "demoted_by_primary_cell": dict(by_cell_counts),
        "fixed_v06_human_list_would_demote": {"all": cf_human_all, "complete": cf_human_complete},
        "fixed_v06_mouse_list_would_demote": {"all": cf_mouse_all, "complete": cf_mouse_complete},
    }
    if params.get("enable_v071_uncalibrated_cells", False):
        uncal_cells = a2_res.get("uncalibrated_cells", {})
        ordered_uncal = sorted(uncal_cells.items(), key=lambda kv: (-kv[1]["fdr_u95"], kv[0][0], kv[0][1]))
        summary["n_uncalibrated_cells"] = len(uncal_cells)
        summary["n_uncalibrated_cells_u95_gt5"] = sum(1 for _, m in ordered_uncal if m.get("would_have_flagged_u95_gt5"))
        summary["uncalibrated_cells"] = [
            {"cell": f"{sg}:{tm}", **meta}
            for (sg, tm), meta in ordered_uncal
        ]
    return summary, demoted_records


def compute_a2_post_demotion_t1_t3(target_chroms, all_elems, a2_res, params, fdr_lookup=None):
    """
    Evaluate A2 per-term hidden subpopulations on the published confident set (T1-T3 after demotion).
    - Same-strand seams are restricted to elements whose final post-demotion tier is in {T1, T2, T3}.
    - Opposite-strand seams are filtered by the exact same T3->T4 tiering and per-term demotion rules
      (weak_seam < T4_min_seam, fdr_lookup > fdr_t4_threshold when present, and any per-run flagged
      demotion cell inside healthy_bins when enable_v07_per_term_demotion is active).
    """
    chroms_str = ",".join(target_chroms)
    df_s_all = a2_res.get("df_s")
    df_o_all = a2_res.get("df_o")
    healthy_bins = a2_res.get("healthy_bins", set())
    flagged_cells = a2_res.get("flagged_cells", {})
    bin_fdr_map = a2_res.get("bin_fdr_map", {})
    mat_frac = float(params.get("v07_demote_material_frac", 0.25))
    min_same = int(params.get("v07_demote_min_same", 60))
    u95_thresh = float(params.get("v07_demote_fdr_u95_thresh", 0.05))
    t4_min_seam = float(params.get("T4_min_seam", 0.5))
    fdr_thresh = float(params.get("fdr_t4_threshold", 0.05))
    demote_on = bool(params.get("enable_v07_per_term_demotion", False))

    fk_to_tier = {}
    for e in all_elems:
        t = e["tier"]
        for f in e.get("frags", ()):
            fk_to_tier[f["fkey"]] = t

    if df_s_all is not None and len(df_s_all):
        keep_s = [fk_to_tier.get(fk, "T4") in ("T1", "T2", "T3") for fk in df_s_all["fa_key"]]
        df_s = df_s_all[keep_s].reset_index(drop=True)
    else:
        df_s = pd.DataFrame(columns=["seam_grp", "score", "score_bin", "in_healthy_bin"])

    if df_o_all is not None and len(df_o_all):
        keep_o = []
        fc_keys = list(flagged_cells.keys())
        for row in df_o_all.to_dict("records"):
            if float(row["score"]) < t4_min_seam:
                keep_o.append(False)
                continue
            if fdr_lookup:
                if row.get("prior_cross_compat") and "cross_compat|all" in fdr_lookup:
                    fe = fdr_lookup["cross_compat|all"].get("fdr_est")
                else:
                    rec = fdr_lookup.get(f"{row['seam_grp']}|{row['score_bin']}")
                    fe = rec.get("fdr_est") if rec is not None else None
                if fe is not None and fe > fdr_thresh:
                    keep_o.append(False)
                    continue
            if demote_on and fc_keys and row.get("in_healthy_bin", False):
                hit_flag = False
                for sg, tm in fc_keys:
                    if seam_matches_cell(row, sg, tm, healthy_bins, mat_frac)[0]:
                        hit_flag = True
                        break
                if hit_flag:
                    keep_o.append(False)
                    continue
            keep_o.append(True)
        df_o = df_o_all[keep_o].reset_index(drop=True)
    else:
        df_o = pd.DataFrame(columns=["seam_grp", "score", "score_bin", "in_healthy_bin"])

    demotion_eligible = set(DEMOTION_SCORE_TERMS) | set(DEMOTION_RULE_TERMS)
    term_rows = []

    def eval_term_post(term_name, term_cat, mask_s_all, mask_o_all):
        for scope, extra_s, extra_o in [
            ("all_pos", np.ones(len(df_s), dtype=bool), np.ones(len(df_o), dtype=bool)),
            ("healthy_bins_only", df_s["in_healthy_bin"].values.astype(bool) if len(df_s) else np.zeros(0, dtype=bool),
             df_o["in_healthy_bin"].values.astype(bool) if len(df_o) else np.zeros(0, dtype=bool)),
        ]:
            for sgrp in ("ALL", "int_int", "LTR_LTR", "LTR-int"):
                gs = np.ones(len(df_s), dtype=bool) if sgrp == "ALL" else (df_s["seam_grp"].values == sgrp)
                go = np.ones(len(df_o), dtype=bool) if sgrp == "ALL" else (df_o["seam_grp"].values == sgrp)
                ms = mask_s_all & extra_s & gs
                mo = mask_o_all & extra_o & go
                ns = int(ms.sum())
                no = int(mo.sum())
                if ns == 0 and no == 0:
                    continue
                m = opp_same_metrics(no, ns)
                if ns > 0:
                    sub_s = df_s[ms]
                    w_bin_fdr = float(np.mean([bin_fdr_map.get((g, b), float("nan")) for g, b in zip(sub_s["seam_grp"], sub_s["score_bin"])]))
                    max_bin_fdr = float(np.max([bin_fdr_map.get((g, b), 0.0) for g, b in zip(sub_s["seam_grp"], sub_s["score_bin"])]))
                else:
                    w_bin_fdr = float("nan")
                    max_bin_fdr = float("nan")
                u95_gt = (not math.isnan(m["fdr_u95"]) and m["fdr_u95"] > u95_thresh)
                pt_gt = (not math.isnan(m["fdr_est"]) and m["fdr_est"] > u95_thresh)
                hidden_flag = (scope == "healthy_bins_only" and u95_gt)
                hidden_kind = (
                    "HIDDEN_POINT_GT5PCT" if (hidden_flag and pt_gt)
                    else ("HIDDEN_U95_GT5PCT_LOW_N" if (hidden_flag and ns < min_same)
                          else ("HIDDEN_U95_GT5PCT" if hidden_flag else ""))
                )
                is_elig_healthy = (scope == "healthy_bins_only" and sgrp != "ALL" and term_name in demotion_eligible)
                cstatus = "FLAGGED" if (hidden_flag and is_elig_healthy and ns >= min_same) else ("UNCALIBRATED" if (is_elig_healthy and 0 < ns < min_same) else "OK")
                term_rows.append({
                    "chroms": chroms_str, "scope": scope, "seam_grp": sgrp,
                    "term": term_name, "category": term_cat,
                    "weighted_bin_fdr": round(w_bin_fdr, 4) if not math.isnan(w_bin_fdr) else float("nan"),
                    "max_bin_fdr": round(max_bin_fdr, 4) if not math.isnan(max_bin_fdr) else float("nan"),
                    "hidden_subpop_flag": hidden_flag,
                    "hidden_subpop_kind": hidden_kind,
                    "cell_status": cstatus,
                    **m,
                })

    for col, cat in ALL_A2_SCORE_TERMS:
        ms = (df_s[col].abs().values > 1e-9) & (df_s[col].abs().values >= mat_frac * df_s["score"].values) if len(df_s) else np.zeros(0, dtype=bool)
        mo = (df_o[col].abs().values > 1e-9) & (df_o[col].abs().values >= mat_frac * df_o["score"].values) if len(df_o) else np.zeros(0, dtype=bool)
        eval_term_post(col, cat, ms, mo)
    for name, cat, fn in ALL_A2_RULE_TERMS:
        ms = fn(df_s).values.astype(bool) if len(df_s) else np.zeros(0, dtype=bool)
        mo = fn(df_o).values.astype(bool) if len(df_o) else np.zeros(0, dtype=bool)
        eval_term_post(name, cat, ms, mo)

    return pd.DataFrame(term_rows)


# ==============================================================================
# 4. B2 HERVd-STYLE ALTERNATIVES (NEVER ALTERS PRIMARY CALLS)
# ==============================================================================
def generate_b2_alternatives(
    target_chroms, all_elems, rel_rows, ev_rows,
    erv_by_chrom, non_erv_by_chrom, params, fasta_path,
):
    """
    Generate B2 HERVd-style alternative rows for alternatives.tsv without changing any primary call:
      - Class 1: short-flank near-misses (15-39 bp or <15 bp failing exactly one narrow-peel condition)
      - Class 2: complementary-LTR exact-breakpoint internal-internal pairs across unexplained gaps
                 (-15 <= m <= 10, 500 <= r <= 5000)
    """
    min_short = int(params.get("min_narrow_peel_host_frag_bp", 15))
    max_short = int(params.get("min_peel_host_frag_bp", 40)) - 1
    min_host = int(params.get("min_peel_host_frag_bp", 40))
    max_abs_m = int(params.get("narrow_peel_max_m", 3))
    max_g_coll = int(params.get("narrow_peel_max_g_coll", 20))
    max_raw = int(params.get("max_raw_span_cluster", 60000))
    b2_near_m = 15
    b2_near_g = 200
    exact_m_min, exact_m_max = -15, 10
    exact_r_min, exact_r_max = 500, 5000

    fasta = IndexedFasta(fasta_path)
    el_map = {e["element_id"]: e for e in all_elems}
    elems_by_chrom = collections.defaultdict(list)
    fk_to_el = {}
    roles_by_el = {}
    for e in all_elems:
        elems_by_chrom[e["chrom"]].append(e)
        roles_by_el[e["element_id"]] = list(e["roles"])
        for f in e["frags"]:
            fk_to_el[f["fkey"]] = e["element_id"]
    for c in elems_by_chrom:
        elems_by_chrom[c].sort(key=lambda x: (x["start"], x["end"]))

    peeled_erv_ids = set()
    parents_by_child = collections.defaultdict(list)
    for r in rel_rows:
        if r["relation"] != "nested_in":
            continue
        ev_s = str(r["evidence"])
        if ev_s.startswith(("peeled_in_seam:", "peel_round=")):
            peeled_erv_ids.add(r["element_id_a"])
        pb = el_map.get(r["element_id_b"])
        if pb is not None:
            parents_by_child[r["element_id_a"]].append((pb["end"] - pb["start"], r["element_id_b"]))
    imm_parent = {cid: sorted(pl)[0][1] for cid, pl in parents_by_child.items()}

    peeled_spans_by_chrom = collections.defaultdict(list)
    for cid in peeled_erv_ids:
        e = el_map.get(cid)
        if e is not None:
            sup = "tsd" if e["tier"] == "T1" else ("complete" if e["structure"] in ("5LTR-int-3LTR", "solo_LTR") else "weak")
            peeled_spans_by_chrom[e["chrom"]].append((e["start"], e["end"], 15.0, sup, cid))
    for c in peeled_spans_by_chrom:
        peeled_spans_by_chrom[c].sort(key=lambda x: (x[0], x[1]))

    ev_gcoll = {}
    for r in ev_rows:
        ev_gcoll[(r["fragment_a"], r["fragment_b"])] = (r["decision"], int(r["g_coll"]))
        ev_gcoll[(r["fragment_b"], r["fragment_a"])] = (r["decision"], int(r["g_coll"]))

    el_ltr_roles = {eid: {rl for rl in rls if rl in ("5LTR", "3LTR")} for eid, rls in roles_by_el.items()}

    b2_rows = []
    b2_idx = 0

    for chrom in target_chroms:
        elems = elems_by_chrom.get(chrom, [])
        if not elems:
            continue
        el_starts = [e["start"] for e in elems]
        max_el_span = max((e["end"] - e["start"] for e in elems), default=0)
        ne_list = non_erv_by_chrom.get(chrom, [])
        ne_starts = [x[0] for x in ne_list]
        pe_spans = peeled_spans_by_chrom.get(chrom, [])
        pe_starts = [x[0] for x in pe_spans]

        host_by_model = collections.defaultdict(list)
        short_singletons = []
        for e in elems:
            frags = e["frags"]
            if not frags:
                continue
            frags_g = sorted(frags, key=lambda x: (x["start"], x["end"]))
            fl_edge, fr_edge = frags_g[0], frags_g[-1]
            if len(frags) == 1:
                f0 = frags_g[0]
                L0 = f0["end"] - f0["start"] + 1
                if not f0["is_non_erv"] and L0 <= max_short:
                    short_singletons.append((e, f0, L0))
            if not fl_edge["is_non_erv"] and (fl_edge["end"] - fl_edge["start"] + 1) >= min_host:
                host_by_model[fl_edge["frame_model"]].append((fl_edge["start"], "left_edge", e, fl_edge))
            if not fr_edge["is_non_erv"] and (fr_edge["end"] - fr_edge["start"] + 1) >= min_host:
                host_by_model[fr_edge["frame_model"]].append((fr_edge["end"], "right_edge", e, fr_edge))
        host_sorted = {}
        for mod, lst in host_by_model.items():
            lst.sort(key=lambda x: x[0])
            host_sorted[mod] = (lst, [x[0] for x in lst])

        def overlapping_elems(gs, ge, excl_ids):
            lo = bisect.bisect_left(el_starts, gs - max_el_span - 5)
            hi = bisect.bisect_right(el_starts, ge)
            return [el for el in elems[lo:hi] if el["element_id"] not in excl_ids and el["end"] >= gs and el["start"] <= ge]

        def crosses_any_other(span_s, span_e, excl_ids):
            lo = bisect.bisect_left(el_starts, span_s - max_el_span - 5)
            hi = bisect.bisect_right(el_starts, span_e)
            for el in elems[lo:hi]:
                if el["element_id"] in excl_ids:
                    continue
                os_, oe_ = el["start"], el["end"]
                if (span_s < os_ <= span_e < oe_) or (os_ < span_s <= oe_ < span_e):
                    return True
            return False

        # Class 1: Same-strand short-flank near-misses
        b1_pass_by_short = collections.defaultdict(list)
        for e_short, f_short, L_short in short_singletons:
            mod = f_short["frame_model"]
            if mod not in host_sorted:
                continue
            hlst, hpos = host_sorted[mod]
            lo = bisect.bisect_left(hpos, f_short["start"] - max_raw - 50)
            hi = bisect.bisect_right(hpos, f_short["end"] + max_raw + 50)
            seen_hs = set()
            for _, edge_side, e_host, f_host in hlst[lo:hi]:
                if e_host["element_id"] == e_short["element_id"] or f_short["strand"] != f_host["strand"]:
                    continue
                if f_short["end"] < f_host["start"] and edge_side == "left_edge":
                    side, left_f, right_f = "left_of_host", f_short, f_host
                    gs, ge = f_short["end"] + 1, f_host["start"] - 1
                elif f_host["end"] < f_short["start"] and edge_side == "right_edge":
                    side, left_f, right_f = "right_of_host", f_host, f_short
                    gs, ge = f_host["end"] + 1, f_short["start"] - 1
                else:
                    continue
                if (e_host["element_id"], side) in seen_hs:
                    continue
                seen_hs.add((e_host["element_id"], side))
                g_raw = ge - gs + 1
                if g_raw <= 0 or g_raw > max_raw or f_short["part"] != f_host["part"]:
                    continue
                if f_short["part"] == "LTR":
                    ca = min(1.0, (f_short["cons_end"] - f_short["cons_start"] + 1) / max(1, f_short["frame_model_len"]))
                    cb = min(1.0, (f_host["cons_end"] - f_host["cons_start"] + 1) / max(1, f_host["frame_model_len"]))
                    if ca + cb > 1.35 or (ca >= 0.70 and cb >= 0.70):
                        continue
                a_f, b_f = (left_f, right_f) if left_f["strand"] == "+" else (right_f, left_f)
                m_val = int(b_f["cons_start"] - a_f["cons_end"] - 1)
                if abs(m_val) > b2_near_m:
                    continue
                par_s = imm_parent.get(e_short["element_id"])
                par_h = imm_parent.get(e_host["element_id"])
                excl = {e_short["element_id"], e_host["element_id"]}
                if par_s:
                    excl.add(par_s)
                if par_h:
                    excl.add(par_h)
                iv_elems = overlapping_elems(gs, ge, excl)
                enclosing = {el["element_id"] for el in iv_elems if el["start"] <= min(f_short["start"], e_host["start"]) and el["end"] >= max(f_short["end"], e_host["end"])}
                iv_elems = [el for el in iv_elems if el["element_id"] not in enclosing]
                all_inside = all(el["start"] >= gs - 2 and el["end"] <= ge + 2 for el in iv_elems)
                unpeeled_iv = [el for el in iv_elems if el["element_id"] not in peeled_erv_ids]

                peel = compute_peeled_insertions(
                    gs, ge, max(f_short["div"], f_host["div"]),
                    ne_starts, ne_list, pe_starts, pe_spans, params,
                    fasta=fasta, chrom=chrom, te_tsd_fn=check_non_erv_tsd,
                )
                g_coll = g_raw - peel["I_total"]
                i_erv = peel["I_erv"]
                g_coll_cf = g_coll
                if unpeeled_iv and all_inside:
                    extra = sorted(pe_spans + [(el["start"], el["end"], 15.0, "complete", el["element_id"]) for el in unpeeled_iv])
                    peel_cf = compute_peeled_insertions(
                        gs, ge, max(f_short["div"], f_host["div"]),
                        ne_starts, ne_list, [x[0] for x in extra], extra, params,
                        fasta=fasta, chrom=chrom, te_tsd_fn=check_non_erv_tsd,
                    )
                    g_coll_cf = g_raw - peel_cf["I_total"]

                no_cross = not crosses_any_other(min(e_short["start"], e_host["start"]), max(e_short["end"], e_host["end"]), excl | enclosing)
                cond_len = (min_short <= L_short <= max_short)
                cond_peel = (all_inside and len(unpeeled_iv) == 0 and i_erv > 0)
                cond_g = (g_coll <= max_g_coll)
                cond_nest = (par_s == par_h and no_cross)
                cond_m = (abs(m_val) <= max_abs_m)

                if cond_len and cond_peel and cond_g and cond_nest and cond_m:
                    b1_pass_by_short[e_short["element_id"]].append((e_short, f_short, e_host, f_host, m_val, g_coll))
                    continue

                reason = None
                term_lbl, term_val = "", ""
                if cond_len and cond_peel and cond_g and cond_nest and (not cond_m):
                    reason, term_lbl, term_val = "b2_B1_FAIL_CONSM", "m", m_val
                elif cond_len and cond_m and cond_nest and all_inside and len(unpeeled_iv) > 0 and g_coll_cf <= max_g_coll:
                    reason, term_lbl, term_val = "b2_B1_FAIL_UNPEELED_ERV", "n_unpeeled_iv", len(unpeeled_iv)
                elif cond_len and cond_m and cond_peel and cond_nest and (not cond_g) and g_coll <= b2_near_g:
                    reason, term_lbl, term_val = "b2_B1_FAIL_GAP_RESIDUAL", "g_coll", g_coll
                elif (not cond_len) and L_short < min_short and cond_m and cond_peel and cond_g and cond_nest:
                    reason, term_lbl, term_val = "b2_B1_FAIL_LEN_LT15", "short_len_bp", L_short
                elif cond_len and cond_m and cond_peel and cond_g and (not cond_nest):
                    reason, term_lbl, term_val = "b2_B1_FAIL_NESTING_PARENT", "g_coll", g_coll

                if reason is not None:
                    b2_idx += 1
                    merged_fks = sorted(
                        [(f["start"], f["fkey"], r) for f, r in zip(e_host["frags"], e_host["roles"])]
                        + [(f_short["start"], f_short["fkey"], e_short["roles"][0])],
                        reverse=(f_host["strand"] == "-"),
                    )
                    part_str = "[" + ",".join(f"{fk}:{rl}" for _, fk, rl in merged_fks) + "]"
                    lid = f"B2_{chrom}_{b2_idx:06d}"
                    b2_rows.append({
                        "locus_id": lid,
                        "alternative_id": f"{lid}_{reason}",
                        "primary_element_id": e_host["element_id"],
                        "reason_code": reason,
                        "flagged_term": term_lbl,
                        "flagged_term_value": str(term_val),
                        "partition": part_str,
                        "score": round(float(e_host["score"]), 4),
                        "delta_to_best": 0.0,
                    })

        for sid, lst in b1_pass_by_short.items():
            if len(lst) > 1:
                for e_short, f_short, e_host, f_host, m_val, g_coll in lst:
                    b2_idx += 1
                    merged_fks = sorted(
                        [(f["start"], f["fkey"], r) for f, r in zip(e_host["frags"], e_host["roles"])]
                        + [(f_short["start"], f_short["fkey"], e_short["roles"][0])],
                        reverse=(f_host["strand"] == "-"),
                    )
                    part_str = "[" + ",".join(f"{fk}:{rl}" for _, fk, rl in merged_fks) + "]"
                    lid = f"B2_{chrom}_{b2_idx:06d}"
                    b2_rows.append({
                        "locus_id": lid,
                        "alternative_id": f"{lid}_b2_B1_FAIL_AMBIGUOUS",
                        "primary_element_id": e_host["element_id"],
                        "reason_code": "b2_B1_FAIL_AMBIGUOUS",
                        "flagged_term": "n_candidate_hosts",
                        "flagged_term_value": str(len(lst)),
                        "partition": part_str,
                        "score": round(float(e_host["score"]), 4),
                        "delta_to_best": 0.0,
                    })

        # Class 2: Complementary-LTR exact-breakpoint internal-internal pairs across unexplained gaps
        int_frags = sorted(
            [f for f in erv_by_chrom.get(chrom, []) if f["part"] == "internal" and not f["is_non_erv"]],
            key=lambda q: (q["start"], q["end"], q["fkey"]),
        )
        last_by_model = {}
        for rr in int_frags:
            mod = rr["frame_model"]
            ll = last_by_model.get(mod)
            last_by_model[mod] = rr
            if ll is None or ll["strand"] != rr["strand"]:
                continue
            el_l = fk_to_el.get(ll["fkey"])
            el_r = fk_to_el.get(rr["fkey"])
            if not el_l or not el_r or el_l == el_r:
                continue
            g_raw = rr["start"] - ll["end"] - 1
            if g_raw < exact_r_min:
                continue
            a, b = (ll, rr) if ll["strand"] == "+" else (rr, ll)
            m_val = int(b["cons_start"] - a["cons_end"] - 1)
            if not (exact_m_min <= m_val <= exact_m_max):
                continue
            el_a, el_b = fk_to_el[a["fkey"]], fk_to_el[b["fkey"]]
            if not (el_ltr_roles.get(el_a, set()) == {"5LTR"} and el_ltr_roles.get(el_b, set()) == {"3LTR"}):
                continue
            ev_rec = ev_gcoll.get((ll["fkey"], rr["fkey"]))
            if ev_rec is not None:
                dec, g_coll = ev_rec
                if dec == "joined":
                    continue
            else:
                peel = compute_peeled_insertions(
                    ll["end"] + 1, rr["start"] - 1, max(ll["div"], rr["div"]),
                    ne_starts, ne_list, pe_starts, pe_spans, params,
                    fasta=fasta, chrom=chrom, te_tsd_fn=check_non_erv_tsd,
                )
                g_coll = g_raw - peel["I_total"]
            r_val = g_coll - max(0, m_val)
            if not (exact_r_min <= r_val <= exact_r_max):
                continue
            ea_obj, eb_obj = el_map[el_a], el_map[el_b]
            b2_idx += 1
            merged_fks = (
                [(f["fkey"], r) for f, r in zip(ea_obj["frags"], ea_obj["roles"])]
                + [(f["fkey"], r) for f, r in zip(eb_obj["frags"], eb_obj["roles"])]
            )
            part_str = "[" + ",".join(f"{fk}:{rl}" for fk, rl in merged_fks) + "]"
            lid = f"B2_{chrom}_{b2_idx:06d}"
            b2_rows.append({
                "locus_id": lid,
                "alternative_id": f"{lid}_b2_EXACT_BREAK_UNEXPLAINED_GAP_COMP_LTR",
                "primary_element_id": el_a,
                "reason_code": "b2_EXACT_BREAK_UNEXPLAINED_GAP_COMP_LTR",
                "flagged_term": "r_extra",
                "flagged_term_value": str(r_val),
                "partition": part_str,
                "score": round(float(ea_obj["score"]) + float(eb_obj["score"]), 4),
                "delta_to_best": 0.0,
            })

    fasta.close()
    return b2_rows


# ==============================================================================
# 5. A3 SHIFTED-FLANK TSD NULL, A4 LTR CONCORDANCE, A5 HOTSPOTS, A6 RUN STATUS
# ==============================================================================
def _gc_bin_label(g):
    if math.isnan(g):
        return "NA"
    for lo, hi, lbl in GC_BINS:
        if lo <= g < hi:
            return lbl
    return GC_BINS[-1][2]


def _eval_active_tsd(fasta, chrom, s, e, w5, w3, k_fam, structure, params):
    """Evaluate the exact active engine TSD rule (respecting v0.7 fix_k4 and solo R7 flags)."""
    tsd = check_erv_tsd(fasta, chrom, s, e, compute_null=False)
    wmax = max(w5, w3)
    fix_k4 = bool(params.get("enable_v07_fix_k4_tsd", False))
    r7_on = bool(params.get("enable_v07_solo_t1_r7", False))
    max_w4 = 15 if structure == "5LTR-int-3LTR" else 10

    if k_fam == 4:
        ok4 = (wmax <= max_w4 and check_ltr_self_tsd(fasta, chrom, s, e, w5, w3, k=4, delta_out=1, delta_in=0, max_wear=max_w4)[0])
        if fix_k4:
            fam_tight = bool(tsd["tsd6_tight"] or ok4)
            fam_exact = bool(tsd["tsd6_exact"] or ok4)
        else:
            fam_tight = bool(tsd["tsd6_tight"] or tsd["tsd5_tight"] or ok4)
            fam_exact = bool(tsd["tsd6_exact"] or tsd["tsd5_exact"] or ok4)
    elif k_fam == 6:
        fam_tight = bool(tsd["tsd6_tight"])
        fam_exact = bool(tsd["tsd6_exact"])
    else:
        fam_tight = bool(tsd["tsd6_tight"] or (tsd["tsd5_tight"] and wmax <= 35))
        fam_exact = bool(tsd["tsd6_exact"] or (tsd["tsd5_exact"] and wmax <= 35))

    if structure == "solo_LTR" and r7_on:
        w4_cap = int(params.get("v07_solo_r7_k4_max_wear", 10))
        d4 = int(params.get("v07_solo_r7_k4_delta_out", 1))
        w5_cap = int(params.get("v07_solo_r7_k5_max_wear", 10))
        d5 = int(params.get("v07_solo_r7_k5_delta_out", 2))
        w6_cap = int(params.get("v07_solo_r7_k6_max_wear", 15))
        if k_fam == 4:
            t1_crit = bool(wmax <= w4_cap and (tsd["tsd6_tight"] or check_ltr_self_tsd(fasta, chrom, s, e, w5, w3, k=4, delta_out=d4, delta_in=0, max_wear=w4_cap)[0]))
        elif k_fam == 5:
            t1_crit = bool(wmax <= w5_cap and check_ltr_self_tsd(fasta, chrom, s, e, w5, w3, k=5, delta_out=d5, delta_in=0, max_wear=w5_cap)[0])
        else:
            t1_crit = bool(wmax <= w6_cap and tsd["tsd6_tight"])
    elif structure == "solo_LTR":
        t1_crit = bool(fam_tight and (wmax <= 10 or tsd["tsd6_tight"]))
    else:
        t1_crit = bool(fam_tight and wmax <= int(params.get("T1_max_wear", 25)))

    return fam_tight, fam_exact, t1_crit


def _a3_worker(args):
    set_single_thread_blas()
    chrom, elem_rows, fasta_path, params = args
    fasta = IndexedFasta(fasta_path)
    clen = fasta.chrom_len(chrom)
    out = []
    for r in elem_rows:
        s, e = r["start"], r["end"]
        w5, w3 = r["w5"], r["w3"]
        k_fam = r["k_fam"]
        st = r["structure"]
        obs_t, obs_e, obs_t1 = _eval_active_tsd(fasta, chrom, s, e, w5, w3, k_fam, st, params)

        fl = fasta.fetch(chrom, s - 250, s - 1)
        fr = fasta.fetch(chrom, e + 1, e + 250)
        fseq = fl + fr
        acgt = sum(fseq.count(b) for b in "ACGT")
        gc = (fseq.count("G") + fseq.count("C")) / acgt if acgt >= 50 else float("nan")

        n_sh = h_t = h_e = h_t1 = 0
        for sh in SHIFTS:
            ns, ne = s + sh, e + sh
            if ns <= 30 or ne >= clen - 30:
                continue
            n_sh += 1
            st_t, st_e, st_t1 = _eval_active_tsd(fasta, chrom, ns, ne, w5, w3, k_fam, st, params)
            h_t += int(st_t)
            h_e += int(st_e)
            h_t1 += int(st_t1)

        out.append({
            "chrom": chrom, "element_id": r["element_id"], "structure": st, "tier": r["tier"],
            "k_fam": k_fam, "wmax": max(w5, w3), "gc": gc, "gc_bin": _gc_bin_label(gc),
            "obs_tight": int(obs_t), "obs_exact": int(obs_e), "obs_t1_rule": int(obs_t1),
            "n_shifts": n_sh, "null_tight": h_t, "null_exact": h_e, "null_t1_rule": h_t1,
        })
    fasta.close()
    return out


def _a4_worker(args):
    set_single_thread_blas()
    if len(args) >= 8:
        chrom, comp_items, ltr_pool_by_model_chrom, ltr_pool_global_by_model, fasta_path, seed, tie_half, tie_credit = args[:8]
    else:
        chrom, comp_items, ltr_pool_by_model_chrom, ltr_pool_global_by_model, fasta_path, seed = args
        tie_half, tie_credit = False, 0.5
    fasta = IndexedFasta(fasta_path)
    scorer = LTRIdentityScorer()
    rng = random.Random(seed)
    seq_cache = {}

    def get_seq(c, s, e, st):
        k = (c, s, e, st)
        v = seq_cache.get(k)
        if v is None:
            seq = fasta.fetch(c, s, e)
            v = revcomp(seq) if st == "-" else seq
            if len(seq_cache) > 40000:
                seq_cache.clear()
            seq_cache[k] = v
        return v

    out = []
    for item in comp_items:
        st = item["strand"]
        seq5 = get_seq(chrom, item["l5_s"], item["l5_e"], st)
        seq3 = get_seq(chrom, item["l3_s"], item["l3_e"], st)
        obs_id, obs_abp, _ = scorer.compare(seq5, seq3)
        same_model = (item["l5_model"] == item["l3_model"])
        rec = {
            "chrom": chrom, "element_id": item["element_id"], "tier": item["tier"],
            "same_model": same_model,
            "obs_id": float(obs_id) if (obs_id is not None and obs_abp >= 80) else float("nan"),
            "null_id": float("nan"), "paired_diff": float("nan"),
            "n_distractors": 0, "is_rbm": False, "is_rbm_tie": False, "rbm_score": 0.0,
        }
        if same_model and not math.isnan(rec["obs_id"]):
            mod = item["l5_model"]
            avg_d = item["avg_ltr_div"]
            gpool = ltr_pool_global_by_model.get(mod, [])
            cands = [p for p in gpool if p[4] != item["element_id"] and abs(p[5] - avg_d) <= 2.5]
            if len(cands) < 5:
                cands = [p for p in gpool if p[4] != item["element_id"] and abs(p[5] - avg_d) <= 5.0]
            if cands:
                # Sample up to 3 matched random partners, take mean null identity
                picks = rng.sample(cands, min(3, len(cands)))
                nids = []
                for pc, ps, pe, pst, _, _ in picks:
                    s_rand = get_seq(pc, ps, pe, pst)
                    nid, nabp, _ = scorer.compare(seq5, s_rand)
                    if nid is not None and nabp >= 80:
                        nids.append(float(nid))
                if nids:
                    rec["null_id"] = float(np.mean(nids))
                    rec["paired_diff"] = rec["obs_id"] - rec["null_id"]

            # Strand-agnostic RBM within +-50 kb (cap 12 nearest distractors)
            cpool = ltr_pool_by_model_chrom.get(mod, [])
            if cpool:
                mid = 0.5 * (item["l5_s"] + item["l3_e"])
                near = [p for p in cpool if p[4] != item["element_id"] and abs(0.5 * (p[1] + p[2]) - mid) <= 50000]
                if near:
                    near.sort(key=lambda p: abs(0.5 * (p[1] + p[2]) - mid))
                    near = near[:12]
                    rec["n_distractors"] = len(near)
                    best_d5 = -1.0
                    best_d3 = -1.0
                    for pc, ps, pe, pst, _, _ in near:
                        ds = get_seq(pc, ps, pe, pst)
                        id5, ab5, _ = scorer.compare(seq5, ds)
                        if id5 is not None and ab5 >= 80 and id5 > best_d5:
                            best_d5 = float(id5)
                        id3, ab3, _ = scorer.compare(seq3, ds)
                        if id3 is not None and ab3 >= 80 and id3 > best_d3:
                            best_d3 = float(id3)
                    strict_win = (rec["obs_id"] > best_d5 + 1e-9 and rec["obs_id"] > best_d3 + 1e-9)
                    is_tie = (not strict_win) and (rec["obs_id"] >= best_d5 - 1e-9 and rec["obs_id"] >= best_d3 - 1e-9)
                    rec["is_rbm"] = strict_win
                    rec["is_rbm_tie"] = is_tie
                    rec["rbm_score"] = 1.0 if strict_win else ((tie_credit if tie_half else 0.0) if is_tie else 0.0)
        out.append(rec)
    fasta.close()
    return out


def compute_a5_hotspots(erv_by_chrom, target_chroms):
    bin_w, term_margin = 25, 50
    starts_by_m = collections.defaultdict(list)
    ends_by_m = collections.defaultdict(list)
    mlen_by_m = {}
    n_frags_m = collections.Counter()
    for c in target_chroms:
        for f in erv_by_chrom.get(c, ()):
            if f["is_non_erv"] or f["part"] != "internal":
                continue
            m = f["frame_model"]
            L = int(f["frame_model_len"])
            mlen_by_m[m] = max(mlen_by_m.get(m, 0), L)
            n_frags_m[m] += 1
            cs, ce = int(f["cons_start"]), int(f["cons_end"])
            if term_margin < cs < L - term_margin:
                starts_by_m[m].append(cs)
            if term_margin < ce < L - term_margin:
                ends_by_m[m].append(ce)

    rows = []
    for m, L in sorted(mlen_by_m.items()):
        eff_len = L - 2 * term_margin
        if eff_len < 100:
            continue
        st_arr = np.array(starts_by_m[m], dtype=np.int32)
        en_arr = np.array(ends_by_m[m], dtype=np.int32)
        n_tot = len(st_arr) + len(en_arr)
        if n_tot < 20:
            continue
        n_bins = max(1, int(math.ceil(eff_len / bin_w)))
        bins_st = np.bincount(np.clip((st_arr - term_margin) // bin_w, 0, n_bins - 1), minlength=n_bins) if len(st_arr) else np.zeros(n_bins, dtype=int)
        bins_en = np.bincount(np.clip((en_arr - term_margin) // bin_w, 0, n_bins - 1), minlength=n_bins) if len(en_arr) else np.zeros(n_bins, dtype=int)
        bins_all = bins_st + bins_en
        mean_b = n_tot / n_bins
        x = np.sort(bins_all.astype(float))
        idx = np.arange(1, n_bins + 1)
        gini = float((2.0 * np.sum(idx * x) / (n_bins * x.sum())) - (n_bins + 1.0) / n_bins) if x.sum() > 0 else 0.0
        k_top = max(1, int(math.ceil(0.05 * n_bins)))
        rows.append({
            "model": m, "model_len": L, "n_frags": n_frags_m[m],
            "n_int_starts": len(st_arr), "n_int_ends": len(en_arr), "n_int_breaks": n_tot,
            "n_bins_25bp": n_bins, "peak_to_mean": round(float(bins_all.max() / max(1e-9, mean_b)), 3),
            "gini": round(gini, 4),
            "top5pct_bin_share": round(float(np.sort(bins_all)[-k_top:].sum() / n_tot), 4),
            "frac_in_ge3x_bins": round(float(bins_all[bins_all >= 3.0 * mean_b].sum() / n_tot), 4),
            "frac_in_ge5x_bins": round(float(bins_all[bins_all >= 5.0 * mean_b].sum() / n_tot), 4),
        })
    return pd.DataFrame(rows)


def run_full_self_audit(
    out_dir, target_chroms, all_elems, ev_rows, rel_rows,
    erv_by_chrom, non_erv_by_chrom, ev, ev_lite, params,
    fam_counts, genome_len, fasta_path, input_contract,
    a2_precomputed=None, demotion_summary=None, workers=2, watchdog=None,
    fdr_lookup=None,
):
    """
    Run A2, A3, A4, A5, A6 self-audit and write all outputs atomically to `<out_dir>/self_audit/`.
    If a2_precomputed is provided (from per-term demotion), reuses it directly without redoing opp scan.
    """
    t0 = time.time()
    audit_dir = os.path.join(out_dir, "self_audit")
    os.makedirs(audit_dir, exist_ok=True)
    chroms_str = ",".join(target_chroms)

    # --- A2 ---
    if a2_precomputed is not None:
        a2_res = a2_precomputed
    else:
        a2_res = compute_a2_per_run(
            target_chroms, all_elems, ev_rows, rel_rows,
            erv_by_chrom, non_erv_by_chrom, ev, ev_lite, params,
            fam_counts, genome_len, fasta_path, workers=workers, watchdog=watchdog,
        )
    df_bins = a2_res["df_bins"]
    df_terms = a2_res["df_terms"]
    atomic_write_tsv(df_bins, os.path.join(audit_dir, "a2_score_bin_fdr.tsv"))
    atomic_write_tsv(df_terms, os.path.join(audit_dir, "a2_per_term_fdr.tsv"))

    a6_post_on = bool(params.get("enable_v071_a6_post_demotion", False))
    df_terms_post = None
    if a6_post_on:
        df_terms_post = compute_a2_post_demotion_t1_t3(target_chroms, all_elems, a2_res, params, fdr_lookup=fdr_lookup)
        atomic_write_tsv(df_terms_post, os.path.join(audit_dir, "a2_per_term_fdr_post_demotion_t1_t3.tsv"))

    # --- A3: Shifted-flank TSD null ---
    ftsd = ev.get("family_tsd_len", {})
    a3_by_c = collections.defaultdict(list)
    for e in all_elems:
        st = e["structure"]
        if st not in ("5LTR-int-3LTR", "solo_LTR"):
            continue
        frags = e["frags"]
        if not frags:
            continue
        first, last = frags[0], frags[-1]
        w5 = max(0, first["cons_start"] - 1) if first["part"] == "LTR" else 9999
        w3 = max(0, last["frame_model_len"] - last["cons_end"]) if last["part"] == "LTR" else 9999
        wmax = max(w5, w3)
        if st == "solo_LTR" and e["tier"] in ("T3", "T4") and wmax > 15:
            continue
        k_fam = int(ftsd.get(first["frame_model"], ftsd.get(f"CLASS:{first['eff_class']}", 5)))
        a3_by_c[e["chrom"]].append({
            "element_id": e["element_id"], "start": int(e["start"]), "end": int(e["end"]),
            "structure": st, "tier": e["tier"], "k_fam": k_fam, "w5": w5, "w3": w3,
        })

    a3_tasks = [(c, a3_by_c[c], fasta_path, params) for c in target_chroms if a3_by_c.get(c)]
    a3_raw = []
    for res in run_bounded_pool(
        _a3_worker, a3_tasks, "self_audit_a3_tsd",
        requested_workers=min(workers, 2) if len(a3_tasks) > 3 else workers,
        est_mem_per_worker_gib=1.2, watchdog=watchdog,
    ):
        a3_raw.extend(res)

    df_a3_raw = pd.DataFrame(a3_raw) if a3_raw else pd.DataFrame(columns=["structure", "tier", "k_fam", "wmax", "gc", "gc_bin", "obs_tight", "obs_exact", "obs_t1_rule", "n_shifts", "null_tight", "null_exact", "null_t1_rule"])
    by_k_rows, by_gc_rows = [], []
    for st in ("5LTR-int-3LTR", "solo_LTR"):
        dfs = df_a3_raw[df_a3_raw["structure"] == st]
        w_cap = 25 if st == "5LTR-int-3LTR" else 15
        for tg_name, sub_tg in [
            ("T1", dfs[dfs["tier"] == "T1"]),
            ("T2", dfs[dfs["tier"] == "T2"]),
            ("T1_T2", dfs[dfs["tier"].isin(["T1", "T2"])]),
            ("T3", dfs[dfs["tier"] == "T3"]),
            ("T4", dfs[dfs["tier"] == "T4"]),
            ("eligible_low_wear", dfs[dfs["wmax"] <= w_cap]),
            ("eligible_nonT4_low_wear", dfs[(dfs["wmax"] <= w_cap) & (dfs["tier"] != "T4")]),
        ]:
            for k_val in ("ALL", 4, 5, 6):
                sub = sub_tg if k_val == "ALL" else sub_tg[sub_tg["k_fam"] == k_val]
                n = len(sub)
                if n == 0:
                    continue
                for test_lbl, oc, nc in [
                    ("engine_fam_tight", "obs_tight", "null_tight"),
                    ("engine_fam_exact", "obs_exact", "null_exact"),
                    ("active_t1_rule", "obs_t1_rule", "null_t1_rule"),
                ]:
                    oh, nh, nt = int(sub[oc].sum()), int(sub[nc].sum()), int(sub["n_shifts"].sum())
                    obs_r, null_r = oh / n, nh / max(1, nt)
                    o_lo, o_hi = clopper_pearson_ci(oh, n)
                    n_lo, n_hi = clopper_pearson_ci(nh, nt)
                    fdr_naive = min(1.0, null_r / obs_r) if obs_r > 0 else float("nan")
                    fdr_mix = min(1.0, (null_r * (1.0 - obs_r)) / (obs_r * (1.0 - null_r))) if (obs_r > null_r and null_r < 1.0) else (1.0 if obs_r > 0 else float("nan"))
                    by_k_rows.append({
                        "chroms": chroms_str, "structure": st, "tier_group": tg_name, "k_fam": k_val,
                        "test_type": test_lbl, "n_elem": n, "obs_hits": oh, "obs_rate": round(obs_r, 6),
                        "obs_cp_lo95": o_lo, "obs_cp_hi95": o_hi, "null_hits": nh, "null_trials": nt,
                        "null_rate": round(null_r, 6), "null_cp_lo95": n_lo, "null_cp_hi95": n_hi,
                        "implied_fdr_naive": round(fdr_naive, 6) if not math.isnan(fdr_naive) else float("nan"),
                        "implied_fdr_mixture": round(fdr_mix, 6) if not math.isnan(fdr_mix) else float("nan"),
                    })
        for tg_name, sub_tg in [("eligible_low_wear", dfs[dfs["wmax"] <= w_cap]), ("T1", dfs[dfs["tier"] == "T1"])]:
            for k_val in (4, 5, 6):
                sub_k = sub_tg[sub_tg["k_fam"] == k_val]
                if not len(sub_k):
                    continue
                for _, _, gb in GC_BINS:
                    sub_g = sub_k[sub_k["gc_bin"] == gb]
                    n = len(sub_g)
                    if n == 0:
                        continue
                    oh, nh, nt = int(sub_g["obs_t1_rule"].sum()), int(sub_g["null_t1_rule"].sum()), int(sub_g["n_shifts"].sum())
                    obs_r, null_r = oh / n, nh / max(1, nt)
                    by_gc_rows.append({
                        "chroms": chroms_str, "structure": st, "tier_group": tg_name, "k_fam": k_val,
                        "gc_bin": gb, "mean_gc": round(float(sub_g["gc"].mean()), 4), "n_elem": n,
                        "obs_rate": round(obs_r, 6), "null_hits": nh, "null_trials": nt,
                        "null_rate": round(null_r, 6),
                        "implied_fdr_naive": round(min(1.0, null_r / obs_r), 6) if obs_r > 0 else float("nan"),
                    })
    df_tsd_k = pd.DataFrame(by_k_rows)
    df_tsd_gc = pd.DataFrame(by_gc_rows)
    atomic_write_tsv(df_tsd_k, os.path.join(audit_dir, "a3_tsd_null_by_k.tsv"))
    atomic_write_tsv(df_tsd_gc, os.path.join(audit_dir, "a3_tsd_null_by_gc.tsv"))

    # --- A4: LTR-pair concordance & strand-agnostic RBM ---
    ltr_pool_global = collections.defaultdict(list)
    ltr_pool_chrom = collections.defaultdict(lambda: collections.defaultdict(list))
    comp_by_c = collections.defaultdict(list)
    for e in all_elems:
        c = e["chrom"]
        eid = e["element_id"]
        if e["structure"] == "solo_LTR":
            frags = e["frags"]
            if frags:
                mod = frags[0]["frame_model"]
                rec = (c, int(e["start"]), int(e["end"]), e["strand"], eid, float(e["div"]))
                ltr_pool_global[mod].append(rec)
                ltr_pool_chrom[c][mod].append(rec)
        elif e["structure"] == "5LTR-int-3LTR":
            l5 = [f for f, r in zip(e["frags"], e["roles"]) if r == "5LTR"]
            l3 = [f for f, r in zip(e["frags"], e["roles"]) if r == "3LTR"]
            if l5 and l3:
                l5_s, l5_e = min(f["start"] for f in l5), max(f["end"] for f in l5)
                l3_s, l3_e = min(f["start"] for f in l3), max(f["end"] for f in l3)
                d5 = sum(f["div"] * (f["end"] - f["start"] + 1) for f in l5) / max(1, sum(f["end"] - f["start"] + 1 for f in l5))
                d3 = sum(f["div"] * (f["end"] - f["start"] + 1) for f in l3) / max(1, sum(f["end"] - f["start"] + 1 for f in l3))
                m5, m3 = l5[0]["frame_model"], l3[0]["frame_model"]
                ltr_pool_global[m5].append((c, l5_s, l5_e, e["strand"], eid, d5))
                ltr_pool_global[m3].append((c, l3_s, l3_e, e["strand"], eid, d3))
                ltr_pool_chrom[c][m5].append((c, l5_s, l5_e, e["strand"], eid, d5))
                ltr_pool_chrom[c][m3].append((c, l3_s, l3_e, e["strand"], eid, d3))
                comp_by_c[c].append({
                    "element_id": eid, "tier": e["tier"], "strand": e["strand"],
                    "l5_s": l5_s, "l5_e": l5_e, "l3_s": l3_s, "l3_e": l3_e,
                    "l5_model": m5, "l3_model": m3, "avg_ltr_div": 0.5 * (d5 + d3),
                })

    # Cap global pool per model to 400 deterministic copies for fast pickling across workers
    rng_cap = random.Random(int(params.get("random_seed", 42)))
    ltr_pool_global_cap = {}
    for mod, lst in ltr_pool_global.items():
        ltr_pool_global_cap[mod] = lst if len(lst) <= 400 else rng_cap.sample(lst, 400)

    tie_half = bool(params.get("enable_v071_a4_rbm_tie_half", False))
    tie_credit = float(params.get("a4_rbm_tie_credit", 0.5)) if tie_half else 0.0
    a4_tasks = [
        (c, comp_by_c[c], dict(ltr_pool_chrom[c]), ltr_pool_global_cap, fasta_path, int(params.get("random_seed", 42)) + idx, tie_half, tie_credit)
        for idx, c in enumerate(target_chroms) if comp_by_c.get(c)
    ]
    a4_raw = []
    for res in run_bounded_pool(
        _a4_worker, a4_tasks, "self_audit_a4_ltr",
        requested_workers=min(workers, 2) if len(a4_tasks) > 3 else workers,
        est_mem_per_worker_gib=1.6, watchdog=watchdog,
    ):
        a4_raw.extend(res)

    df_a4_raw = pd.DataFrame(a4_raw) if a4_raw else pd.DataFrame(columns=["tier", "same_model", "obs_id", "null_id", "paired_diff", "n_distractors", "is_rbm", "is_rbm_tie", "rbm_score"])
    a4_rows = []
    for t_lbl, mask in [
        ("ALL", np.ones(len(df_a4_raw), dtype=bool)),
        ("T1_T3", df_a4_raw["tier"].isin(["T1", "T2", "T3"]).values if len(df_a4_raw) else np.zeros(0, dtype=bool)),
        ("T1", (df_a4_raw["tier"].values == "T1") if len(df_a4_raw) else np.zeros(0, dtype=bool)),
        ("T2", (df_a4_raw["tier"].values == "T2") if len(df_a4_raw) else np.zeros(0, dtype=bool)),
        ("T3", (df_a4_raw["tier"].values == "T3") if len(df_a4_raw) else np.zeros(0, dtype=bool)),
        ("T4", (df_a4_raw["tier"].values == "T4") if len(df_a4_raw) else np.zeros(0, dtype=bool)),
    ]:
        sub = df_a4_raw[mask]
        sm = sub[sub["same_model"] & sub["obs_id"].notna()] if len(sub) else sub
        pd_v = sm["paired_diff"].dropna() if len(sm) else pd.Series(dtype=float)
        rb = sm[sm["n_distractors"] > 0] if len(sm) else sm
        rb_strict_k = int(rb["is_rbm"].sum()) if len(rb) else 0
        rb_tie_k = int(rb["is_rbm_tie"].sum()) if (len(rb) and "is_rbm_tie" in rb.columns) else 0
        rb_n = len(rb)
        if tie_half:
            rb_k_eff = round(float(rb["rbm_score"].sum()), 4) if len(rb) else 0.0
            rb_lo, rb_hi = clopper_pearson_ci(rb_k_eff, rb_n)
            row_a4 = {
                "chroms": chroms_str, "tier": t_lbl,
                "n_complete": len(sub), "n_same_ltr_model": len(sm),
                "obs_id_median": round(float(sm["obs_id"].median()), 3) if len(sm) else float("nan"),
                "null_id_median": round(float(sm["null_id"].dropna().median()), 3) if len(sm["null_id"].dropna()) else float("nan"),
                "paired_diff_median": round(float(pd_v.median()), 3) if len(pd_v) else float("nan"),
                "paired_diff_mean": round(float(pd_v.mean()), 3) if len(pd_v) else float("nan"),
                "rbm_ge1_n": rb_n, "rbm_ge1_k": rb_k_eff,
                "rbm_strict_k": rb_strict_k, "rbm_tie_k": rb_tie_k, "rbm_tie_credit": tie_credit,
                "rbm_ge1_rate": round(rb_k_eff / rb_n, 4) if rb_n > 0 else float("nan"),
                "rbm_cp_lo95": rb_lo, "rbm_cp_hi95": rb_hi,
            }
        else:
            rb_lo, rb_hi = clopper_pearson_ci(rb_strict_k, rb_n)
            row_a4 = {
                "chroms": chroms_str, "tier": t_lbl,
                "n_complete": len(sub), "n_same_ltr_model": len(sm),
                "obs_id_median": round(float(sm["obs_id"].median()), 3) if len(sm) else float("nan"),
                "null_id_median": round(float(sm["null_id"].dropna().median()), 3) if len(sm["null_id"].dropna()) else float("nan"),
                "paired_diff_median": round(float(pd_v.median()), 3) if len(pd_v) else float("nan"),
                "paired_diff_mean": round(float(pd_v.mean()), 3) if len(pd_v) else float("nan"),
                "rbm_ge1_n": rb_n, "rbm_ge1_k": rb_strict_k,
                "rbm_ge1_rate": round(rb_strict_k / rb_n, 4) if rb_n > 0 else float("nan"),
                "rbm_cp_lo95": rb_lo, "rbm_cp_hi95": rb_hi,
            }
        a4_rows.append(row_a4)
    df_ltr = pd.DataFrame(a4_rows)
    atomic_write_tsv(df_ltr, os.path.join(audit_dir, "a4_ltr_concordance.tsv"))

    # --- A5: Breakpoint hotspot index ---
    df_hot = compute_a5_hotspots(erv_by_chrom, target_chroms)
    atomic_write_tsv(df_hot, os.path.join(audit_dir, "a5_hotspot_by_model.tsv"))

    # --- A6: Run status (PASS / DEGRADED / UNCALIBRATED) ---
    n_min_sg = int(params.get("a6_n_min_seam_group", 100))
    n_min_term = int(params.get("a6_n_min_term", 60))
    n_min_tsd = int(params.get("a6_n_min_tsd_elig", 50))
    n_min_ltr = int(params.get("a6_n_min_ltr_pairs", 50))
    fdr_max = float(params.get("a6_fdr_max", 0.05))
    tsd_fdr_max = float(params.get("a6_tsd_t1_fdr_max", 0.15))
    ltr_rbm_min = float(params.get("a6_ltr_t1_rbm_min", 0.75))

    reasons_uncal, reasons_deg = [], []
    b_sub = df_bins[df_bins["score_bin"] == "ALL_POS"] if len(df_bins) else df_bins
    min_grp_n = int(b_sub["n_same"].min()) if len(b_sub) == 3 else 0
    if len(b_sub) < 3 or min_grp_n < n_min_sg:
        reasons_uncal.append(f"A2:seam_group_n<{n_min_sg}(min={min_grp_n})")

    # Always compute raw pre-demotion A2 hidden-subpop counts as information
    t_sub_raw = df_terms[(df_terms["scope"] == "healthy_bins_only") & (df_terms["seam_grp"] != "ALL") & (df_terms["n_same"] >= n_min_term)] if len(df_terms) else df_terms
    t_fail_pt_raw = t_sub_raw[t_sub_raw["fdr_est"] > fdr_max] if len(t_sub_raw) else t_sub_raw
    t_fail_u95_raw = t_sub_raw[t_sub_raw["fdr_u95"] > fdr_max] if len(t_sub_raw) else t_sub_raw
    n_hid_pt_raw, n_hid_u95_raw = int(len(t_fail_pt_raw)), int(len(t_fail_u95_raw))

    if a6_post_on and df_terms_post is not None:
        t_sub_eval = df_terms_post[(df_terms_post["scope"] == "healthy_bins_only") & (df_terms_post["seam_grp"] != "ALL") & (df_terms_post["n_same"] >= n_min_term)] if len(df_terms_post) else df_terms_post
        t_fail_pt = t_sub_eval[t_sub_eval["fdr_est"] > fdr_max] if len(t_sub_eval) else t_sub_eval
        t_fail_u95 = t_sub_eval[t_sub_eval["fdr_u95"] > fdr_max] if len(t_sub_eval) else t_sub_eval
        n_hid_pt_post, n_hid_u95_post = int(len(t_fail_pt)), int(len(t_fail_u95))
        if n_hid_pt_post > 0:
            top_bad = ", ".join(f"{r.seam_grp}:{r.term}({r.fdr_est*100:.1f}%,u95={r.fdr_u95*100:.1f}%,n={r.n_same})" for r in t_fail_pt.sort_values("fdr_est", ascending=False).head(4).itertuples(index=False))
            reasons_deg.append(f"A2_post_T1_T3:hidden_subpop_point>5pct[{n_hid_pt_post}]({top_bad})")
        elif n_hid_u95_post > 0:
            top_bad = ", ".join(f"{r.seam_grp}:{r.term}({r.fdr_est*100:.1f}%,u95={r.fdr_u95*100:.1f}%,n={r.n_same})" for r in t_fail_u95.sort_values("fdr_u95", ascending=False).head(4).itertuples(index=False))
            reasons_deg.append(f"A2_post_T1_T3:hidden_subpop_u95>5pct[{n_hid_u95_post}]({top_bad})")
    else:
        n_hid_pt_post, n_hid_u95_post = None, None
        if n_hid_pt_raw > 0:
            top_bad = ", ".join(f"{r.seam_grp}:{r.term}({r.fdr_est*100:.1f}%,u95={r.fdr_u95*100:.1f}%,n={r.n_same})" for r in t_fail_pt_raw.sort_values("fdr_est", ascending=False).head(4).itertuples(index=False))
            reasons_deg.append(f"A2:hidden_subpop_point>5pct[{n_hid_pt_raw}]({top_bad})")
        elif n_hid_u95_raw > 0:
            top_bad = ", ".join(f"{r.seam_grp}:{r.term}({r.fdr_est*100:.1f}%,u95={r.fdr_u95*100:.1f}%,n={r.n_same})" for r in t_fail_u95_raw.sort_values("fdr_u95", ascending=False).head(4).itertuples(index=False))
            reasons_deg.append(f"A2:hidden_subpop_u95>5pct[{n_hid_u95_raw}]({top_bad})")

    # A3 check on 5LTR-int-3LTR eligible_low_wear + solo_LTR active_t1_rule
    tsd_all = df_tsd_k[(df_tsd_k["structure"] == "5LTR-int-3LTR") & (df_tsd_k["tier_group"] == "eligible_low_wear") & (df_tsd_k["test_type"] == "engine_fam_tight") & (df_tsd_k["k_fam"].astype(str) == "ALL")] if len(df_tsd_k) else df_tsd_k
    tsd_k_sub = df_tsd_k[(df_tsd_k["structure"] == "5LTR-int-3LTR") & (df_tsd_k["tier_group"] == "eligible_low_wear") & (df_tsd_k["test_type"] == "engine_fam_tight") & (df_tsd_k["k_fam"].astype(str) != "ALL")] if len(df_tsd_k) else df_tsd_k
    solo_t1_row = df_tsd_k[(df_tsd_k["structure"] == "solo_LTR") & (df_tsd_k["tier_group"] == "eligible_nonT4_low_wear") & (df_tsd_k["test_type"] == "active_t1_rule") & (df_tsd_k["k_fam"].astype(str) == "ALL")] if len(df_tsd_k) else df_tsd_k

    tsd_n_tot = int(tsd_all["n_elem"].iloc[0]) if len(tsd_all) else 0
    tsd_mix_all = float(tsd_all["implied_fdr_mixture"].iloc[0]) if len(tsd_all) else float("nan")
    tsd_null_all = float(tsd_all["null_rate"].iloc[0]) if len(tsd_all) else float("nan")
    solo_t1_fdr = float(solo_t1_row["implied_fdr_mixture"].iloc[0]) if len(solo_t1_row) else float("nan")

    if tsd_n_tot < n_min_tsd:
        reasons_uncal.append(f"A3:tsd_elig_n<{n_min_tsd}({tsd_n_tot})")
    else:
        if not math.isnan(tsd_mix_all) and tsd_mix_all > tsd_fdr_max:
            reasons_deg.append(f"A3:complete_tsd_fdr={tsd_mix_all*100:.1f}%>{tsd_fdr_max*100:.0f}%")
        for r in tsd_k_sub.itertuples(index=False):
            if r.n_elem >= n_min_tsd and not math.isnan(r.implied_fdr_mixture) and r.implied_fdr_mixture > tsd_fdr_max:
                reasons_deg.append(f"A3:k={r.k_fam}_tsd_fdr={r.implied_fdr_mixture*100:.1f}%>{tsd_fdr_max*100:.0f}%(n={r.n_elem})")

    ltr_t1 = df_ltr[df_ltr["tier"] == "T1"] if len(df_ltr) else df_ltr
    ltr_t13 = df_ltr[df_ltr["tier"] == "T1_T3"] if len(df_ltr) else df_ltr
    ltr_t3 = df_ltr[df_ltr["tier"] == "T3"] if len(df_ltr) else df_ltr
    n_ltr_t13 = int(ltr_t13["n_same_ltr_model"].iloc[0]) if len(ltr_t13) else 0
    t1_rbm = float(ltr_t1["rbm_ge1_rate"].iloc[0]) if len(ltr_t1) else float("nan")
    t1_diff = float(ltr_t1["paired_diff_median"].iloc[0]) if len(ltr_t1) else float("nan")
    t3_diff = float(ltr_t3["paired_diff_median"].iloc[0]) if len(ltr_t3) else float("nan")

    if n_ltr_t13 < n_min_ltr:
        reasons_uncal.append(f"A4:ltr_pairs_T1_T3<{n_min_ltr}({n_ltr_t13})")
    else:
        if not math.isnan(t1_rbm) and t1_rbm < ltr_rbm_min:
            reasons_deg.append(f"A4:T1_RBM={t1_rbm*100:.1f}%<{ltr_rbm_min*100:.0f}%")
        if not math.isnan(t1_diff) and t1_diff <= 0.0:
            reasons_deg.append(f"A4:T1_paired_diff_med={t1_diff:.2f}<=0")
        if not math.isnan(t3_diff) and t3_diff <= 0.0:
            reasons_deg.append(f"A4:T3_paired_diff_med={t3_diff:.2f}<=0")

    status = "UNCALIBRATED" if reasons_uncal else ("DEGRADED" if reasons_deg else "PASS")
    status_row = {
        "run_status": status,
        "chroms": chroms_str,
        "align_layer_present": bool(input_contract.get("align_layer_present", False)),
        "optional_layers_present": input_contract.get("present_layers_csv", ""),
        "a2_min_seam_grp_n": min_grp_n,
        "a2_hidden_subpop_point_gt5_ge60": n_hid_pt_raw,
        "a2_hidden_subpop_u95_gt5_ge60": n_hid_u95_raw,
        "per_term_demotion_enabled": bool(params.get("enable_v07_per_term_demotion", False)),
        "per_term_flagged_cells_n": demotion_summary["n_flagged_cells"] if demotion_summary else len(a2_res["flagged_cells"]),
        "per_term_t3_demoted_n": demotion_summary["n_t3_demoted_to_t4"] if demotion_summary else 0,
        "a3_5ltr_int_3ltr_elig_n": tsd_n_tot,
        "a3_complete_null_rate": round(tsd_null_all, 4) if not math.isnan(tsd_null_all) else float("nan"),
        "a3_complete_tsd_fdr_mix": round(tsd_mix_all, 4) if not math.isnan(tsd_mix_all) else float("nan"),
        "a3_solo_t1_fdr_mix": round(solo_t1_fdr, 4) if not math.isnan(solo_t1_fdr) else float("nan"),
        "a4_t1_t3_n": n_ltr_t13,
        "a4_t1_rbm_rate": round(t1_rbm, 4) if not math.isnan(t1_rbm) else float("nan"),
        "a4_t1_paired_diff_med": round(t1_diff, 3) if not math.isnan(t1_diff) else float("nan"),
        "a4_t3_paired_diff_med": round(t3_diff, 3) if not math.isnan(t3_diff) else float("nan"),
        "a5_models_profiled": int(len(df_hot)),
        "a5_top_hotspot_model": str(df_hot.sort_values("peak_to_mean", ascending=False)["model"].iloc[0]) if len(df_hot) else "",
        "a5_top_hotspot_peak_to_mean": float(df_hot["peak_to_mean"].max()) if len(df_hot) else float("nan"),
        "uncalibrated_reasons": "; ".join(reasons_uncal) if reasons_uncal else "none",
        "degraded_reasons": "; ".join(reasons_deg) if reasons_deg else "none",
        "self_audit_runtime_s": round(time.time() - t0, 2),
    }
    if a6_post_on:
        status_row["a2_post_demotion_t1_t3_hidden_point_gt5_ge60"] = n_hid_pt_post
        status_row["a2_post_demotion_t1_t3_hidden_u95_gt5_ge60"] = n_hid_u95_post
    if params.get("enable_v071_uncalibrated_cells", False):
        status_row["per_term_uncalibrated_cells_n"] = demotion_summary.get("n_uncalibrated_cells", len(a2_res.get("uncalibrated_cells", {}))) if demotion_summary else len(a2_res.get("uncalibrated_cells", {}))
    if tie_half:
        status_row["a4_rbm_tie_credit"] = tie_credit
    atomic_write_tsv(pd.DataFrame([status_row]), os.path.join(audit_dir, "run_status.tsv"))
    status_json = {
        "source_provenance": SOURCE_PROVENANCE,
        "input_contract": input_contract,
        "run_status": status_row,
        "per_term_demotion": demotion_summary or {},
    }
    atomic_write_json(status_json, os.path.join(audit_dir, "run_status.json"))
    return status_row
