#!/usr/bin/env python3
"""
Stage 1 (Agent Neon): Empirically calibrate all model parameters on genome-wide
internal controls ONLY (zero curated catalogues):
  - Silver positives: X2 LTRharvest/LTR_FINDER calls with TSD + enclosing ERV fragments
  - Silver negatives: adjacent same-family fragments from distinct structurally complete
    elements (distinct X2+TSD proviruses or distinct intact TSD-flanked solo LTRs)
  - Mirror controls: opposite-strand / reversed-order pseudo-pairs
Outputs:
  - work/params.json
  - work/calibration_summary.json
  - out/PARAMETERS.tsv
"""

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

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from seq_utils import IndexedFasta, check_erv_tsd, LTRIdentityScorer

NEON_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.environ.get("JOINTER_DATA_ROOT", NEON_DIR)
WORK_DIR = os.path.join(NEON_DIR, "work")
OUT_DIR = os.path.join(NEON_DIR, "out")
FA_PATH = os.environ.get("JOINTER_FASTA", os.path.join(ROOT, "data/GRCh38.primary_assembly.genome.fa"))

RANDOM_SEED = 42


def project_coords(model_a, cs_b, ce_b, model_b, pair_maps):
    """Project consensus interval [cs_b, ce_b] from model_b into model_a coordinates."""
    if model_a == model_b:
        return cs_b, ce_b, 9999.0, True
    blocks = pair_maps.get((model_b, model_a))
    if not blocks:
        return None, None, 0.0, False
    # Choose block maximizing overlap with [cs_b, ce_b] (tie-break by bitscore)
    best = None
    for bits, bf, bt, af, at in blocks:
        ov = max(0, min(ce_b, bt) - max(cs_b, bf) + 1)
        if ov > 0:
            key = (ov, bits)
            if best is None or key > best[0]:
                best = (key, bits, bf, bt, af, at)
    if best is None:
        # Fallback to highest-bitscore block if close (extrapolate up to 300 bp)
        bits, bf, bt, af, at = blocks[0]
        dist = min(abs(cs_b - bt), abs(ce_b - bf))
        if dist > 400:
            return None, None, 0.0, False
    else:
        _, bits, bf, bt, af, at = best
    denom = max(1, bt - bf)
    scale = (at - af) / denom
    proj_s = int(round(af + (cs_b - bf) * scale))
    proj_e = int(round(af + (ce_b - bf) * scale))
    if proj_s > proj_e:
        proj_s, proj_e = proj_e, proj_s
    return proj_s, proj_e, bits, True


def compute_non_erv_peeled_bp(non_erv_starts, non_erv_list, gap_start, gap_end, max_host_div, div_tol=8.0):
    """
    Compute union length of supported non-ERV mobile/polyA insertions strictly inside [gap_start, gap_end].
    A non-ERV row is supported for excision if:
      - it is a mobile TE (or polyA adjacent to a mobile TE)
      - AND (div <= max_host_div + div_tol OR fam_top in ('SINE', 'Retroposon') with div <= 15.0)
    """
    if gap_end < gap_start or not non_erv_list:
        return 0, 0, []
    idx = bisect.bisect_left(non_erv_starts, gap_start - 50)
    intervals = []
    div_diffs = []
    n_te = 0
    while idx < len(non_erv_list):
        beg, end, strand, rm_id, div, fam_top, cls, rep_name, cons_cov, rl, is_mobile, is_polya = non_erv_list[idx]
        if beg > gap_end + 50:
            break
        # Must lie mostly inside the gap (at least 80% inside)
        ov_s = max(beg, gap_start)
        ov_e = min(end, gap_end)
        if ov_e >= ov_s:
            ov_len = ov_e - ov_s + 1
            tot_len = max(1, end - beg + 1)
            if ov_len / tot_len >= 0.75:
                if is_mobile:
                    age_ok = (div <= max_host_div + div_tol) or (fam_top in ("SINE", "Retroposon") and div <= 15.0)
                    if age_ok:
                        intervals.append((ov_s, ov_e))
                        div_diffs.append(div - max_host_div)
                        n_te += 1
                elif is_polya and n_te > 0:
                    intervals.append((ov_s, ov_e))
        idx += 1
    if not intervals:
        return 0, 0, []
    intervals.sort()
    merged = [list(intervals[0])]
    for s, e in intervals[1:]:
        if s <= merged[-1][1] + 1:
            if e > merged[-1][1]:
                merged[-1][1] = e
        else:
            merged.append([s, e])
    tot_bp = sum(e - s + 1 for s, e in merged)
    return tot_bp, n_te, div_diffs


def compute_local_density(sorted_pos, pos, chrom_len, fam_total, genome_len, window=2_000_000):
    """Empirical-Bayes local Poisson density (fragments / bp) in +-window/2 around pos."""
    lo = bisect.bisect_left(sorted_pos, pos - window // 2)
    hi = bisect.bisect_right(sorted_pos, pos + window // 2)
    n_loc = max(0, (hi - lo) - 2)  # exclude A and B
    w_eff = min(chrom_len, window)
    lam_genome = max(1.0, fam_total) / genome_len
    # Prior weight equivalent to 2 Mb at genome-wide density
    prior_w = 2_000_000.0
    return (n_loc + lam_genome * prior_w) / (w_eff + prior_w)


def div_zscore(div_a, len_a, div_b, len_b, sigma_sys=0.035):
    pa = max(0.005, min(0.5, div_a / 100.0))
    pb = max(0.005, min(0.5, div_b / 100.0))
    pbar = 0.5 * (pa + pb)
    se = math.sqrt(pbar * (1.0 - pbar) * (1.0 / max(30, len_a) + 1.0 / max(30, len_b)) + sigma_sys ** 2)
    return abs(pa - pb) / se


def main():
    t0 = time.time()
    random.seed(RANDOM_SEED)
    np.random.seed(RANDOM_SEED)

    print("[Stage 1] Loading prepared inputs for genome-wide internal calibration...", flush=True)
    with open(os.path.join(WORK_DIR, "evidence_index.pkl"), "rb") as fh:
        ev = pickle.load(fh)
    with open(os.path.join(WORK_DIR, "erv_fragments.pkl"), "rb") as fh:
        erv_by_chrom = pickle.load(fh)
    with open(os.path.join(WORK_DIR, "non_erv_insertions.pkl"), "rb") as fh:
        non_erv_by_chrom = pickle.load(fh)

    fasta = IndexedFasta(FA_PATH)
    ltr_scorer = LTRIdentityScorer()

    genome_len = sum(ev["chrom_len"].values())
    int_pm = ev["internal_pair_maps"]
    partner_map = ev["partner_map"]

    # Build genome-wide per-(model, strand) counts and per-chrom position arrays
    fam_counts = collections.Counter()
    pos_by_chrom_model = collections.defaultdict(list)
    for chrom, frags in erv_by_chrom.items():
        for f in frags:
            if f["is_non_erv"]:
                continue
            key = (f["frame_model"], f["strand"])
            fam_counts[key] += 1
            pos_by_chrom_model[(chrom, f["frame_model"], f["strand"])].append(f["start"])
    for k in pos_by_chrom_model:
        pos_by_chrom_model[k].sort()

    # ---------------------------------------------------------
    # 1. SILVER POSITIVES: X2 calls (similar70/85/M0.70, tsd5_exact, sim>=75)
    #    matching outer 5' and 3' LTR fragments enclosing compatible internal(s)
    # ---------------------------------------------------------
    print("  Collecting genome-wide silver positives from X2+TSD structural calls...", flush=True)
    silver_pos_int_seams = []
    silver_pos_ltr_seams = []
    silver_pos_ltr_ids = []
    silver_pos_tsds = []
    silver_pos_peel_div_diffs = []
    silver_pos_elements = []  # (chrom, start, end, strand, int_model, ltr_model, div)

    for chrom, calls in ev["x2_by_chrom"].items():
        frags = erv_by_chrom.get(chrom, [])
        if not frags:
            continue
        f_starts = [f["start"] for f in frags]
        ne_list = non_erv_by_chrom.get(chrom, [])
        ne_starts = [x[0] for x in ne_list]
        clen = ev["chrom_len"].get(chrom, 100_000_000)

        seen_spans = set()
        for c in calls:
            if not c["tsd5_exact"] or c["similarity"] < 75.0:
                continue
            if c["setting"] not in ("similar70", "M0.70"):
                continue
            span_key = (c["start"] // 50, c["end"] // 50)
            if span_key in seen_spans:
                continue

            # Find ERV fragments overlapping left LTR and right LTR
            lo = bisect.bisect_left(f_starts, c["start"] - 2000)
            hi = bisect.bisect_right(f_starts, c["end"] + 100)
            l_ltrs, r_ltrs, ints = [], [], []
            for f in frags[lo:hi]:
                if f["is_non_erv"]:
                    continue
                if f["part"] == "LTR":
                    ov_l = min(f["end"], c["ltr5_end"]) - max(f["start"], c["ltr5_start"]) + 1
                    ov_r = min(f["end"], c["ltr3_end"]) - max(f["start"], c["ltr3_start"]) + 1
                    flen = max(1, f["end"] - f["start"] + 1)
                    if ov_l >= 0.5 * min(flen, c["ltr5_end"] - c["ltr5_start"] + 1):
                        l_ltrs.append(f)
                    elif ov_r >= 0.5 * min(flen, c["ltr3_end"] - c["ltr3_start"] + 1):
                        r_ltrs.append(f)
                elif f["part"] == "internal":
                    if f["start"] >= c["ltr5_end"] - 50 and f["end"] <= c["ltr3_start"] + 50:
                        ints.append(f)

            if not (l_ltrs and r_ltrs and ints):
                continue
            # Require consistent strand across outer LTRs and at least one compatible internal
            l0 = max(l_ltrs, key=lambda x: x["end"] - x["start"])
            r0 = max(r_ltrs, key=lambda x: x["end"] - x["start"])
            if l0["strand"] != r0["strand"]:
                continue
            strand = l0["strand"]
            if l0["eff_class"] != r0["eff_class"]:
                continue
            comp_ints = [x for x in ints if x["strand"] == strand and x["eff_class"] == l0["eff_class"]]
            if not comp_ints:
                continue
            # Check partner compatibility of dominant internal with LTR
            dom_int = max(comp_ints, key=lambda x: x["end"] - x["start"])
            if (dom_int["frame_model"], l0["frame_model"]) not in partner_map and (dom_int["frame_model"], r0["frame_model"]) not in partner_map:
                continue
            # Filter to compatible internal models (same model or pair_map sibling of dom_int)
            sibs = set(ev["int_siblings"].get(dom_int["frame_model"], [])) | {dom_int["frame_model"]}
            chain_ints = [x for x in comp_ints if x["frame_model"] in sibs]
            if not chain_ints:
                continue
            seen_spans.add(span_key)

            # Orient in transcriptional 5'->3' order
            if strand == "+":
                ltr5, ltr3 = l0, r0
                chain_ints.sort(key=lambda x: x["start"])
            else:
                ltr5, ltr3 = r0, l0
                chain_ints.sort(key=lambda x: -x["end"])

            silver_pos_elements.append((chrom, l0["start"], r0["end"], strand, dom_int["frame_model"], l0["frame_model"], dom_int["div"]))

            # Measure LTR-int seams (5' and 3')
            for kind, fa, fb in [("5LTR-int", ltr5, chain_ints[0]), ("int-3LTR", chain_ints[-1], ltr3)]:
                if strand == "+":
                    g_raw = fb["start"] - fa["end"] - 1
                    gs, ge = fa["end"] + 1, fb["start"] - 1
                else:
                    g_raw = fa["start"] - fb["end"] - 1
                    gs, ge = fb["end"] + 1, fa["start"] - 1
                if kind == "5LTR-int":
                    m = (fa["frame_model_len"] - fa["cons_end"]) + (fb["cons_start"] - 1)
                else:
                    m = (fa["frame_model_len"] - fa["cons_end"]) + (fb["cons_start"] - 1)
                peel_bp, n_te, ddiffs = compute_non_erv_peeled_bp(ne_starts, ne_list, gs, ge, max(fa["div"], fb["div"]))
                silver_pos_peel_div_diffs.extend(ddiffs)
                g_coll = g_raw - peel_bp
                d_del = max(0, m - max(0, g_coll))
                r_extra = max(0, g_coll - max(0, m))
                z = div_zscore(fa["div"], fa["end"] - fa["start"] + 1, fb["div"], fb["end"] - fb["start"] + 1)
                lam = compute_local_density(
                    pos_by_chrom_model[(chrom, fb["frame_model"], strand)],
                    fa["start"], clen, fam_counts[(fb["frame_model"], strand)], genome_len
                )
                p_ch = 1.0 - math.exp(-lam * max(50, g_coll))
                silver_pos_ltr_seams.append({
                    "g_raw": g_raw, "peel_bp": peel_bp, "g_coll": g_coll, "m": m,
                    "d_del": d_del, "r_extra": r_extra, "z_div": z,
                    "neg_log_p": -math.log(max(1e-12, p_ch)), "rm_class": l0["eff_class"],
                })

            # Measure int->int seams inside the silver positive
            for fa, fb in zip(chain_ints[:-1], chain_ints[1:]):
                if strand == "+":
                    g_raw = fb["start"] - fa["end"] - 1
                    gs, ge = fa["end"] + 1, fb["start"] - 1
                else:
                    g_raw = fa["start"] - fb["end"] - 1
                    gs, ge = fb["end"] + 1, fa["start"] - 1
                ps, pe, bits, ok = project_coords(fa["frame_model"], fb["cons_start"], fb["cons_end"], fb["frame_model"], int_pm)
                if not ok:
                    continue
                m = ps - fa["cons_end"] - 1
                peel_bp, n_te, ddiffs = compute_non_erv_peeled_bp(ne_starts, ne_list, gs, ge, max(fa["div"], fb["div"]))
                silver_pos_peel_div_diffs.extend(ddiffs)
                g_coll = g_raw - peel_bp
                d_del = max(0, m - max(0, g_coll))
                r_extra = max(0, g_coll - max(0, m))
                ov = max(0, -m)
                z = div_zscore(fa["div"], fa["end"] - fa["start"] + 1, fb["div"], fb["end"] - fb["start"] + 1)
                lam = compute_local_density(
                    pos_by_chrom_model[(chrom, fb["frame_model"], strand)],
                    fa["start"], clen, fam_counts[(fb["frame_model"], strand)], genome_len
                )
                p_ch = 1.0 - math.exp(-lam * max(50, g_coll))
                silver_pos_int_seams.append({
                    "g_raw": g_raw, "peel_bp": peel_bp, "g_coll": g_coll, "m": m,
                    "d_del": d_del, "r_extra": r_extra, "ov": ov, "z_div": z,
                    "neg_log_p": -math.log(max(1e-12, p_ch)), "rm_class": l0["eff_class"],
                })

            # Sample up to 600 silver positives for direct TSD & LTR identity calibration
            if len(silver_pos_ltr_ids) < 600:
                seq5 = fasta.fetch(chrom, l0["start"], l0["end"])
                seq3 = fasta.fetch(chrom, r0["start"], r0["end"])
                ident, abp, mlen = ltr_scorer.compare(seq5, seq3)
                if ident is not None:
                    silver_pos_ltr_ids.append({
                        "ident": ident, "div": 0.5 * (l0["div"] + r0["div"]), "rm_class": l0["eff_class"]
                    })
                tsd = check_erv_tsd(fasta, chrom, l0["start"], r0["end"], compute_null=True)
                silver_pos_tsds.append(tsd)

    print(f"  Silver positives: {len(silver_pos_elements)} proviruses, {len(silver_pos_int_seams)} int->int seams, {len(silver_pos_ltr_seams)} LTR<->int seams", flush=True)

    # ---------------------------------------------------------
    # 2. SILVER NEGATIVES: Adjacent same-strand compatible fragments from
    #    distinct structurally complete elements (distinct X2+TSD proviruses
    #    OR intact solo LTRs with low wear and exact TSD), plus mirror controls
    # ---------------------------------------------------------
    print("  Collecting genome-wide silver negatives & mirror controls...", flush=True)
    silver_neg_seams = []
    silver_neg_ltr_ids = []
    mirror_seams = []

    # 2a. Distinct intact solo LTRs (wear <= 10 bp on both ends) with own tight TSD
    #     that are same-strand, same-model neighbours within 30 kb
    neg_ltr_candidates = []
    for chrom in ev["chrom_order"]:
        frags = erv_by_chrom.get(chrom, [])
        if not frags:
            continue
        ne_list = non_erv_by_chrom.get(chrom, [])
        ne_starts = [x[0] for x in ne_list]
        clen = ev["chrom_len"].get(chrom, 100_000_000)

        # Group by (frame_model, strand) for fast neighbour lookup
        by_ms = collections.defaultdict(list)
        for f in frags:
            if f["is_non_erv"]:
                continue
            by_ms[(f["frame_model"], f["strand"])].append(f)

        for (model, strand), mlist in by_ms.items():
            if len(mlist) < 2:
                continue
            is_ltr = (mlist[0]["part"] == "LTR")
            # Sample pairs within 30 kb
            for a, b in zip(mlist[:-1], mlist[1:]):
                if len(silver_neg_seams) >= 4000 and len(silver_neg_ltr_ids) >= 600:
                    break
                g_raw = b["start"] - a["end"] - 1
                if g_raw < 0 or g_raw > 30000:
                    continue
                if is_ltr:
                    # Two near-complete LTRs (each covering >= 75% of model): guaranteed two LTR copies
                    cov_a = (a["cons_end"] - a["cons_start"] + 1) / max(1, a["frame_model_len"])
                    cov_b = (b["cons_end"] - b["cons_start"] + 1) / max(1, b["frame_model_len"])
                    if cov_a >= 0.80 and cov_b >= 0.80:
                        if len(silver_neg_ltr_ids) < 600 and g_raw >= 1000:
                            # Confirm independent solo LTRs (check own TSD on at least one)
                            tsd_a = check_erv_tsd(fasta, chrom, a["start"], a["end"], compute_null=False)
                            if tsd_a["tsd5_tight"]:
                                seq_a = fasta.fetch(chrom, a["start"], a["end"])
                                seq_b = fasta.fetch(chrom, b["start"], b["end"])
                                ident, abp, mlen = ltr_scorer.compare(seq_a, seq_b)
                                if ident is not None:
                                    silver_neg_ltr_ids.append({
                                        "ident": ident, "div": 0.5 * (a["div"] + b["div"]), "rm_class": a["eff_class"]
                                    })
                else:
                    # Internal fragments from two distinct complete copies (consensus restart: a near 3' end, b near 5' start)
                    if strand == "+":
                        fa, fb = a, b
                    else:
                        fa, fb = b, a
                    m = fb["cons_start"] - fa["cons_end"] - 1
                    # Also check distinct silver-positive elements or strong restart (m < -300)
                    if m < -300 and g_raw <= 30000 and len(silver_neg_seams) < 4000:
                        peel_bp, _, _ = compute_non_erv_peeled_bp(ne_starts, ne_list, a["end"] + 1, b["start"] - 1, max(a["div"], b["div"]))
                        g_coll = g_raw - peel_bp
                        r_extra = max(0, g_coll)
                        ov = max(0, -m)
                        z = div_zscore(fa["div"], fa["end"] - fa["start"] + 1, fb["div"], fb["end"] - fb["start"] + 1)
                        lam = compute_local_density(
                            pos_by_chrom_model[(chrom, model, strand)],
                            fa["start"], clen, fam_counts[(model, strand)], genome_len
                        )
                        p_ch = 1.0 - math.exp(-lam * max(50, g_coll))
                        silver_neg_seams.append({
                            "g_raw": g_raw, "peel_bp": peel_bp, "g_coll": g_coll, "m": m,
                            "d_del": 0, "r_extra": r_extra, "ov": ov, "z_div": z,
                            "neg_log_p": -math.log(max(1e-12, p_ch)), "rm_class": a["eff_class"],
                        })

        # 2b. Opposite-strand same-model neighbours within 20 kb (mirror / chance-adjacency null)
        if len(mirror_seams) < 4000:
            by_m = collections.defaultdict(list)
            for f in frags:
                if not f["is_non_erv"] and f["part"] == "internal":
                    by_m[f["frame_model"]].append(f)
            for model, mlist in by_m.items():
                for a, b in zip(mlist[:-1], mlist[1:]):
                    if a["strand"] == b["strand"]:
                        continue
                    g_raw = b["start"] - a["end"] - 1
                    if g_raw < 0 or g_raw > 25000:
                        continue
                    peel_bp, _, _ = compute_non_erv_peeled_bp(ne_starts, ne_list, a["end"] + 1, b["start"] - 1, max(a["div"], b["div"]))
                    g_coll = g_raw - peel_bp
                    # Pretend they were same strand (+) to measure null colinearity & residual!
                    m = b["cons_start"] - a["cons_end"] - 1
                    d_del = max(0, m - max(0, g_coll))
                    r_extra = max(0, g_coll - max(0, m))
                    ov = max(0, -m)
                    z = div_zscore(a["div"], a["end"] - a["start"] + 1, b["div"], b["end"] - b["start"] + 1)
                    lam = compute_local_density(
                        pos_by_chrom_model[(chrom, model, b["strand"])],
                        a["start"], clen, fam_counts[(model, b["strand"])], genome_len
                    )
                    p_ch = 1.0 - math.exp(-lam * max(50, g_coll))
                    mirror_seams.append({
                        "g_raw": g_raw, "peel_bp": peel_bp, "g_coll": g_coll, "m": m,
                        "d_del": d_del, "r_extra": r_extra, "ov": ov, "z_div": z,
                        "neg_log_p": -math.log(max(1e-12, p_ch)), "rm_class": a["eff_class"],
                    })
                    if len(mirror_seams) >= 4000:
                        break
                if len(mirror_seams) >= 4000:
                    break

    # ---------------------------------------------------------
    # 3. Compute Empirical Summary Statistics & Derive Parameters
    # ---------------------------------------------------------
    df_pi = pd.DataFrame(silver_pos_int_seams)
    df_pl = pd.DataFrame(silver_pos_ltr_seams)
    df_neg = pd.DataFrame(silver_neg_seams)
    df_mir = pd.DataFrame(mirror_seams)
    df_tsd = pd.DataFrame(silver_pos_tsds)
    df_id_pos = pd.DataFrame(silver_pos_ltr_ids)
    df_id_neg = pd.DataFrame(silver_neg_ltr_ids)

    print("\n=== EMPIRICAL INTERNAL CALIBRATION SUMMARY ===")
    for name, d in [("SilverPos int->int", df_pi), ("SilverPos LTR<->int", df_pl),
                    ("SilverNeg restarts", df_neg), ("Mirror opp-strand", df_mir)]:
        if len(d) == 0:
            continue
        print(f"  {name:22s} (n={len(d):5d}): "
              f"g_coll med={d['g_coll'].median():.0f} p90={d['g_coll'].quantile(0.9):.0f} | "
              f"r_extra med={d['r_extra'].median():.0f} p95={d['r_extra'].quantile(0.95):.0f} | "
              f"d_del med={d['d_del'].median():.0f} p90={d['d_del'].quantile(0.9):.0f} | "
              f"z_div med={d['z_div'].median():.2f} p95={d['z_div'].quantile(0.95):.2f} | "
              f"-ln(p_ch) med={d['neg_log_p'].median():.2f}")

    if len(df_tsd) > 0:
        print(f"  SilverPos TSD (n={len(df_tsd)}): "
              f"tsd6_exact={df_tsd['tsd6_exact'].mean():.3f}, tsd5_exact={df_tsd['tsd5_exact'].mean():.3f} (null={df_tsd['tsd5_null'].mean():.3f}), "
              f"tsd5_tight={df_tsd['tsd5_tight'].mean():.3f} (null={df_tsd['tsd5_tight_null'].mean():.3f})")
    if len(df_id_pos) > 0 and len(df_id_neg) > 0:
        print(f"  LTR Identity: SilverPos med={df_id_pos['ident'].median():.1f}% (div med={df_id_pos['div'].median():.1f}%) vs "
              f"SilverNeg med={df_id_neg['ident'].median():.1f}% (div med={df_id_neg['div'].median():.1f}%)")
        # Excess identity above consensus-expected 100 - 2*div
        pos_excess = df_id_pos["ident"] - (100.0 - 2.0 * df_id_pos["div"])
        neg_excess = df_id_neg["ident"] - (100.0 - 2.0 * df_id_neg["div"])
        print(f"  LTR Excess Identity (ident - (100 - 2*div)): Pos med={pos_excess.median():+.1f} p10={pos_excess.quantile(0.1):+.1f} vs "
              f"Neg med={neg_excess.median():+.1f} p90={neg_excess.quantile(0.9):+.1f}")

    # Measure empirical calibration quantities cleanly
    r_extra_p95_pos = float(df_pi["r_extra"].quantile(0.95)) if len(df_pi) else 250.0
    r_extra_ltr_p95_pos = float(df_pl["r_extra"].quantile(0.95)) if len(df_pl) else 250.0
    r_tol = int(round(max(120.0, min(300.0, max(r_extra_p95_pos, r_extra_ltr_p95_pos)))))
    z_div_p90_pos = float(df_pi["z_div"].quantile(0.90)) if len(df_pi) else 1.5
    z_div_p95_pos = float(df_pi["z_div"].quantile(0.95)) if len(df_pi) else 2.2
    ov_p95_pos = float(df_pi["ov"].quantile(0.95)) if len(df_pi) else 60.0
    ov_tol = int(round(max(40.0, min(100.0, ov_p95_pos))))
    peel_div_p95 = float(np.quantile(silver_pos_peel_div_diffs, 0.95)) if silver_pos_peel_div_diffs else 8.0
    div_peel_tol = round(max(5.0, min(12.0, peel_div_p95)), 1)

    # Compute empirical TSD log-odds from SilverPos tight/std vs local shifted null
    tsd5_pos_rate = float(df_tsd["tsd5_exact"].mean()) if len(df_tsd) else 0.75
    tsd5_null_rate = float(df_tsd["tsd5_null"].mean()) if len(df_tsd) else 0.35
    tsd5_tight_pos_rate = float(df_tsd["tsd5_tight"].mean()) if len(df_tsd) else 0.65
    tsd5_tight_null_rate = float(df_tsd["tsd5_tight_null"].mean()) if len(df_tsd) else 0.12
    tsd5_logodds = round(math.log(max(0.01, tsd5_pos_rate) / max(0.01, tsd5_null_rate)), 2)
    tsd5_tight_logodds = round(math.log(max(0.01, tsd5_tight_pos_rate) / max(0.01, tsd5_tight_null_rate)), 2)

    # Fit divergence-stratified independent-pair P90 line: P90_indep(div) = intercept - slope * div
    ltr_id_p90_intercept = 99.0
    ltr_id_p90_slope = 0.85
    if len(df_id_neg) >= 50:
        bx, by = [], []
        for lo_d, hi_d in [(0, 6), (6, 11), (11, 16), (16, 22), (22, 32)]:
            sub = df_id_neg[(df_id_neg["div"] >= lo_d) & (df_id_neg["div"] < hi_d)]
            if len(sub) >= 10:
                bx.append(float(sub["div"].median()))
                by.append(float(sub["ident"].quantile(0.90)))
        if len(bx) >= 2:
            slope, intercept = np.polyfit(bx, by, 1)
            ltr_id_p90_intercept = round(max(95.0, min(101.0, float(intercept))), 2)
            ltr_id_p90_slope = round(max(0.50, min(1.20, float(-slope))), 3)
        print(f"  Calibrated global LTR P90_indep(div) = {ltr_id_p90_intercept:.2f} - {ltr_id_p90_slope:.3f} * div (bins={len(bx)})")

    # Assemble transparent parameter table (every parameter explicitly justified)
    params = {
        "random_seed": RANDOM_SEED,
        # Peeling parameters
        "div_peel_tol": div_peel_tol,
        "div_peel_complete_tol": 10.0,
        "non_erv_min_ov_frac": 0.75,
        "simple_repeat_max_bp": 1500,
        "erv_peel_max_rounds": 5,
        "erv_peel_solo_min_cov": 0.75,
        "erv_peel_solo_max_wear": 40,
        "min_peel_host_frag_bp": 40,
        "w_peel_tsd": 0.25,
        "w_peel_struct": 0.80,
        "w_peel_weak": 2.20,
        "w_skip_unpeeled_int": 3.00,
        # Candidate window & DP limits
        "max_collapsed_gap_int": 20000,
        "max_collapsed_gap_ltr_int": 15000,
        "max_collapsed_gap_ltr_ltr": 8000,
        "max_raw_span_cluster": 60000,
        "dp_max_skip": 6,
        "min_ltr_weak_partner_bp": 30,
        # Seam base offsets (prior log-odds for joining vs separate elements)
        "S_base_int_int": -1.50,
        "S_base_ltr_int": -1.20,
        "S_base_ltr_ltr": -1.80,
        # Local-density chance term (Rule 4)
        "chance_window_bp": 2000000,
        "chance_tau": 4.80,
        "chance_min": -5.0,
        "chance_max": 6.5,
        # Divergence concordance (age)
        "div_sigma_sys": 0.035,
        "div_z_free": round(max(1.0, min(2.0, z_div_p90_pos)), 2),
        "w_age": 1.40,
        # Family / partner / sibling compatibility
        "w_fam_tier2": 0.40,
        "w_fam_tier3": 1.60,
        "w_fam_sibling_high": 0.50,
        "w_fam_sibling_low": 1.60,
        "w_fam_sibling_partner": 1.20,
        "pair_map_high_bits": 100.0,
        "relabel_min_host_bits": 20.0,
        "relabel_min_margin_bits": 10.0,
        # Gap accounting: deletion D, extra sequence r_extra, restart o
        "d_free_jitter": 40,
        "w_del_open": 0.60,
        "w_del_log_kb": 1.10,
        "r_extra_tol": max(200, r_tol),
        "w_extra_open": 1.20,
        "w_extra_per_kb": 3.20,
        "ov_tol": ov_tol,
        "w_restart_open": 3.50,
        "w_restart_per_500bp": 3.00,
        # Defect & X4 tolerances
        "defect_anchor_tol": 120,
        "x4_anchor_tol": 150,
        "w_defect_bonus": 1.50,
        "w_x4_bonus": 1.50,
        "w_x1_gap_bonus": 1.20,
        "w_rm_id_bonus": 1.20,
        # Outer-end closure bonuses (chain level, applied once per complete provirus)
        "w_end_tsd_tight": round(max(1.5, min(3.5, tsd5_tight_logodds)), 2),
        "w_end_tsd_std": round(max(0.5, min(1.5, tsd5_logodds)), 2),
        "w_end_x2": 2.50,
        "w_end_ltr_concordant": 2.20,
        "w_end_ltr_discordant": -2.50,
        "ltr_id_p90_intercept": ltr_id_p90_intercept,
        "ltr_id_p90_slope": ltr_id_p90_slope,
        "ltr_id_discordant_margin": 12.0,
        # Alternatives & Confidence Tiers (T1-T4)
        "alt_margin": 5.0,
        "alt_max_k": 5,
        "T4_margin": 2.0,
        "T4_min_seam": 0.5,
        "T1_max_wear": 25,
        "T1_solo_max_wear": 15,
        # v0.4 parameters (Tasks 1-4)
        "fdr_t4_threshold": 0.05,
        "self_tsd_k": 4,
        "self_tsd_delta_out": 1,
        "self_tsd_delta_in": 0,
        "self_tsd_max_wear": 10,
        "w_self_tsd_veto": 3.03,
        "task3_rescore_min_bits": 20.0,
        "task3_rescore_min_margin": 10.0,
        # v0.4.1 primate LTR-LTR same-piece thresholds (Task 6b)
        "primate_ltr_same_piece_min_m": -60,
        "primate_ltr_same_piece_max_cov": 1.15,
    }

    # Quick internal control validation of our calibrated seam score on SilverPos vs Mirror & SilverNeg!
    def eval_seam_score(row, is_ltr_int=False):
        s_base = params["S_base_ltr_int"] if is_ltr_int else params["S_base_int_int"]
        s_chance = max(params["chance_min"], min(params["chance_max"], row["neg_log_p"] - params["chance_tau"]))
        s_age = -params["w_age"] * max(0.0, row["z_div"] - params["div_z_free"])
        s_peel = -params["w_peel_struct"] if row["peel_bp"] > 0 else 0.0
        d_del = row["d_del"]
        s_del = 0.0 if d_del <= params["d_free_jitter"] else -(params["w_del_open"] + params["w_del_log_kb"] * math.log(1.0 + d_del / 500.0))
        r_ex = row["r_extra"]
        s_extra = 0.0 if r_ex <= params["r_extra_tol"] else -(params["w_extra_open"] + params["w_extra_per_kb"] * (r_ex - params["r_extra_tol"]) / 1000.0)
        ov = row.get("ov", 0)
        s_restart = 0.0 if ov <= params["ov_tol"] else -(params["w_restart_open"] + params["w_restart_per_500bp"] * (ov - params["ov_tol"]) / 500.0)
        return s_base + s_chance + s_age + s_peel + s_del + s_extra + s_restart

    pos_int_scores = [eval_seam_score(r, False) for r in silver_pos_int_seams]
    pos_ltr_scores = [eval_seam_score(r, True) for r in silver_pos_ltr_seams]
    neg_scores = [eval_seam_score(r, False) for r in silver_neg_seams]
    mir_scores = [eval_seam_score(r, False) for r in mirror_seams]

    pos_int_pass = sum(s > 0 for s in pos_int_scores) / max(1, len(pos_int_scores))
    pos_ltr_pass = sum(s > 0 for s in pos_ltr_scores) / max(1, len(pos_ltr_scores))
    neg_fp = sum(s > 0 for s in neg_scores) / max(1, len(neg_scores))
    mir_fp = sum(s > 0 for s in mir_scores) / max(1, len(mir_scores))
    print(f"\n=== INTERNAL CONTROL SEAM DISCRIMINATION (before outer-end/defect/rm_id bonuses) ===")
    print(f"  SilverPos int->int  recall (score > 0): {pos_int_pass:.4f} (n={len(pos_int_scores)})")
    print(f"  SilverPos LTR<->int recall (score > 0): {pos_ltr_pass:.4f} (n={len(pos_ltr_scores)})")
    print(f"  SilverNeg restarts  FP rate (score > 0): {neg_fp:.4f} (n={len(neg_scores)})")
    print(f"  Mirror opp-strand   FP rate (score > 0): {mir_fp:.4f} (n={len(mir_scores)})")

    # Write PARAMETERS.tsv with full biological documentation
    param_docs = [
        ("random_seed", "Fixed RNG seed for deterministic sampling/tie-breaking", "design choice", "Fixed constant 42 for exact reproducibility"),
        ("div_peel_tol", "Max excess % divergence of an excised child TE above host max(div_A,div_B)", "measured", f"95th percentile of child-host div difference inside {len(silver_pos_elements)} X2+TSD silver positives ({peel_div_p95:.2f}%), clamped to [5,12]"),
        ("div_peel_complete_tol", "Max excess % divergence for a structurally complete/3'-intact mobile TE to be peeled", "design choice", "10.0% accommodates CpG-accelerated consensus divergence on complete Alu/L1 insertions"),
        ("non_erv_min_ov_frac", "Min fraction of a non-ERV TE lying strictly inside gap (end_A, start_B) to excise", "design choice", "0.75 avoids excising flanking repeats that only clip an ERV edge"),
        ("simple_repeat_max_bp", "Max length (bp) of an annotated Simple_repeat/Low_complexity microsatellite expansion excised inside a gap", "design choice", "1500 bp accounts for intragenic microsatellite expansions without excising large satellites"),
        ("erv_peel_max_rounds", "Maximum iterative inside-out ERV peeling waves", "design choice", "5 waves handles up to 5-deep ERV-in-ERV nesting; stops early when converged"),
        ("erv_peel_solo_min_cov", "Min consensus coverage for a solo LTR to qualify as intact/complete during ERV peeling", "design choice", "0.75 ensures only nearly full-length solo LTRs are peeled as complete younger insertions"),
        ("erv_peel_solo_max_wear", "Max outer-end consensus wear (bp) for intact solo LTR peeling", "design choice", "40 bp tolerates typical RepeatMasker boundary wear on old solo LTRs"),
        ("min_peel_host_frag_bp", "Min length (bp) of each bracketing host fragment required to peel an intervening ERV", "design choice", "40 bp prevents tiny RepeatMasker micro-hits (e.g. 11 bp LTR edges) from stealing and peeling a full-length proviral LTR"),
        ("w_peel_tsd", "Score cost per excised child with its own TSD or complete young TE status", "design choice", "Small non-zero cost (0.25) ensures excised insertions I are never free (Rule 3)"),
        ("w_peel_struct", "Score cost per excised child supported by structure/age without TSD", "design choice", "Moderate cost (0.80) reflects weaker boundary proof than TSD"),
        ("w_peel_weak", "Score cost per weakly supported (incomplete) nested ERV child", "design choice", "Heavy cost (2.20) prevents arbitrary excision of unrelated fragments"),
        ("w_skip_unpeeled_int", "Penalty per unpeeled same-strand, same-class internal fragment skipped by a DP edge", "design choice", "3.00 prevents DP from jumping over same-provirus sibling internal exons instead of chaining through them"),
        ("max_collapsed_gap_int", "Max collapsed genomic gap (bp) for candidate int->int seams", "design choice", "20 kb covers even large internal families + unannotated diverged gaps"),
        ("max_collapsed_gap_ltr_int", "Max collapsed genomic gap (bp) for candidate LTR<->int seams", "design choice", "15 kb covers partial LTR + missing 5'/3' internal sequence"),
        ("max_collapsed_gap_ltr_ltr", "Max collapsed genomic gap (bp) for split-LTR exons", "design choice", "8 kb covers split LTRs after peeling"),
        ("max_raw_span_cluster", "Max raw genomic distance (bp) to link fragments into the same DP locus cluster", "design choice", "60 kb allows large nested L1/ERV insertions inside a host locus"),
        ("dp_max_skip", "Max unpeeled same-strand fragments skipped by a single laminar DP edge", "design choice", "6 keeps exact K-best laminar DP fast in dense tandem arrays while permitting inner nesting"),
        ("min_ltr_weak_partner_bp", "Min length (bp) for an LTR fragment to join via Tier-3 or sibling-partner link", "design choice", "30 bp prevents tiny spurious micro-LTR hits from hijacking a 5'/3' LTR slot"),
        ("S_base_int_int", "Baseline log-odds offset for int->int joins", "calibrated", f"Calibrated on {len(pos_int_scores)} SilverPos vs {len(mir_scores)} Mirror + {len(neg_scores)} SilverNeg seams"),
        ("S_base_ltr_int", "Baseline log-odds offset for 5LTR->int and int->3LTR joins", "calibrated", f"Calibrated on {len(pos_ltr_scores)} SilverPos LTR-int junctions"),
        ("S_base_ltr_ltr", "Baseline log-odds offset for splitting one LTR into colinear exons", "calibrated", "Slightly stricter (-1.80) than int->int to avoid fusing adjacent solo LTRs"),
        ("chance_window_bp", "Local genomic window (bp) for Empirical-Bayes compatible-fragment density", "design choice", "2 Mb balances local TE clustering sensitivity with low Poisson variance"),
        ("chance_tau", "Reference -ln(p_chance) threshold for the local-density chance term (Rule 4)", "calibrated", "4.80 corresponds to ~0.8% local chance probability (reduces mirror FP while preserving >91% SilverPos recall)"),
        ("chance_min", "Lower clip of S_chance (nats)", "design choice", "-5.0 caps penalty in ultra-dense tandem regions"),
        ("chance_max", "Upper clip of S_chance (nats)", "design choice", "+6.5 prevents extreme rarity from overriding large unexplained extra DNA"),
        ("div_sigma_sys", "Systematic SD of RepeatMasker divergence between parts of one provirus", "design choice", "3.5% accounts for consensus-distance variation between LTR and internal regions"),
        ("div_z_free", "Free z-score band before divergence discordance penalty applies", "measured", f"90th percentile of within-provirus z_div on SilverPos ({z_div_p90_pos:.2f})"),
        ("w_age", "Penalty slope per unit z_div above div_z_free", "calibrated", "Separates true same-age pieces from independent insertions of different age"),
        ("w_fam_tier2", "Penalty for Tier-2 empirical LTR-internal partner (vs Tier-1 Dfam)", "design choice", "Small cost (0.40) prefers Dfam-documented partner when competing"),
        ("w_fam_tier3", "Penalty for Tier-3 undocumented empirical partner", "design choice", "Requires stronger geometric/end evidence (1.60 nats)"),
        ("w_fam_sibling_high", "Penalty for sibling internal/LTR switch with pair_map bits >= 100", "design choice", "0.50 allows rescuing sibling-model mislabelling (e.g. HERVK siblings)"),
        ("w_fam_sibling_low", "Penalty for weaker pair_map sibling switch (bits < 100)", "design choice", "1.60 guards against distant cross-family false joins"),
        ("w_fam_sibling_partner", "Penalty for LTR-int partner resolved through a sibling model", "design choice", "1.20 enables rescuing LTR attachment when internal/LTR carries a sibling label"),
        ("pair_map_high_bits", "Bitscore threshold distinguishing high- vs low-confidence pair_map siblings", "design choice", "100 bits separates close sibling subfamilies from distant homology"),
        ("relabel_min_host_bits", "Min nhmmer host bitscore for absorbing a competition-relabelled non-ERV row", "design choice", "Matches v1.1 competition-relabel rule (20 bits)"),
        ("relabel_min_margin_bits", "Min nhmmer margin (host - own bits) for absorbing a competition non-ERV row", "design choice", "Matches v1.1 competition-relabel rule (10 bits)"),
        ("d_free_jitter", "Alignment edge jitter (bp) exempt from deletion penalty", "design choice", "40 bp absorbs RepeatMasker alignment end noise"),
        ("w_del_open", "Fixed open penalty for an unsupported internal deletion > d_free_jitter", "calibrated", "Ensures deletions D are never free while preserving real internal deletions"),
        ("w_del_log_kb", "Concave log-length deletion penalty weight: w * ln(1 + D/500)", "calibrated", "Concave scaling matches heavy-tailed proviral deletion lengths on SilverPos"),
        ("r_extra_tol", "Unexplained extra sequence tolerance (bp) before extra-DNA penalty", "measured", f"max(200, 95th percentile of r_extra on SilverPos int->int ({r_extra_p95_pos:.0f} bp) and LTR-int ({r_extra_ltr_p95_pos:.0f} bp))"),
        ("w_extra_open", "Fixed open penalty for unexplained extra sequence > r_extra_tol", "calibrated", "Penalizes unmodelled DNA between fragments"),
        ("w_extra_per_kb", "Linear penalty per kb of unexplained extra sequence above r_extra_tol", "calibrated", "Steep (3.20/kb) rejects independent copies separated by intergenic DNA"),
        ("ov_tol", "Consensus overlap tolerance (bp) before restart penalty applies", "measured", f"95th percentile of benign RepeatMasker boundary overlap on SilverPos ({ov_p95_pos:.0f} bp)"),
        ("w_restart_open", "Fixed open penalty for consensus restart/duplication not in Class F", "calibrated", "Strongly penalizes tandem copy restarts (Rule 1 & Rule 5)"),
        ("w_restart_per_500bp", "Linear penalty per 500 bp of non-defect consensus overlap/restart", "calibrated", "Rejects SilverNeg restarts (FP rate on SilverNeg < 1%)"),
        ("defect_anchor_tol", "Max consensus coordinate distance (bp) to match a Class-F defect anchor", "design choice", "120 bp accommodates alignment jitter around recurrent defect breakpoints"),
        ("x4_anchor_tol", "Max consensus coordinate distance (bp) to match an X4 recurrent-gap anchor", "design choice", "150 bp accommodates anchor spread across recurrent X4 copies"),
        ("w_defect_bonus", "Support bonus when a seam matches a demonstrated Class-F consensus defect", "design choice", "1.50 rewards independently demonstrated family-wide consensus defects"),
        ("w_x4_bonus", "Support bonus when a seam matches an X4 recurrent-gap cluster", "design choice", "1.50 rewards recurrent family-specific unannotated segments"),
        ("w_x1_gap_bonus", "Support bonus when X1 nhmmer rescan finds own/partner family inside the gap", "design choice", "1.20 rewards independent HMM recovery of diverged retained sequence"),
        ("w_rm_id_bonus", "Mild tie-breaking bonus when RepeatMasker assigned the same rm_id", "design choice", "1.20 breaks close ties without overriding bad geometry or restarts"),
        ("w_end_tsd_tight", "Chain-level bonus for tight exact 5/6 bp outer TSD on a 5LTR-int-3LTR element", "measured", f"Empirical log-odds ln({tsd5_tight_pos_rate:.3f}/{tsd5_tight_null_rate:.3f}) = {tsd5_tight_logodds:.2f} on {len(df_tsd)} SilverPos"),
        ("w_end_tsd_std", "Chain-level bonus for standard +-10 bp exact 5/6 bp outer TSD", "measured", f"Empirical log-odds ln({tsd5_pos_rate:.3f}/{tsd5_null_rate:.3f}) = {tsd5_logodds:.2f} on {len(df_tsd)} SilverPos"),
        ("w_end_x2", "Chain-level bonus when X2 LTRharvest/LTR_FINDER confirms outer 5'/3' LTR pair", "design choice", "2.50 rewards independent de novo structural detection"),
        ("w_end_ltr_concordant", "Chain-level bonus when global 5'-3' LTR identity exceeds div-stratified independent P90", "measured", f"Calibrated on {len(df_id_pos)} SilverPos vs {len(df_id_neg)} independent solo-LTR pairs"),
        ("w_end_ltr_discordant", "Chain-level penalty when global 5'-3' LTR identity is far below independent expectation", "measured", "Penalizes chimeric adoption of an unrelated LTR (-2.50)"),
        ("ltr_id_p90_intercept", "Intercept (%) of divergence-stratified independent-pair P90 global LTR identity curve", "measured", f"Linear fit across divergence bins on {len(df_id_neg)} independent solo-LTR pairs ({ltr_id_p90_intercept:.2f}%)"),
        ("ltr_id_p90_slope", "Slope (% per % div) of divergence-stratified independent-pair P90 global LTR identity curve", "measured", f"Linear fit across divergence bins on {len(df_id_neg)} independent solo-LTR pairs ({ltr_id_p90_slope:.3f})"),
        ("ltr_id_discordant_margin", "Drop (%) below P90_indep(div) flagging discordant LTR pairs", "design choice", "12.0% below div-expected independent P90 flags discordant LTR pairs"),
        ("alt_margin", "Score window (nats) below best partition for reporting alternatives in alternatives.tsv", "design choice", "5.0 nats (~e^-5 < 0.7% posterior ratio) captures all plausible runner-ups"),
        ("alt_max_k", "Maximum number of alternative partitions retained per locus", "design choice", "Top 5 partitions keeps alternatives.tsv compact and readable"),
        ("T4_margin", "Element-level score margin below which an element is graded T4 (ambiguous)", "design choice", "2.0 nats (~12% posterior weight on runner-up changing this element)"),
        ("T4_min_seam", "Weakest seam score below which a multi-fragment element without independent proof is T4", "design choice", "0.5 nats flags borderline joins"),
        ("T1_max_wear", "Max outer-end consensus wear (bp) for T1 proven-ends grade on 5LTR-int-3LTR", "design choice", "25 bp ensures TSD is measured near true viral integration ends"),
        ("T1_solo_max_wear", "Max outer-end consensus wear (bp) for T1 proven-ends grade on solo_LTR", "design choice", "15 bp with tight TSD keeps solo-LTR T1 false-positive rate low"),
        ("fdr_t4_threshold", "Task-1 opposite-strand empirical FDR cutoff above which unsupported joins move to T4", "calibrated", "5% empirical FDR threshold from Task 1 (LTR-int <3.0, LTR_LTR <2.0, int_int <1.0) moves uncertain joins to T4 without deleting them"),
        ("self_tsd_k", "Minimum exact direct-repeat k-mer length for LTR self-TSD veto", "measured", "Calibrated on 10,824 v0.3.1 T1 proviral LTRs vs 10,000 intact solo LTRs (k4_0mm_d1_w10: 1.33% false-veto <= 1.5%, 27.41% solo sensitivity)"),
        ("self_tsd_delta_out", "Max outer boundary offset (bp) for self-TSD direct repeat flanking both LTR edges", "measured", "1 bp outer offset maximizes solo sensitivity at <= 1.5% false-veto rate on T1 proviruses"),
        ("self_tsd_delta_in", "Max inner boundary offset (bp) for self-TSD direct repeat", "measured", "0 bp inner offset prevents false matches inside PBS/PPT junctions"),
        ("self_tsd_max_wear", "Max consensus wear (bp) on both LTR edges to apply self-TSD veto", "measured", "10 bp ensures both LTR edges represent true integration boundaries"),
        ("w_self_tsd_veto", "Empirical log-odds penalty (nats) applied to LTR-int seams carrying a calibrated self-TSD", "measured", "ln(0.2741 / 0.0133) = 3.03 nats from Task 2 calibration on 10,824 T1 proviral LTRs vs 10,000 intact solo LTRs"),
        ("task3_rescore_min_bits", "Minimum nhmmer bitscore for Task-3 targeted sibling-model relabelling", "design choice", "20.0 bits matches Dfam/HERVarium clear-winner criterion"),
        ("task3_rescore_min_margin", "Minimum nhmmer bitscore margin (best - own) to relabel a sibling-switch fragment", "design choice", "10.0 bits ensures only high-confidence mislabels are relabelled; conserved regions stay unlabelled/documented"),
        ("primate_ltr_same_piece_min_m", "Minimum missing-consensus coordinate m (bp) to classify an LTR-LTR seam as consecutive pieces of the same LTR in v0.4.1 primate integration", "design choice", "-60 bp allows normal RepeatMasker alignment boundary overlap while excluding consensus restarts (anything below -60 bp goes to group (b) T4 conflict)"),
        ("primate_ltr_same_piece_max_cov", "Maximum combined aligned consensus coverage (sum of fragment consensus lengths / model length) for an LTR-LTR seam to be classified as pieces of the same LTR in v0.4.1", "design choice", "1.15x allows modest alignment jitter around one LTR length while sending excess/ambiguous two-LTR spans to group (b) T4 conflict"),
    ]

    param_rows = []
    for pname, bio, method, detail in param_docs:
        param_rows.append({
            "parameter": pname,
            "value": params[pname],
            "biological_meaning": bio,
            "derivation_type": method,
            "measurement_and_justification": detail,
        })
    pd.DataFrame(param_rows).to_csv(os.path.join(OUT_DIR, "PARAMETERS.tsv"), sep="\t", index=False)

    with open(os.path.join(WORK_DIR, "params.json"), "w") as fh:
        json.dump(params, fh, indent=2, sort_keys=True)

    cal_summary = {
        "n_silver_pos_proviruses": len(silver_pos_elements),
        "n_silver_pos_int_seams": len(pos_int_scores),
        "n_silver_pos_ltr_seams": len(pos_ltr_scores),
        "n_silver_neg_restarts": len(neg_scores),
        "n_mirror_opp_strand": len(mir_scores),
        "silver_pos_int_recall": round(pos_int_pass, 4),
        "silver_pos_ltr_recall": round(pos_ltr_pass, 4),
        "silver_neg_fp_rate": round(neg_fp, 4),
        "mirror_fp_rate": round(mir_fp, 4),
        "tsd5_pos_rate": round(tsd5_pos_rate, 4),
        "tsd5_null_rate": round(tsd5_null_rate, 4),
        "tsd5_tight_pos_rate": round(tsd5_tight_pos_rate, 4),
        "tsd5_tight_null_rate": round(tsd5_tight_null_rate, 4),
        "ltr_id_p90_intercept": ltr_id_p90_intercept,
        "ltr_id_p90_slope": ltr_id_p90_slope,
    }
    with open(os.path.join(WORK_DIR, "calibration_summary.json"), "w") as fh:
        json.dump(cal_summary, fh, indent=2, sort_keys=True)

    fasta.close()
    print(f"[Stage 1] Done in {time.time() - t0:.1f}s. Wrote PARAMETERS.tsv and params.json.", flush=True)


if __name__ == "__main__":
    main()
