#!/usr/bin/env python3
"""
Shared helpers for TEjoiner-ERV v0.8 feasibility scripts (Checklist E.2).

Single source of truth for:
  - Frozen family counts keyed by (frame_model, strand) matching 03_reconstruct_neon.py:1478-1482
  - Frozen Task-1 FDR lookup (.get("lookup", {})) matching 03_reconstruct_neon.py:1474
  - ev_lite assembly matching 03_reconstruct_neon.py:1484-1495
  - Baseline out_v071 loading (including pre-per-term-demotion tier reconstruction so tier diffs
    are apples-to-apples against process_chromosome output!)
  - Exact outer-TSD evaluation (k=4 fixed) + shifted-flank null (+-25..150 bp, 12 shifts)
  - Independent support category breakdown (TSD_only, primate_only, X2_only, combinations)
"""

import collections
import importlib.util
import json
import os
import random
import sys
import numpy as np
import pandas as pd
from scipy import stats

V05_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(os.path.dirname(V05_DIR))
if os.path.join(V05_DIR, "scripts") not in sys.path:
    sys.path.insert(0, os.path.join(V05_DIR, "scripts"))

from seq_utils import IndexedFasta, check_erv_tsd

_spec = importlib.util.spec_from_file_location("rec03_shared", os.path.join(V05_DIR, "scripts/03_reconstruct_neon.py"))
rec03 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(rec03)

DEV_CHROMS_H39 = ["chr1", "chr3", "chr5", "chr7", "chr9", "chr11", "chr13", "chr15", "chr17", "chr19", "chr21"]
HALF_A_H39 = {"chr1", "chr5", "chr9", "chr13", "chr17", "chr21"}
HALF_B_H39 = {"chr3", "chr7", "chr11", "chr15", "chr19"}

MM39_CHROMS = ["chr1", "chr2", "chr3"]
HALF_A_MM = {"chr1", "chr3"}
HALF_B_MM = {"chr2"}

HFA = os.path.join(ROOT, "data/GRCh38.primary_assembly.genome.fa")
MFA = os.path.join(V05_DIR, "data/mouse/mm39_all.fa")
SEGDUP_H39 = os.path.join(V05_DIR, "../primates_ucsc/data/segdups/genomicSuperDups.txt.gz")

CLASS_MAP = {
    "LTR/ERV1": "ERV1",
    "LTR/ERVK": "ERVK",
    "LTR/ERVL": "ERVL",
    "LTR/ERVL-MaLR": "MaLR",
}


def build_fam_counts(erv_by_chrom):
    """Exact match to 03_reconstruct_neon.py:1478-1482: Counter keyed by (frame_model, strand)."""
    fam_counts = collections.Counter()
    for frags in erv_by_chrom.values():
        for f in frags:
            if not f["is_non_erv"]:
                fam_counts[(f["frame_model"], f["strand"])] += 1
    return fam_counts


def load_fdr_lookup(path=None):
    """Exact match to 03_reconstruct_neon.py:1471-1475: reads .get('lookup', {})."""
    p = path or os.path.join(V05_DIR, "config/fdr_lookup_v05.json")
    if p and os.path.exists(p):
        with open(p, "r") as fh:
            return json.load(fh).get("lookup", {})
    return {}


def build_ev_lite(ev, end_llr_calib=None):
    """Exact match to 03_reconstruct_neon.py:1484-1495."""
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
    if end_llr_calib is not None:
        ev_lite["end_llr_calib"] = end_llr_calib
    return ev_lite


def load_v071_baseline(out_dir, chroms, erv_by_chrom):
    """
    Load frozen v0.7.1 elements, membership, relations, and joined seams on `chroms`.
    Reconstructs `tier_pre_demotion` cleanly: any element with `demotion_reason` starting with
    'demoted_term:' was T3 before post-DP per-term demotion (per-term demotion only ever moves T3 -> T4).
    """
    cset = set(chroms)
    fk_cls = {f["fkey"]: f["eff_class"] for c in chroms for f in erv_by_chrom.get(c, ())}
    el = pd.read_csv(os.path.join(out_dir, "elements.tsv"), sep="\t", low_memory=False)
    el = el[el["chrom"].isin(cset)].copy()
    el_ids = set(el["element_id"])
    mem = pd.read_csv(os.path.join(out_dir, "membership.tsv"), sep="\t", low_memory=False)
    mem = mem[mem["element_id"].isin(el_ids)].sort_values(["element_id", "order_in_element"])
    by_el_fk = collections.defaultdict(list)
    by_el_rl = collections.defaultdict(list)
    for r in mem.itertuples(index=False):
        by_el_fk[r.element_id].append(r.fragment_key)
        by_el_rl[r.element_id].append(r.role)
    rel = pd.read_csv(os.path.join(out_dir, "relations.tsv"), sep="\t", low_memory=False)
    peeled_ids = set(rel[rel["relation"] == "nested_in"]["element_id_a"])

    elems_by_c = collections.defaultdict(list)
    for r in el.itertuples(index=False):
        fks = tuple(by_el_fk[r.element_id])
        rls = tuple(by_el_rl[r.element_id])
        cls = fk_cls.get(fks[0], "other") if fks else "other"
        dem_r = "" if pd.isna(getattr(r, "demotion_reason", "")) else str(getattr(r, "demotion_reason", ""))
        tier_pre = "T3" if (r.tier == "T4" and dem_r.startswith("demoted_term:")) else r.tier
        elems_by_c[r.chrom].append({
            "element_id": r.element_id, "chrom": r.chrom, "start": int(r.start), "end": int(r.end),
            "strand": r.strand, "struct": r.structure, "eff_class": cls,
            "tier": r.tier, "tier_pre_demotion": tier_pre, "demotion_reason": dem_r,
            "score": float(r.score), "margin": float(r.margin_to_best_alternative),
            "fkeys": fks, "roles": rls, "families": str(r.families),
            "peeled": r.element_id in peeled_ids,
        })

    ev_df = pd.read_csv(
        os.path.join(out_dir, "evidence.tsv"), sep="\t", low_memory=False,
        usecols=["chrom", "strand", "seam_type", "fragment_a", "fragment_b", "decision", "score"],
    )
    ev_df = ev_df[ev_df["chrom"].isin(cset)]
    joined_seams = {}
    for r in ev_df[ev_df["decision"] == "joined"].itertuples(index=False):
        joined_seams[(r.fragment_a, r.fragment_b)] = {
            "chrom": r.chrom, "strand": r.strand, "seam_type": r.seam_type,
            "score": float(r.score), "eff_class": fk_cls.get(r.fragment_a, "other"),
        }
    return elems_by_c, joined_seams


def support_category(has_tsd, has_primate, has_x2):
    """Addition B: explicit independent-support category breakdown."""
    parts = []
    if has_tsd:
        parts.append("TSD")
    if has_primate:
        parts.append("primate")
    if has_x2:
        parts.append("X2")
    if not parts:
        return "none"
    if len(parts) == 1:
        return f"{parts[0]}_only"
    if len(parts) == 3:
        return "all3"
    return "+".join(parts)


def eval_outer_tsd_elements(elems, chroms, erv_by_chrom, ev, fa_path, compute_shifted_null=True):
    """
    Evaluate exact family-length outer TSD rate (k=4 fixed, wear_max <= 35)
    on a list of complete elements (each with chrom, start, end, strand, fkeys, roles),
    optionally computing the 12-shift (+-25..150 bp) shifted-flank null.
    """
    fk_meta = {f["fkey"]: f for c in chroms for f in erv_by_chrom.get(c, ())}
    fasta = IndexedFasta(fa_path)
    shifts = (-150, -125, -100, -75, -50, -25, 25, 50, 75, 100, 125, 150)
    obs_n = obs_tight = obs_exact = 0
    null_n = null_tight = null_exact = 0
    for e in elems:
        c = e["chrom"]
        s, en = int(e["start"]), int(e["end"])
        clen = fasta.chrom_len(c)
        if s < 170 or en > clen - 170:
            continue
        efrags = [fk_meta[k] for k in e["fkeys"] if k in fk_meta]
        roles = e["roles"]
        l5 = [fk_meta[k] for k, rl in zip(e["fkeys"], roles) if rl == "5LTR" and k in fk_meta]
        if not l5:
            continue
        w5, w3 = rec03.outer_wear(efrags, roles, e["strand"])
        if max(w5, w3) > 35:
            continue
        k_fam = rec03._get_fam_tsd_k(ev, l5[0])
        tsd0 = check_erv_tsd(fasta, c, s, en, compute_null=False)
        ft0, fe0 = rec03._eval_fam_tsd(fasta, c, s, en, w5, w3, tsd0, k_fam, max_wear_4=15, fix_k4=True)
        obs_n += 1
        obs_tight += int(ft0)
        obs_exact += int(fe0)
        if compute_shifted_null:
            for sh in shifts:
                tsds = check_erv_tsd(fasta, c, s + sh, en + sh, compute_null=False)
                fts, fes = rec03._eval_fam_tsd(fasta, c, s + sh, en + sh, w5, w3, tsds, k_fam, max_wear_4=15, fix_k4=True)
                null_n += 1
                null_tight += int(fts)
                null_exact += int(fes)
    fasta.close()
    res = {
        "elig_n_wear_le35": obs_n,
        "obs_tight": obs_tight,
        "obs_tight_rate": round(obs_tight / max(1, obs_n), 4),
        "obs_exact": obs_exact,
        "obs_exact_rate": round(obs_exact / max(1, obs_n), 4),
    }
    if compute_shifted_null:
        p_tight = float(stats.fisher_exact([[obs_tight, obs_n - obs_tight], [null_tight, null_n - null_tight]], alternative="greater")[1]) if obs_n > 0 else 1.0
        p_exact = float(stats.fisher_exact([[obs_exact, obs_n - obs_exact], [null_exact, null_n - null_exact]], alternative="greater")[1]) if obs_n > 0 else 1.0
        res.update({
            "null_n": null_n,
            "null_tight": null_tight,
            "null_tight_rate": round(null_tight / max(1, null_n), 4),
            "p_obs_gt_null_tight": round(p_tight, 6),
            "null_exact": null_exact,
            "null_exact_rate": round(null_exact / max(1, null_n), 4),
            "p_obs_gt_null_exact": round(p_exact, 6),
            "above_null_p_lt_005": bool(p_tight < 0.05 or p_exact < 0.05),
        })
    return res


def eval_outer_tsd_matched_unchanged(new_comp_elems, unchanged_comp_elems, chroms, erv_by_chrom, ev, fa_path, seed=42):
    """
    Addition A: outer-TSD rate of unchanged v0.7.1 complete elements matched on class and age (+-2.5% avg LTR div)
    to `new_comp_elems` (up to 5 matched unchanged elements per new complete element).
    """
    fk_meta = {f["fkey"]: f for c in chroms for f in erv_by_chrom.get(c, ())}

    def _avg_ltr_div(e):
        l5 = [fk_meta[k] for k, rl in zip(e["fkeys"], e["roles"]) if rl == "5LTR" and k in fk_meta]
        l3 = [fk_meta[k] for k, rl in zip(e["fkeys"], e["roles"]) if rl == "3LTR" and k in fk_meta]
        if not (l5 and l3):
            return None
        d5 = sum(f["div"] * (f["end"] - f["start"] + 1) for f in l5) / max(1, sum(f["end"] - f["start"] + 1 for f in l5))
        d3 = sum(f["div"] * (f["end"] - f["start"] + 1) for f in l3) / max(1, sum(f["end"] - f["start"] + 1 for f in l3))
        return 0.5 * (d5 + d3)

    unch_by_cls = collections.defaultdict(list)
    for e in unchanged_comp_elems:
        ad = _avg_ltr_div(e)
        if ad is not None:
            unch_by_cls[e["eff_class"]].append((e, ad))

    rng = random.Random(seed)
    used = set()
    sampled = []
    for e in new_comp_elems:
        ad = _avg_ltr_div(e)
        if ad is None:
            continue
        pool = [x for x in unch_by_cls[e["eff_class"]] if abs(x[1] - ad) <= 2.5 and x[0]["element_id"] not in used]
        if len(pool) < 5:
            pool = [x for x in unch_by_cls[e["eff_class"]] if x[0]["element_id"] not in used]
        for ue, _ in rng.sample(pool, min(5, len(pool))):
            used.add(ue["element_id"])
            sampled.append(ue)
    return eval_outer_tsd_elements(sampled, chroms, erv_by_chrom, ev, fa_path, compute_shifted_null=False)
