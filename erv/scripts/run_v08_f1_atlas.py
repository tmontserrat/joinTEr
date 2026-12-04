#!/usr/bin/env python3
"""
TEjoiner-ERV v0.8 Design — F1 Evidence Atlas (Read-Only, Descriptive).

Builds the union of F1 cases on h39_dev:
  - strict32  : 32 strict F1 candidates (|m| <= 50, logs/v08_ovn/f1_candidates.tsv)
  - changed58 : 58 xfit changed loci from last night's F1 (logs/v08_ovn/f1_changed_elements.tsv),
                including the 3 broken supported completes (chr1:102592782, chr7:52234364, chr7:46938152)
  - named3    : chr3 HERVH, chr5 HERVK9, chr11 MER4B
  - chat15    : 15 chat cases (logs/v08_feas/eval_only/eval_only_internal_ltr_chat15.tsv)
  - split44   : 44 split single proviruses from E2 (work/v08_feas_e2_ckpt/*.pkl)
Plus extracts the exact 6 opposite-strand false joins of last night for profiling.

Strict rules:
  - Read-only on frozen out_v071 (h39_dev ONLY); zero engine/parameter/flag edits.
  - R3 halfA ONLY (filters half == 'halfA' immediately on load; NEVER reads/counts/prints halfB).
  - Imports frozen helpers (TSD k=4 fixed, LTRIdentityScorer, evaluate_seam, evaluate_outer_ends,
    primate adjudication, peel tolerance).
  - Max 4 threads, watchdog enabled.

Outputs under logs/v08_f1_design/:
  - f1_atlas_cases.tsv        (one row per union case, all H_end, H_inside & context cols + IGV +-2kb)
  - f1_atlas_opp6.tsv         (exact 6 opp-strand false joins of last night + all 16 tested opp pairs)
  - f1_atlas_configs.tsv      (configuration counts by evidence type, class, tier, origin)
  - f1_atlas_power.json       (power census at |m| <= 50, 100, 200: same-strand, opp-strand, CP72)
  - f1_atlas_diagrams.json    (structured block-level data for 10 representative text diagrams)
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
from scipy import stats

V05_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(os.path.dirname(V05_DIR))
sys.path.insert(0, os.path.join(V05_DIR, "scripts"))

import v08_ovn_common as ovn
import run_v08_ovn_f1 as f1mod
from seq_utils import IndexedFasta, LTRIdentityScorer, revcomp, check_erv_tsd, check_ltr_self_tsd, check_non_erv_tsd
from scoring import evaluate_seam

rec03 = ovn.rec03
DIV_EDGES = [0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 100.0]

NAMED3_SPECS = [
    ("chr3_HERVH", "chr3", 84186960, 84193404),
    ("chr5_HERVK9", "chr5", 87510331, 87520375),
    ("chr11_MER4B", "chr11", 3237153, 3246906),
]

BROKEN3_SPECS = [
    ("chr1", 102592782, 102595467),
    ("chr7", 52234364, 52237210),
    ("chr7", 46938152, 46940528),
]


def div_bin_idx(d):
    for i in range(len(DIV_EDGES) - 1):
        if DIV_EDGES[i] <= d < DIV_EDGES[i + 1]:
            return i
    return len(DIV_EDGES) - 2


def eval_outer_tsd_span(fasta, ev, chrom, s, e, frags, roles, strand, max_wear_4=15):
    """Frozen exact family-length outer TSD evaluation (k=4 fixed, wear_max <= 35)."""
    clen = fasta.chrom_len(chrom)
    if not frags or s < 30 or e > clen - 30:
        return {"elig": False, "tight": False, "exact": False, "k": 5, "wear_max": 9999, "motif": ""}
    w5, w3 = rec03.outer_wear(frags, roles, strand)
    wmax = max(w5, w3)
    if wmax > 35:
        return {"elig": False, "tight": False, "exact": False, "k": 5, "wear_max": int(wmax), "motif": ""}
    l_ref = next((f for f, rl in zip(frags, roles) if rl in ("5LTR", "LTR_unknown", "3LTR")), frags[0])
    k_fam = rec03._get_fam_tsd_k(ev, l_ref)
    tsd0 = check_erv_tsd(fasta, chrom, s, e, compute_null=False)
    ft, fe = rec03._eval_fam_tsd(fasta, chrom, s, e, w5, w3, tsd0, k_fam, max_wear_4=max_wear_4, fix_k4=True)
    motif = ""
    if ft or fe:
        if k_fam == 4:
            ok4, tag4 = check_ltr_self_tsd(fasta, chrom, s, e, w5, w3, k=4, delta_out=1, delta_in=0, max_wear=max_wear_4)
            motif = tag4.split(":")[-1] if ok4 else tsd0.get("tsd_seq", "")
        else:
            motif = tsd0.get("tsd_seq", "")
    return {
        "elig": True,
        "tight": bool(ft),
        "exact": bool(fe),
        "k": int(k_fam),
        "wear_max": int(wmax),
        "motif": motif,
    }


def eval_ltr_own_tsd(fasta, ev, chrom, l_frags):
    """Frozen own exact family-length TSD of middle LTR L inside host internal region."""
    if not l_frags:
        return {"elig": False, "tight": False, "exact": False, "r7": False, "k": 5, "wear_max": 9999, "motif": ""}
    ls = min(f["start"] for f in l_frags)
    le = max(f["end"] for f in l_frags)
    st = l_frags[0]["strand"]
    roles = ("LTR_unknown",) * len(l_frags)
    res = eval_outer_tsd_span(fasta, ev, chrom, ls, le, l_frags, roles, st, max_wear_4=10)
    w5, w3 = rec03.outer_wear(l_frags, roles, st)
    wmax = max(w5, w3)
    k_fam = rec03._get_fam_tsd_k(ev, l_frags[0])
    tsd0 = check_erv_tsd(fasta, chrom, ls, le, compute_null=False)
    r7_ok = False
    if k_fam == 4:
        ok4, _ = check_ltr_self_tsd(fasta, chrom, ls, le, w5, w3, k=4, delta_out=1, delta_in=0, max_wear=10)
        r7_ok = (wmax <= 10) and (tsd0["tsd6_tight"] or ok4)
    elif k_fam == 5:
        ok5, _ = check_ltr_self_tsd(fasta, chrom, ls, le, w5, w3, k=5, delta_out=2, delta_in=0, max_wear=10)
        r7_ok = (wmax <= 10) and ok5
    else:
        r7_ok = (wmax <= 15) and tsd0["tsd6_tight"]
    res["r7"] = bool(r7_ok)
    return res


def build_f0_pit_reference(base_elems_by_c, fk_map, fasta, scorer, needed_md, needed_cd):
    """Build h39_dev unrelated solo-LTR f0 reference strictly for needed (model/class, div_bin) strata."""
    solos_by_md = collections.defaultdict(list)
    solos_by_cd = collections.defaultdict(list)
    for c, elist in base_elems_by_c.items():
        for e in elist:
            if e["struct"] != "solo_LTR" or not e["fkeys"]:
                continue
            f0 = fk_map.get(e["fkeys"][0])
            if f0 is None:
                continue
            ln = int(e["end"]) - int(e["start"]) + 1
            if ln < 80:
                continue
            db = div_bin_idx(float(f0["div"]))
            rec = {
                "eid": e["element_id"], "chrom": c, "start": int(e["start"]), "end": int(e["end"]),
                "strand": e["strand"], "len": ln, "div": float(f0["div"]), "cls": f0["eff_class"],
                "lmod": f0["frame_model"],
            }
            solos_by_md[(f0["frame_model"], db)].append(rec)
            solos_by_cd[(f0["eff_class"], db)].append(rec)

    rng = random.Random(42)
    f0_md = collections.defaultdict(list)
    f0_cd = collections.defaultdict(list)

    def _sample_pool(pool, target_n, dest_list, same_model=True):
        if len(pool) < 2:
            return
        seen = set()
        att = 0
        while len(dest_list) < target_n and att < target_n * 25:
            att += 1
            a = pool[rng.randrange(len(pool))]
            b = pool[rng.randrange(len(pool))]
            if a["eid"] == b["eid"]:
                continue
            if same_model and a["lmod"] != b["lmod"]:
                continue
            if a["chrom"] == b["chrom"] and abs(a["start"] - b["start"]) < 1_000_000:
                continue
            if not (0.75 * a["len"] <= b["len"] <= 1.25 * a["len"]):
                continue
            pk = (a["eid"], b["eid"]) if a["eid"] < b["eid"] else (b["eid"], a["eid"])
            if pk in seen:
                continue
            seen.add(pk)
            q1 = fasta.fetch(a["chrom"], a["start"], a["end"])
            q2 = fasta.fetch(b["chrom"], b["start"], b["end"])
            if a["strand"] == "-":
                q1 = revcomp(q1)
            if b["strand"] == "-":
                q2 = revcomp(q2)
            ident, abp, _ = scorer.compare(q1, q2)
            if ident is not None and abp >= 80:
                dest_list.append(float(ident))

    for lmod, db in sorted(needed_md):
        pool = solos_by_md.get((lmod, db), [])
        if len(pool) < 2:
            pool = solos_by_md.get((lmod, max(0, db - 1)), []) + solos_by_md.get((lmod, min(6, db + 1)), [])
        _sample_pool(pool, 120, f0_md[(lmod, db)], same_model=True)

    for cls, db in sorted(needed_cd):
        pool = solos_by_cd.get((cls, db), [])
        _sample_pool(pool, 200, f0_cd[(cls, db)], same_model=True)
    return f0_md, f0_cd


def compute_pit(ident, lmod, cls, db, f0_md, f0_cd):
    if ident is None:
        return None
    ref = f0_md.get((lmod, db), [])
    if len(ref) < 20:
        ref = f0_cd.get((cls, db), [])
    if len(ref) < 10:
        return None
    arr = np.asarray(ref, dtype=float)
    u = (float(np.sum(arr < ident)) + 0.5 * float(np.sum(arr == ident)) + 0.5) / (len(arr) + 1.0)
    return round(float(u), 4)


def load_r3_halfA_only():
    """
    STRICT BLINDING RULE: Load logs/v08_ovn/r3_loci.tsv and IMMEDIATELY filter half == 'halfA'.
    NEVER inspect, count, or print any halfB row!
    """
    p = os.path.join(V05_DIR, "logs/v08_ovn/r3_loci.tsv")
    df = pd.read_csv(p, sep="\t", low_memory=False)
    df_a = df[df["half"] == "halfA"].copy()
    del df
    pockets_by_c = collections.defaultdict(list)
    for r in df_a.itertuples(index=False):
        pockets_by_c[r.chrom].append({
            "pocket_start": int(r.pocket_start),
            "pocket_end": int(r.pocket_end),
            "older_model": str(r.older_model),
            "older_class": str(r.older_class),
            "overlap_bp": int(r.overlap_bp),
            "status": str(r.status),
            "erv_ids": "" if pd.isna(r.erv_ids) else str(r.erv_ids),
        })
    return pockets_by_c


def query_r3_halfA(pockets_by_c, chrom, a_s, a_e, ab_s, ab_e, a_eid, b_eid):
    """Query strictly halfA R3 pockets; returns '' for any halfB chromosome."""
    if chrom not in ovn.HALF_A_H39:
        return ""
    plist = pockets_by_c.get(chrom, [])
    hits_ab = []
    hits_a = []
    hits_contr = []
    for p in plist:
        ps, pe = p["pocket_start"], p["pocket_end"]
        # Check if pocket encloses A+B (within +-50 bp)
        if ps <= ab_s + 50 and pe >= ab_e - 50:
            hits_ab.append(f"{p['status']}:{p['older_model']}({p['overlap_bp']}bp)")
        elif ps <= a_s + 50 and pe >= a_e - 50 and not (ps <= ab_s + 50 and pe >= ab_e - 50):
            hits_a.append(f"{p['status']}:{p['older_model']}({p['overlap_bp']}bp)")
        elif (ps < ab_e and pe > ab_s):
            # Partial overlap with A+B
            if (a_eid and a_eid in p["erv_ids"]) or (b_eid and b_eid in p["erv_ids"]):
                hits_contr.append(f"{p['status']}:{p['older_model']}({p['overlap_bp']}bp)")
    if hits_ab:
        return "encloses_AB|" + hits_ab[0]
    if hits_a:
        return "encloses_A_only|" + hits_a[0]
    if hits_contr:
        return "partial_overlap|" + hits_contr[0]
    return "none"


def power_census(chroms, base_elems_by_c, fk_map, max_raw=60000):
    """
    Power census on h39_dev at |m| <= 50, <= 100, <= 200:
      - Same-strand strict end-used LTR candidates (L is 5LTR or 3LTR of element A,
        and opposite side has same-model internal fragment in element B within max_raw)
      - Same-strand broader (any LTR between same-model internal fragments in two separate elements)
      - Opposite-strand configurations of the EXACT same geometry (two opposite-strand
        elements with same internal model across an end-used LTR or intervening LTR)
      - Distance to CP n=72 (0 errors needed for two-sided 95% CP u95 <= 5%).
    """
    # Verify exact CP threshold for 0 errors
    cp_n_needed = None
    for n in range(1, 200):
        u95 = float(stats.beta.ppf(0.975, 1, n))
        if u95 <= 0.05:
            cp_n_needed = n
            break

    tols = (50, 100, 200)
    same_strict = {t: set() for t in tols}
    same_broad = {t: set() for t in tols}
    opp_strict = {t: set() for t in tols}
    opp_broad = {t: set() for t in tols}

    for c in chroms:
        non_pe = [e for e in base_elems_by_c[c] if not e["peeled"] and e["fkeys"]]
        non_pe.sort(key=lambda e: (e["start"], e["end"]))
        n = len(non_pe)

        # 1. Same-strand scan
        for i in range(n):
            ea = non_pe[i]
            if "int" not in ea["roles"]:
                continue
            for j in range(i + 1, n):
                eb = non_pe[j]
                if eb["start"] - ea["end"] - 1 > max_raw:
                    break
                if eb["strand"] != ea["strand"]:
                    continue
                if "int" not in eb["roles"]:
                    if eb["struct"] != "solo_LTR":
                        # another same-strand non-LTR element intervenes -> stop if > 6 frags
                        pass
                    continue
                if eb["eff_class"] != ea["eff_class"]:
                    continue
                # Must have an LTR between the two internal chains (either as end of ea/eb or solo_LTR between i and j)
                st = ea["strand"]
                fa_fr = [fk_map[k] for k in ea["fkeys"] if k in fk_map]
                fb_fr = [fk_map[k] for k in eb["fkeys"] if k in fk_map]
                if st == "+":
                    up_e, dn_e = ea, eb
                    up_ints = [fk_map[k] for k, rl in zip(ea["fkeys"], ea["roles"]) if rl == "int" and k in fk_map]
                    dn_ints = [fk_map[k] for k, rl in zip(eb["fkeys"], eb["roles"]) if rl == "int" and k in fk_map]
                    has_end_ltr = ("3LTR" in ea["roles"]) or ("5LTR" in eb["roles"])
                else:
                    up_e, dn_e = eb, ea
                    up_ints = [fk_map[k] for k, rl in zip(eb["fkeys"], eb["roles"]) if rl == "int" and k in fk_map]
                    dn_ints = [fk_map[k] for k, rl in zip(ea["fkeys"], ea["roles"]) if rl == "int" and k in fk_map]
                    has_end_ltr = ("3LTR" in eb["roles"]) or ("5LTR" in ea["roles"])
                if not up_ints or not dn_ints:
                    continue
                # Check intervening same-strand elements between i and j: must be ONLY solo_LTRs (no intervening internal)
                mid_same = [non_pe[k] for k in range(i + 1, j) if non_pe[k]["strand"] == st]
                if any("int" in m["roles"] for m in mid_same):
                    break
                has_mid_solo = any(m["struct"] == "solo_LTR" and m["eff_class"] == ea["eff_class"] for m in mid_same)
                if not (has_end_ltr or has_mid_solo):
                    continue
                fa_i = up_ints[-1]
                fb_i = dn_ints[0]
                if fa_i["frame_model"] != fb_i["frame_model"]:
                    continue
                m_val = abs(fb_i["cons_start"] - fa_i["cons_end"] - 1)
                pair_key = (c, fa_i["fkey"], fb_i["fkey"])
                for t in tols:
                    if m_val <= t:
                        same_broad[t].add(pair_key)
                        if has_end_ltr:
                            same_strict[t].add(pair_key)

        # 2. Opposite-strand scan (exact 1-to-1 bijection: project eb onto ea's strand)
        for i in range(n):
            ea = non_pe[i]
            if "int" not in ea["roles"]:
                continue
            same_between = 0
            for j in range(i + 1, n):
                eb = non_pe[j]
                if eb["start"] - ea["end"] - 1 > max_raw:
                    break
                if eb["strand"] == ea["strand"]:
                    if "int" in eb["roles"]:
                        same_between += 1
                        if same_between > 2:
                            break
                    continue
                if "int" not in eb["roles"] or eb["eff_class"] != ea["eff_class"]:
                    continue
                st = ea["strand"]
                # Project eb onto ea's strand
                if st == "+":
                    # ea is upstream (5'->3' left to right), eb projected onto '+' is downstream
                    up_ints = [fk_map[k] for k, rl in zip(ea["fkeys"], ea["roles"]) if rl == "int" and k in fk_map]
                    # eb on '-' projected onto '+' flips its fragment order so its leftmost genomic int is first
                    eb_ints_gen = sorted([fk_map[k] for k, rl in zip(eb["fkeys"], eb["roles"]) if rl == "int" and k in fk_map], key=lambda f: f["start"])
                    dn_ints = eb_ints_gen
                    has_end_ltr = ("3LTR" in ea["roles"]) or ("3LTR" in eb["roles"])  # eb's genomic left end is its 3LTR on '-'
                else:
                    # ea is on '-' (right-to-left), so ea is downstream of eb (projected onto '-')
                    eb_ints_gen = sorted([fk_map[k] for k, rl in zip(eb["fkeys"], eb["roles"]) if rl == "int" and k in fk_map], key=lambda f: -f["end"])
                    up_ints = eb_ints_gen
                    dn_ints = [fk_map[k] for k, rl in zip(ea["fkeys"], ea["roles"]) if rl == "int" and k in fk_map]
                    has_end_ltr = ("5LTR" in ea["roles"]) or ("5LTR" in eb["roles"])
                mid_ltrs = [non_pe[k] for k in range(i + 1, j) if non_pe[k]["struct"] == "solo_LTR" and non_pe[k]["eff_class"] == ea["eff_class"]]
                if not (has_end_ltr or mid_ltrs):
                    continue
                if not up_ints or not dn_ints:
                    continue
                fa_i = up_ints[-1]
                fb_i = dn_ints[0]
                if fa_i["frame_model"] != fb_i["frame_model"]:
                    continue
                m_val = abs(fb_i["cons_start"] - fa_i["cons_end"] - 1)
                pair_key = (c, fa_i["fkey"], fb_i["fkey"])
                for t in tols:
                    if m_val <= t:
                        opp_broad[t].add(pair_key)
                        if has_end_ltr:
                            opp_strict[t].add(pair_key)

    out = {
        "cp_zero_error_n_for_u95_le_5pct": cp_n_needed,
        "cp_u95_at_72_zero_errors": round(float(stats.beta.ppf(0.975, 1, 72)), 5),
        "by_tolerance": {},
    }
    for t in tols:
        ns_s = len(same_strict[t])
        ns_b = len(same_broad[t])
        no_s = len(opp_strict[t])
        no_b = len(opp_broad[t])
        out["by_tolerance"][f"abs_m_le_{t}"] = {
            "same_strand_strict_end_ltr": ns_s,
            "same_strand_broad_any_ltr": ns_b,
            "opp_strand_strict_end_ltr": no_s,
            "opp_strand_broad_any_ltr": no_b,
            "shortfall_to_72_strict": max(0, cp_n_needed - ns_s),
            "shortfall_to_72_broad": max(0, cp_n_needed - ns_b),
            "min_cp_u95_if_0_errors_strict": round(float(stats.beta.ppf(0.975, 1, ns_s)), 4) if ns_s > 0 else 1.0,
            "min_cp_u95_if_0_errors_broad": round(float(stats.beta.ppf(0.975, 1, ns_b)), 4) if ns_b > 0 else 1.0,
        }
    return out


def extract_opp6_last_night(chroms, erv_by_chrom, base_elems_by_c, ne_by_chrom, ev, ev_lite, base_params, fam_counts, genome_len, wd):
    """
    Recover the exact 6 opposite-strand false joins from last night's F1 cross-fit run
    by re-calling frozen _opp_f1_new_joins_worker on the 16 opp micro-pairs with the
    already-saved work/v08_ovn_f1_bnd_calib.json (no full-chrom DP!).
    """
    bnd_data = json.load(open(os.path.join(V05_DIR, "work/v08_ovn_f1_bnd_calib.json")))
    cal_full, cal_ha, cal_hb = bnd_data["full"], bnd_data["halfA"], bnd_data["halfB"]
    ha = ovn.HALF_A_H39
    tasks = [
        (c, erv_by_chrom.get(c, []), base_elems_by_c[c], ne_by_chrom.get(c, []),
         ev.get("x2_by_chrom", {}).get(c, []), ev_lite, base_params,
         cal_full, (cal_hb if c in ha else cal_ha), fam_counts,
         ev["chrom_len"].get(c, 100_000_000), genome_len, ovn.HFA)
        for c in chroms
    ]
    res_list = ovn.run_ovn_bounded_pool(
        f1mod._opp_f1_new_joins_worker, tasks, step="f1_atlas_opp6",
        requested_workers=3, est_mem_per_worker_gib=2.0, watchdog=wd, need_disk_write=False,
    )
    # Also return exact fragment keys by running lightweight local extraction on those exact pairs
    opp_xf = []
    for c, rc in res_list:
        for ev_r in rc["opp_events"]["xfit"]:
            d = dict(ev_r)
            d["chrom"] = c
            opp_xf.append(d)
    return opp_xf


def main():
    ovn.set_single_thread_blas()
    t0 = time.time()
    wd = ovn.make_v08_ovn_watchdog()
    wd.check_and_wait("v08_f1_atlas", requested_workers=3, est_mem_per_worker_gib=2.5)

    out_dir = os.path.join(V05_DIR, "logs/v08_f1_design")
    os.makedirs(out_dir, exist_ok=True)
    chroms = ovn.DEV_CHROMS_H39

    print("[F1 Atlas] Loading frozen v0.7.1 inputs on h39_dev...", flush=True)
    base_params = json.load(open(os.path.join(V05_DIR, "config/v071_params.json")))
    erv_by_chrom = pickle.load(open(os.path.join(V05_DIR, "../neon/work/erv_fragments.pkl"), "rb"))
    ne_by_chrom = pickle.load(open(os.path.join(V05_DIR, "../neon/work/non_erv_insertions.pkl"), "rb"))
    ev = pickle.load(open(os.path.join(V05_DIR, "work/v06_ev_h39_wg.pkl"), "rb"))
    ev_lite = ovn.build_ev_lite(ev)
    fam_counts = ovn.build_fam_counts(erv_by_chrom)
    genome_len = sum(ev["chrom_len"].values())
    base_elems_by_c, base_seams = ovn.load_v071_baseline(os.path.join(V05_DIR, "out_v071"), chroms, erv_by_chrom)
    fk_map = {f["fkey"]: f for c in chroms for f in erv_by_chrom.get(c, ())}

    # Index v0.7.1 elements by element_id and by fragment_key
    el_by_id = {}
    fk_to_el = {}
    for c in chroms:
        for e in base_elems_by_c[c]:
            el_by_id[e["element_id"]] = e
            for fk in e["fkeys"]:
                fk_to_el[fk] = e

    # Load STRICTLY R3 halfA calibration pockets (NEVER read/count/print halfB!)
    r3_halfA_pockets = load_r3_halfA_only()
    print(f"  [F1 Atlas] Loaded R3 halfA ONLY pockets across {len(r3_halfA_pockets)} halfA chroms (halfB blinded).", flush=True)

    # Load recurrent keys & Block 1a term decomposition
    df_rk = pd.read_csv(os.path.join(V05_DIR, "logs/v08_ovn/f1_recurrent_keys.tsv"), sep="\t")
    rk_rows = [r._asdict() for r in df_rk.itertuples(index=False)]
    df_diag = pd.read_csv(os.path.join(V05_DIR, "logs/v08_ovn/f1_diag_terms.tsv"), sep="\t")
    diag_by_cand = {r.cand_id: r._asdict() for r in df_diag.itertuples(index=False)}

    # ------------------------------------------------------------------
    # 1. ASSEMBLE THE UNION OF ALL 5 CASE ORIGINS
    # ------------------------------------------------------------------
    # Key each case by canonical tuple (chrom, strand, fa_int_fkey, fb_int_fkey, ltr_fkeys_tuple)
    # OR if split-only (no int_int), by (chrom, strand, elem_a_id, ltr_fkeys_tuple).
    cases_map = {}

    def _register_case(chrom, strand, ea, eb, fa_i, fb_i, l_fkeys, origin_tag, extra=None):
        l_tup = tuple(sorted(l_fkeys))
        fa_k = fa_i["fkey"] if fa_i is not None else ""
        fb_k = fb_i["fkey"] if fb_i is not None else ""
        # Canonical locus dedup key: overlap on same chrom, strand, and LTR (or same fa/fb)
        ckey = None
        for existing_k, obj in cases_map.items():
            if obj["chrom"] != chrom or obj["strand"] != strand:
                continue
            if l_tup and obj["ltr_fkeys"] and (set(l_tup) & set(obj["ltr_fkeys"])):
                ckey = existing_k
                break
            if fa_k and fb_k and obj["fa_fkey"] == fa_k and obj["fb_fkey"] == fb_k:
                ckey = existing_k
                break
            if ea is not None and eb is not None and obj["ea_id"] and obj["eb_id"]:
                if {ea["element_id"], eb["element_id"]} == {obj["ea_id"], obj["eb_id"]}:
                    ckey = existing_k
                    break
        if ckey is None:
            ckey = (chrom, strand, fa_k, fb_k, l_tup, ea["element_id"] if ea else "", eb["element_id"] if eb else "")
            cases_map[ckey] = {
                "chrom": chrom, "strand": strand,
                "ea": ea, "eb": eb,
                "ea_id": ea["element_id"] if ea else "",
                "eb_id": eb["element_id"] if eb else "",
                "fa_i": fa_i, "fb_i": fb_i,
                "fa_fkey": fa_k, "fb_fkey": fb_k,
                "ltr_fkeys": l_tup,
                "origins": set(),
                "extra": {},
            }
        obj = cases_map[ckey]
        obj["origins"].add(origin_tag)
        # Upgrade missing ea/eb/fa/fb/l_fkeys if a richer source fills them in
        if obj["fa_i"] is None and fa_i is not None:
            obj["fa_i"], obj["fa_fkey"] = fa_i, fa_k
        if obj["fb_i"] is None and fb_i is not None:
            obj["fb_i"], obj["fb_fkey"] = fb_i, fb_k
        if not obj["ltr_fkeys"] and l_tup:
            obj["ltr_fkeys"] = l_tup
        if obj["ea"] is None and ea is not None:
            obj["ea"], obj["ea_id"] = ea, ea["element_id"]
        if obj["eb"] is None and eb is not None:
            obj["eb"], obj["eb_id"] = eb, eb["element_id"]
        if extra:
            obj["extra"].update(extra)

    def _find_best_span_case(chrom, s, e, strand_hint=None):
        """Find (ea, eb, fa_i, fb_i, l_fkeys) from v0.7.1 elements overlapping [s, e] (including peeled nested elements)."""
        ov = [
            el for el in base_elems_by_c[chrom]
            if el["end"] >= s and el["start"] <= e
            and (strand_hint is None or el["strand"] == strand_hint)
        ]
        if not ov:
            return None
        # Pick dominant strand
        st = strand_hint or collections.Counter(x["strand"] for x in ov).most_common(1)[0][0]
        ov = [x for x in ov if x["strand"] == st]
        # Gather all fragments in transcription order
        all_f = []
        for el in ov:
            for fk, rl in zip(el["fkeys"], el["roles"]):
                if fk in fk_map:
                    all_f.append((fk_map[fk], rl, el))
        if st == "+":
            all_f.sort(key=lambda z: (z[0]["start"], z[0]["end"]))
        else:
            all_f.sort(key=lambda z: (-z[0]["end"], -z[0]["start"]))
        # Find best pair of internal fragments in DIFFERENT elements (or same model) bracketing >=1 LTR
        best = None
        for i in range(len(all_f)):
            fi, rli, eli = all_f[i]
            if fi["part"] != "internal":
                continue
            for j in range(i + 2, len(all_f)):
                fj, rlj, elj = all_f[j]
                if fj["part"] != "internal":
                    continue
                if fi["frame_model"] != fj["frame_model"]:
                    continue
                mids = [all_f[k] for k in range(i + 1, j)]
                ltr_mids = [z for z in mids if z[0]["part"] == "LTR"]
                if not ltr_mids:
                    continue
                m_val = abs(fj["cons_start"] - fi["cons_end"] - 1)
                diff_el = (eli["element_id"] != elj["element_id"])
                end_ltr = any(z[1] in ("5LTR", "3LTR") for z in ltr_mids)
                # Prefer different elements, end_ltr, smaller |m|
                rank = (0 if diff_el else 1, 0 if end_ltr else 1, m_val)
                if best is None or rank < best[0]:
                    # Determine A (element owning L as 5LTR/3LTR) and B (other internal element)
                    l_owners = [z[2] for z in ltr_mids if z[1] in ("5LTR", "3LTR")]
                    if l_owners:
                        ea_c = l_owners[0]
                        eb_c = elj if ea_c["element_id"] == eli["element_id"] else eli
                    else:
                        ea_c, eb_c = eli, elj
                    best = (rank, st, ea_c, eb_c, fi, fj, [z[0]["fkey"] for z in ltr_mids])
        if best is not None:
            return best[1:]
        # Fallback: single element broken by F1 (e.g. split-only)
        ltr_els = [x for x in ov if "5LTR" in x["roles"] or "3LTR" in x["roles"]]
        ea_c = ltr_els[0] if ltr_els else ov[0]
        eb_c = next((x for x in ov if x["element_id"] != ea_c["element_id"]), None)
        l_fks = [k for k, rl in zip(ea_c["fkeys"], ea_c["roles"]) if rl in ("5LTR", "3LTR")]
        ints = [fk_map[k] for k, rl in zip(ea_c["fkeys"], ea_c["roles"]) if rl == "int" and k in fk_map]
        return (st, ea_c, eb_c, ints[0] if ints else None, ints[-1] if len(ints) > 1 else None, l_fks)

    # (a) strict32
    df_cands = pd.read_csv(os.path.join(V05_DIR, "logs/v08_ovn/f1_candidates.tsv"), sep="\t")
    for r in df_cands.itertuples(index=False):
        ea = el_by_id.get(r.elem_a_id)
        eb = el_by_id.get(r.elem_b_id)
        # Ensure A is the element that owns L as 5LTR or 3LTR
        l_fks = [x.strip() for x in str(r.ltr_fkeys).replace(",", ";").split(";") if x.strip()]
        l_owner = fk_to_el.get(l_fks[0]) if l_fks else None
        if l_owner is not None and eb is not None and l_owner["element_id"] == eb["element_id"]:
            ea, eb = eb, ea
        fa_i = fk_map.get(r.fa_int_fkey)
        fb_i = fk_map.get(r.fb_int_fkey)
        _register_case(r.chrom, r.strand, ea, eb, fa_i, fb_i, l_fks, "strict32", extra={"cand_id": r.cand_id, "strict_has_false_complete": bool(r.has_false_complete)})

    # (b) changed58 (f1_xfit rows from f1_changed_elements.tsv)
    df_chg = pd.read_csv(os.path.join(V05_DIR, "logs/v08_ovn/f1_changed_elements.tsv"), sep="\t")
    df_chg_xf = df_chg[df_chg["mode"] == "f1_xfit"].copy()
    for r in df_chg_xf.itertuples(index=False):
        found = _find_best_span_case(r.chrom, int(r.start), int(r.end), strand_hint=r.strand)
        if found is None:
            continue
        st, ea, eb, fa_i, fb_i, l_fks = found
        is_b3 = any(r.chrom == bc and abs(int(r.start) - bs) <= 500 and abs(int(r.end) - be) <= 500 for bc, bs, be in BROKEN3_SPECS)
        _register_case(
            r.chrom, st, ea, eb, fa_i, fb_i, l_fks, "changed58",
            extra={
                "f1_xfit_group": str(r.group),
                "f1_xfit_n_new_seams": int(r.n_new_seams),
                "f1_xfit_v071_structs": str(r.v071_structs),
                "f1_xfit_structs": str(r.f1_structs),
                "is_broken_supported3": is_b3,
            },
        )

    # (c) named3
    for nlbl, nc, ns, ne in NAMED3_SPECS:
        found = _find_best_span_case(nc, ns, ne)
        if found is not None:
            st, ea, eb, fa_i, fb_i, l_fks = found
            _register_case(nc, st, ea, eb, fa_i, fb_i, l_fks, "named3", extra={"named3_label": nlbl})

    # (d) chat15
    df_c15 = pd.read_csv(os.path.join(V05_DIR, "logs/v08_feas/eval_only/eval_only_internal_ltr_chat15.tsv"), sep="\t", comment="#")
    for idx_c, r in enumerate(df_c15.itertuples(index=False), 1):
        ch, se = str(r.igv).split(":")
        s_, e_ = [int(x) for x in se.split("-")]
        found = _find_best_span_case(ch, s_ + 2000, e_ - 2000)
        if found is not None:
            st, ea, eb, fa_i, fb_i, l_fks = found
            _register_case(ch, st, ea, eb, fa_i, fb_i, l_fks, "chat15", extra={"chat15_idx": idx_c})

    # (e) split44 from work/v08_feas_e2_ckpt/*.pkl
    sp44_cnt = 0
    for c in chroms:
        e2d = pickle.load(open(os.path.join(V05_DIR, f"work/v08_feas_e2_ckpt/{c}.pkl"), "rb"))
        for t in e2d["shared_tandems"]:
            ia = [fk_map[k] for k, rl in zip(t["a_fkeys"], t["a_roles"]) if rl == "int" and k in fk_map]
            ib = [fk_map[k] for k, rl in zip(t["b_fkeys"], t["b_roles"]) if rl == "int" and k in fk_map]
            if ia and ib and ia[-1]["frame_model"] == ib[0]["frame_model"] and ib[0]["cons_start"] >= ia[-1]["cons_end"] - 200:
                sp44_cnt += 1
                ea = fk_to_el.get(t["a_fkeys"][0])
                eb = fk_to_el.get(t["b_fkeys"][0])
                l_fks = list(t.get("shared_ltr_fkeys", ()))
                if not l_fks:
                    # Extract shared LTR from owner
                    if t["owner"] == "a_3LTR":
                        l_fks = [k for k, rl in zip(t["a_fkeys"], t["a_roles"]) if rl == "3LTR"]
                    else:
                        l_fks = [k for k, rl in zip(t["b_fkeys"], t["b_roles"]) if rl == "5LTR"]
                # Make A the owner of L
                if t["owner"] == "b_5LTR":
                    ea, eb = eb, ea
                _register_case(c, t["strand"], ea, eb, ia[-1], ib[0], l_fks, "split44", extra={"split44_idx": sp44_cnt})

    print(
        f"  [F1 Atlas] Union size = {len(cases_map)} unique cases "
        f"(strict32={sum('strict32' in x['origins'] for x in cases_map.values())}, "
        f"changed58={sum('changed58' in x['origins'] for x in cases_map.values())}, "
        f"named3={sum('named3' in x['origins'] for x in cases_map.values())}, "
        f"chat15={sum('chat15' in x['origins'] for x in cases_map.values())}, "
        f"split44={sum('split44' in x['origins'] for x in cases_map.values())})",
        flush=True,
    )

    # ------------------------------------------------------------------
    # 2. COMPUTE ALL H_end, H_inside, AND CONTEXT EVIDENCE FOR EVERY CASE
    # ------------------------------------------------------------------
    fasta = IndexedFasta(ovn.HFA)
    scorer = LTRIdentityScorer()
    x2_by_c = ev.get("x2_by_chrom", {})

    # Pre-scan needed (lmod, div_bin) and (cls, div_bin) for f0 PIT reference
    needed_md = set()
    needed_cd = set()
    for obj in cases_map.values():
        ea = obj["ea"]
        if ea is not None and ea["struct"] == "5LTR-int-3LTR":
            l5 = [fk_map[k] for k, rl in zip(ea["fkeys"], ea["roles"]) if rl == "5LTR" and k in fk_map]
            l3 = [fk_map[k] for k, rl in zip(ea["fkeys"], ea["roles"]) if rl == "3LTR" and k in fk_map]
            if l5 and l3:
                d_avg = 0.5 * (float(l5[0]["div"]) + float(l3[0]["div"]))
                db = div_bin_idx(d_avg)
                needed_md.add((l5[0]["frame_model"], db))
                needed_cd.add((l5[0]["eff_class"], db))
    print(f"  [F1 Atlas] Building f0 PIT reference for {len(needed_md)} model bins & {len(needed_cd)} class bins...", flush=True)
    f0_md, f0_cd = build_f0_pit_reference(base_elems_by_c, fk_map, fasta, scorer, needed_md, needed_cd)

    # Precompute per-chrom helpers for frozen evaluate_seam decomposition
    pe_by_c = {}
    pos_ms_by_c = {}
    x2_starts_by_c = {}
    for c in chroms:
        pe_sp = sorted(
            [(int(e["start"]), int(e["end"]), 15.0,
              ("tsd" if e["tier"] == "T1" else ("complete" if e["struct"] in ("5LTR-int-3LTR", "solo_LTR") else "weak")),
              e["element_id"])
             for e in base_elems_by_c[c] if e["peeled"]],
            key=lambda x: x[0],
        )
        pe_by_c[c] = (pe_sp, [x[0] for x in pe_sp])
        pm = collections.defaultdict(list)
        for f in erv_by_chrom.get(c, ()):
            if not f["is_non_erv"]:
                pm[(f["frame_model"], f["strand"])].append(f["start"])
        for k in pm:
            pm[k].sort()
        pos_ms_by_c[c] = pm
        x2_c = sorted(x2_by_c.get(c, []), key=lambda x: x["start"])
        x2_starts_by_c[c] = (x2_c, [x["start"] for x in x2_c])

    # Load bnd_calib full for computing exact last-night LLR_bnd penalty on every case
    bnd_full = json.load(open(os.path.join(V05_DIR, "work/v08_ovn_f1_bnd_calib.json")))["full"]

    atlas_rows = []
    primate_A_elems = []
    primate_AB_elems = []
    sorted_cases = sorted(
        cases_map.values(),
        key=lambda o: (
            ovn.DEV_CHROMS_H39.index(o["chrom"]),
            min(
                [fk_map[k]["start"] for k in (list(o["ltr_fkeys"]) + [o["fa_fkey"], o["fb_fkey"]]) if k in fk_map],
                default=(int(o["ea"]["start"]) if o["ea"] else 0),
            ),
        ),
    )

    for idx_case, obj in enumerate(sorted_cases, 1):
        cid = f"F1A{idx_case:03d}"
        c = obj["chrom"]
        st = obj["strand"]
        ea = obj["ea"]
        eb = obj["eb"]
        fa_i = obj["fa_i"]
        fb_i = obj["fb_i"]
        l_frags = [fk_map[k] for k in obj["ltr_fkeys"] if k in fk_map]
        l_frags.sort(key=lambda f: f["start"])
        extra = obj["extra"]

        # Determine merged span A+B (excluding L as internal child)
        a_fks = list(ea["fkeys"]) if ea else []
        b_fks = list(eb["fkeys"]) if (eb and (ea is None or eb["element_id"] != ea["element_id"])) else []
        ab_fks_all = list(dict.fromkeys(a_fks + b_fks))
        l_fk_set = set(obj["ltr_fkeys"])
        ab_frags_no_l = [fk_map[k] for k in ab_fks_all if k in fk_map and k not in l_fk_set]
        if st == "+":
            ab_frags_no_l.sort(key=lambda f: (f["start"], f["end"]))
        else:
            ab_frags_no_l.sort(key=lambda f: (-f["end"], -f["start"]))

        # Assign roles to merged A+B (excluding L)
        ab_roles = []
        seen_int = False
        for f in ab_frags_no_l:
            if f["part"] == "internal":
                ab_roles.append("int")
                seen_int = True
            else:
                ab_roles.append("3LTR" if seen_int else "5LTR")
        ab_roles = tuple(ab_roles)
        ab_struct = rec03.get_structure(ab_roles, ab_frags_no_l) if ab_frags_no_l else "none"
        ab_s = min(f["start"] for f in ab_frags_no_l) if ab_frags_no_l else (ea["start"] if ea else 0)
        ab_e = max(f["end"] for f in ab_frags_no_l) if ab_frags_no_l else (ea["end"] if ea else 0)
        # Full locus span including L
        all_s = min([ab_s] + [f["start"] for f in l_frags])
        all_e = max([ab_e] + [f["end"] for f in l_frags])
        igv = f"{c}:{max(1, all_s - 2000)}-{all_e + 2000}"

        # Identify L's role in A
        l_role_in_a = "solo_or_none"
        if ea is not None and l_fk_set:
            rls_l = [rl for fk, rl in zip(ea["fkeys"], ea["roles"]) if fk in l_fk_set]
            if rls_l:
                l_role_in_a = rls_l[0]

        # ---- H_end Evidence ----
        # (1) Exact family-length outer TSD around A ending at L (only if A is complete 5LTR-int-3LTR ending/starting at L)
        a_is_complete_at_l = bool(ea is not None and ea["struct"] == "5LTR-int-3LTR" and l_role_in_a in ("5LTR", "3LTR"))
        if a_is_complete_at_l:
            ea_frags = [fk_map[k] for k in ea["fkeys"] if k in fk_map]
            a_tsd = eval_outer_tsd_span(fasta, ev, c, int(ea["start"]), int(ea["end"]), ea_frags, ea["roles"], ea["strand"])
        else:
            a_tsd = {"elig": False, "tight": False, "exact": False, "k": 5, "wear_max": 9999, "motif": ""}
        # Also check if B itself is a complete element with an exact outer TSD (e.g., chr1:102592782 nested T4 inside T1!)
        b_is_complete = bool(eb is not None and eb["struct"] == "5LTR-int-3LTR" and (ea is None or eb["element_id"] != ea["element_id"]))
        if b_is_complete:
            eb_frags = [fk_map[k] for k in eb["fkeys"] if k in fk_map]
            b_tsd = eval_outer_tsd_span(fasta, ev, c, int(eb["start"]), int(eb["end"]), eb_frags, eb["roles"], eb["strand"])
        else:
            b_tsd = {"elig": False, "tight": False, "exact": False, "k": 5, "wear_max": 9999, "motif": ""}

        # (2) 5'-3' LTR identity between L and A's other LTR + PIT vs f0 + X2 covering A
        a_ltr_ident = None
        a_ltr_pit = None
        a_ltr_same_mod = False
        a_has_x2 = False
        a_x2_id = ""
        if a_is_complete_at_l:
            l5_a = [fk_map[k] for k, rl in zip(ea["fkeys"], ea["roles"]) if rl == "5LTR" and k in fk_map]
            l3_a = [fk_map[k] for k, rl in zip(ea["fkeys"], ea["roles"]) if rl == "3LTR" and k in fk_map]
            if l5_a and l3_a:
                s5, e5 = min(f["start"] for f in l5_a), max(f["end"] for f in l5_a)
                s3, e3 = min(f["start"] for f in l3_a), max(f["end"] for f in l3_a)
                q5 = fasta.fetch(c, s5, e5)
                q3 = fasta.fetch(c, s3, e3)
                if ea["strand"] == "-":
                    q5, q3 = revcomp(q5), revcomp(q3)
                ident_v, abp_v, _ = scorer.compare(q5, q3)
                if ident_v is not None and abp_v >= 80:
                    a_ltr_ident = round(float(ident_v), 2)
                    d_avg = 0.5 * (float(l5_a[0]["div"]) + float(l3_a[0]["div"]))
                    a_ltr_pit = compute_pit(a_ltr_ident, l5_a[0]["frame_model"], l5_a[0]["eff_class"], div_bin_idx(d_avg), f0_md, f0_cd)
                a_ltr_same_mod = bool(l5_a[0]["frame_model"] == l3_a[0]["frame_model"])
            x2_c, x2_st = x2_starts_by_c[c]
            ec_tmp = {}
            end_ev_a = rec03.evaluate_outer_ends(
                fasta, scorer, c, x2_c, x2_st,
                [fk_map[k] for k in ea["fkeys"] if k in fk_map], ea["roles"], base_params, ec_tmp, ev=ev_lite,
            )
            if end_ev_a and end_ev_a.get("x2_id"):
                a_has_x2 = True
                a_x2_id = str(end_ev_a["x2_id"])

        # (3) B start offset (and upstream fa end offset)
        fb_start_bp = int(max(0, fb_i["cons_start"] - 1)) if fb_i is not None else 99999
        fb_start_frac = round(fb_start_bp / max(1, int(fb_i["frame_model_len"])), 4) if fb_i is not None else 1.0
        fa_end_bp = int(max(0, fa_i["frame_model_len"] - fa_i["cons_end"])) if fa_i is not None else 99999
        fa_end_frac = round(fa_end_bp / max(1, int(fa_i["frame_model_len"])), 4) if fa_i is not None else 1.0
        b_starts_le200 = bool(fb_i is not None and fb_start_bp <= 200)

        # ---- H_inside Evidence ----
        # (1) Consensus continuity across L
        same_int_mod = bool(fa_i is not None and fb_i is not None and fa_i["frame_model"] == fb_i["frame_model"])
        m_bp = int(fb_i["cons_start"] - fa_i["cons_end"] - 1) if (fa_i is not None and fb_i is not None) else 99999
        cont_m50 = bool(same_int_mod and abs(m_bp) <= 50)

        # (2) L's own exact family-length TSD
        l_tsd = eval_ltr_own_tsd(fasta, ev, c, l_frags)

        # (3) div(L) - div(host internal) vs frozen peel tolerance (5.7%)
        ltr_div = (
            sum(f["div"] * (f["end"] - f["start"] + 1) for f in l_frags) / max(1, sum(f["end"] - f["start"] + 1 for f in l_frags))
            if l_frags else float("nan")
        )
        host_ints = [f for f in ab_frags_no_l if f["part"] == "internal"]
        host_div_mean = (
            sum(f["div"] * (f["end"] - f["start"] + 1) for f in host_ints) / max(1, sum(f["end"] - f["start"] + 1 for f in host_ints))
            if host_ints else float("nan")
        )
        host_div_max = max([f["div"] for f in (fa_i, fb_i) if f is not None], default=float("nan"))
        div_diff_signed = round(ltr_div - host_div_mean, 3) if (not math.isnan(ltr_div) and not math.isnan(host_div_mean)) else float("nan")
        l_younger_gt_tol = bool(
            not math.isnan(ltr_div) and not math.isnan(host_div_max)
            and (host_div_max - ltr_div) > float(base_params["div_peel_tol"])
        )

        # (4) Recurrence key lookup against Block 1c null-calibrated keys
        host_mod = fa_i["frame_model"] if fa_i is not None else (host_ints[0]["frame_model"] if host_ints else "")
        ltr_mod = l_frags[0]["frame_model"] if l_frags else ""
        cons_pos = round(0.5 * (fa_i["cons_end"] + fb_i["cons_start"]), 1) if (fa_i is not None and fb_i is not None) else float("nan")
        rel_orient = "same" if (l_frags and l_frags[0]["strand"] == st) else "opp"
        rec_key_id = ""
        rec_indep = 0
        rec_k_model = 999
        rec_pass = False
        if not math.isnan(cons_pos) and host_mod and ltr_mod:
            for rk in rk_rows:
                if rk["host_model"] == host_mod and rk["ltr_model"] == ltr_mod and rk["rel_orient"] == rel_orient and abs(float(rk["med_cons_pos"]) - cons_pos) <= 25.0:
                    rec_key_id = str(rk["key_id"])
                    rec_indep = int(rk["indep_loci"])
                    rec_k_model = int(rk["k_model_thresh"])
                    rec_pass = bool(rk["pass_null_calibrated"])
                    break

        # (5) Exact family-length outer TSD around merged span A+B
        if ab_struct == "5LTR-int-3LTR":
            ab_tsd = eval_outer_tsd_span(fasta, ev, c, ab_s, ab_e, ab_frags_no_l, ab_roles, st)
        else:
            ab_tsd = {"elig": False, "tight": False, "exact": False, "k": 5, "wear_max": 9999, "motif": ""}

        # (6) R3 halfA pocket status ONLY (blank for halfB without looking!)
        r3_status = query_r3_halfA(
            r3_halfA_pockets, c,
            int(ea["start"]) if ea else ab_s, int(ea["end"]) if ea else ab_e,
            ab_s, ab_e,
            ea["element_id"] if ea else "", eb["element_id"] if eb else "",
        )

        # ---- Local frozen evaluate_seam decomposition (Block 1a context + join score across L) ----
        ne_list = ne_by_chrom.get(c, [])
        ne_starts = [x[0] for x in ne_list]
        pe_sp, pe_st = pe_by_c[c]
        clen = ev["chrom_len"].get(c, 100_000_000)
        join_unpeeled = float("nan")
        join_peeled = float("nan")
        split_seam_sc = float("nan")
        split_bnd_llr = 0.0
        dominant_term = ""

        if fa_i is not None and fb_i is not None and l_frags:
            sm_unp = evaluate_seam(
                fa_i, fb_i, ev_lite, base_params, ne_starts, ne_list, pe_st, pe_sp,
                pos_ms_by_c[c], fam_counts, clen, genome_len, skipped_frags=tuple(l_frags),
                fasta=fasta, chrom=c, te_tsd_fn=check_non_erv_tsd,
            )
            if sm_unp is not None:
                join_unpeeled = round(float(sm_unp["score"]), 3)
            # Treat L as peeled insert (exact frozen evaluate_seam with internal_ltr_not_end=True OR peeled span)
            p_ins = dict(base_params, internal_ltr_not_end=True)
            sm_ins = evaluate_seam(
                fa_i, fb_i, ev_lite, p_ins, ne_starts, ne_list, pe_st, pe_sp,
                pos_ms_by_c[c], fam_counts, clen, genome_len, skipped_frags=tuple(l_frags),
                fasta=fasta, chrom=c, te_tsd_fn=check_non_erv_tsd,
            )
            if sm_ins is not None:
                join_peeled = round(float(sm_ins["score"]), 3)
            # Split seam score (the v0.7.1 LTR-int seam touching L)
            if l_role_in_a == "3LTR":
                sm_sp = evaluate_seam(
                    fa_i, l_frags[0], ev_lite, base_params, ne_starts, ne_list, pe_st, pe_sp,
                    pos_ms_by_c[c], fam_counts, clen, genome_len, skipped_frags=(),
                    fasta=fasta, chrom=c, te_tsd_fn=check_non_erv_tsd,
                )
                split_bnd_llr = round(float(f1mod.lookup_boundary_llr(bnd_full, "int_3LTR", fa_end_frac)), 3)
            elif l_role_in_a == "5LTR":
                sm_sp = evaluate_seam(
                    l_frags[-1], fb_i, ev_lite, base_params, ne_starts, ne_list, pe_st, pe_sp,
                    pos_ms_by_c[c], fam_counts, clen, genome_len, skipped_frags=(),
                    fasta=fasta, chrom=c, te_tsd_fn=check_non_erv_tsd,
                )
                split_bnd_llr = round(float(f1mod.lookup_boundary_llr(bnd_full, "5LTR_int", fb_start_frac)), 3)
            else:
                sm_sp = None
            if sm_sp is not None:
                split_seam_sc = round(float(sm_sp["score"]), 3)

            if extra.get("cand_id") and extra["cand_id"] in diag_by_cand:
                dg = diag_by_cand[extra["cand_id"]]
                dominant_term = f"peel_blocked({dg.get('peel_block_reason','')});S_extra={dg.get('unpeel_S_extra','')};split_seam={dg.get('split_seam_score','')}+end={dg.get('split_end_bonus','')}"
            else:
                dominant_term = f"join_unp={join_unpeeled};join_ins={join_peeled};split_seam={split_seam_sc};bnd_llr={split_bnd_llr}"

        # Queue elements for descriptive primate adjudication
        if ea is not None and len(ea["fkeys"]) >= 2:
            primate_A_elems.append({
                "element_id": f"{cid}_A", "chrom": c, "start": int(ea["start"]), "end": int(ea["end"]),
                "strand": st, "fkeys": ea["fkeys"], "tier": ea["tier"], "struct": ea["struct"],
            })
        if len(ab_frags_no_l) >= 2:
            primate_AB_elems.append({
                "element_id": f"{cid}_AB", "chrom": c, "start": ab_s, "end": ab_e,
                "strand": st, "fkeys": tuple(f["fkey"] for f in ab_frags_no_l),
                "tier": ea["tier"] if ea else "T4", "struct": ab_struct,
            })

        # Evidence flags for summary configuration classification (provisional descriptive flags)
        has_h_end_tsd = bool(a_tsd["exact"] or a_tsd["tight"])
        has_h_end_bstart = bool(b_starts_le200)
        has_h_end_id75 = bool(a_ltr_pit is not None and a_ltr_pit >= 0.75)
        has_h_end_base = bool(has_h_end_tsd or has_h_end_bstart)

        has_h_in_ltsd = bool(l_tsd["exact"] or l_tsd["tight"])
        has_h_in_young = bool(l_younger_gt_tol)
        has_h_in_rec = bool(rec_pass)
        has_h_in_abtsd = bool(ab_tsd["exact"] or ab_tsd["tight"])
        has_h_in_base = bool(cont_m50 and (has_h_in_ltsd or has_h_in_young or has_h_in_rec or has_h_in_abtsd))

        if has_h_end_base and has_h_in_base:
            cfg = "both_conflict"
        elif has_h_end_base:
            cfg = "H_end_only"
        elif has_h_in_base:
            cfg = "H_inside_only"
        else:
            cfg = "neither"

        erv_cls = ea["eff_class"] if ea is not None else (fa_i["eff_class"] if fa_i is not None else "other")
        atlas_rows.append({
            "case_id": cid,
            "igv_coords_2kb": igv,
            "chrom": c,
            "half": "halfA" if c in ovn.HALF_A_H39 else "halfB",
            "strand": st,
            "erv_class": ovn.CLASS_MAP.get(erv_cls, erv_cls),
            "origins": ",".join(sorted(obj["origins"])),
            "in_strict32": "strict32" in obj["origins"],
            "in_changed58": "changed58" in obj["origins"],
            "in_named3": "named3" in obj["origins"],
            "in_chat15": "chat15" in obj["origins"],
            "in_split44": "split44" in obj["origins"],
            "is_broken_supported3": bool(extra.get("is_broken_supported3", False)),
            "named3_label": extra.get("named3_label", ""),
            "strict_has_false_complete": bool(extra.get("strict_has_false_complete", False)),
            "f1_xfit_group": extra.get("f1_xfit_group", ""),
            "elem_a_id": ea["element_id"] if ea else "",
            "elem_a_struct": ea["struct"] if ea else "",
            "elem_a_tier": ea["tier"] if ea else "",
            "elem_b_id": eb["element_id"] if eb else "",
            "elem_b_struct": eb["struct"] if eb else "",
            "elem_b_tier": eb["tier"] if eb else "",
            "l_role_in_a": l_role_in_a,
            "host_int_model": host_mod,
            "ltr_model": ltr_mod,
            "ltr_start": l_frags[0]["start"] if l_frags else 0,
            "ltr_end": l_frags[-1]["end"] if l_frags else 0,
            "ltr_len_bp": (l_frags[-1]["end"] - l_frags[0]["start"] + 1) if l_frags else 0,
            "fa_fkey": obj["fa_fkey"],
            "fb_fkey": obj["fb_fkey"],
            "ltr_fkeys": ";".join(obj["ltr_fkeys"]),
            # H_end evidence
            "h_end_a_complete_at_l": a_is_complete_at_l,
            "h_end_a_outer_tsd_tight": a_tsd["tight"],
            "h_end_a_outer_tsd_exact": a_tsd["exact"],
            "h_end_a_outer_tsd_k": a_tsd["k"],
            "h_end_a_outer_tsd_motif": a_tsd["motif"],
            "h_end_a_outer_wear_max": a_tsd["wear_max"],
            "h_end_b_complete": b_is_complete,
            "h_end_b_outer_tsd_exact": bool(b_tsd["exact"] or b_tsd["tight"]),
            "h_end_b_outer_tsd_motif": b_tsd["motif"],
            "h_end_a_ltr_ident": "" if a_ltr_ident is None else a_ltr_ident,
            "h_end_a_ltr_pit_f0": "" if a_ltr_pit is None else a_ltr_pit,
            "h_end_a_ltr_same_model": a_ltr_same_mod,
            "h_end_a_has_x2_id_derived": a_has_x2,
            "h_end_a_x2_id": a_x2_id,
            "h_end_fb_start_offset_bp": fb_start_bp,
            "h_end_fb_start_offset_frac": fb_start_frac,
            "h_end_fa_end_offset_bp": fa_end_bp,
            "h_end_fa_end_offset_frac": fa_end_frac,
            "h_end_b_starts_le200": b_starts_le200,
            # H_inside evidence
            "h_in_same_int_model": same_int_mod,
            "h_in_m_bp": m_bp,
            "h_in_cont_m50": cont_m50,
            "h_in_l_own_tsd_tight": l_tsd["tight"],
            "h_in_l_own_tsd_exact": l_tsd["exact"],
            "h_in_l_own_tsd_r7": l_tsd["r7"],
            "h_in_l_own_tsd_motif": l_tsd["motif"],
            "h_in_ltr_div": "" if math.isnan(ltr_div) else round(ltr_div, 2),
            "h_in_host_div_mean": "" if math.isnan(host_div_mean) else round(host_div_mean, 2),
            "h_in_host_div_max": "" if math.isnan(host_div_max) else round(host_div_max, 2),
            "h_in_div_diff_l_minus_host": "" if math.isnan(div_diff_signed) else div_diff_signed,
            "h_in_l_younger_gt_peel_tol": l_younger_gt_tol,
            "h_in_cons_pos": "" if math.isnan(cons_pos) else cons_pos,
            "h_in_rel_orient": rel_orient,
            "h_in_rec_key_id": rec_key_id,
            "h_in_rec_indep_loci": rec_indep,
            "h_in_rec_k_model": rec_k_model,
            "h_in_rec_pass": rec_pass,
            "h_in_ab_struct": ab_struct,
            "h_in_ab_outer_tsd_tight": ab_tsd["tight"],
            "h_in_ab_outer_tsd_exact": ab_tsd["exact"],
            "h_in_ab_outer_tsd_k": ab_tsd["k"],
            "h_in_ab_outer_tsd_motif": ab_tsd["motif"],
            "h_in_r3_halfA_status": r3_status,
            # Context
            "ctx_join_unpeeled_score": "" if math.isnan(join_unpeeled) else join_unpeeled,
            "ctx_join_as_insert_score": "" if math.isnan(join_peeled) else join_peeled,
            "ctx_split_seam_score": "" if math.isnan(split_seam_sc) else split_seam_sc,
            "ctx_lastnight_bnd_llr": split_bnd_llr,
            "ctx_dominant_term": dominant_term,
            "config_base": cfg,
            "has_h_end_base": has_h_end_base,
            "has_h_in_base": has_h_in_base,
            "has_h_end_id75": has_h_end_id75,
        })

    # Run descriptive dev 7-primate adjudication on A and A+B
    print(f"  [F1 Atlas] Running descriptive 7-primate adjudication on {len(primate_A_elems)} A and {len(primate_AB_elems)} A+B spans...", flush=True)
    _, per_id_prim, _ = f1mod.run_primate_on_elements(
        {"A": primate_A_elems, "AB": primate_AB_elems}, chroms, erv_by_chrom, wd
    )
    for row in atlas_rows:
        cid = row["case_id"]
        va = per_id_prim.get(("A", f"{cid}_A"))
        vab = per_id_prim.get(("AB", f"{cid}_AB"))
        row["ctx_primate_A"] = (f"{va[0]}{'|segdup' if va[1] else ''}") if va else "n_a"
        row["ctx_primate_AB"] = (f"{vab[0]}{'|segdup' if vab[1] else ''}") if vab else "n_a"

    df_atlas = pd.DataFrame(atlas_rows)
    ovn.atomic_write_tsv(df_atlas, os.path.join(out_dir, "f1_atlas_cases.tsv"))
    print(f"  [F1 Atlas] Wrote {len(df_atlas)} cases -> logs/v08_f1_design/f1_atlas_cases.tsv", flush=True)

    # ------------------------------------------------------------------
    # 3. CONFIGURATION TABLE (f1_atlas_configs.tsv)
    # ------------------------------------------------------------------
    cfg_rows = []

    def _add_cfg_slice(slice_type, slice_name, sub_df):
        cnt = collections.Counter(sub_df["config_base"])
        cfg_rows.append({
            "slice_type": slice_type,
            "slice_name": slice_name,
            "n_total": int(len(sub_df)),
            "H_end_only": int(cnt["H_end_only"]),
            "H_inside_only": int(cnt["H_inside_only"]),
            "both_conflict": int(cnt["both_conflict"]),
            "neither": int(cnt["neither"]),
            "n_cont_m50": int(sub_df["h_in_cont_m50"].sum()),
            "n_h_end_a_tsd": int((sub_df["h_end_a_outer_tsd_exact"] | sub_df["h_end_a_outer_tsd_tight"]).sum()),
            "n_h_end_bstart200": int(sub_df["h_end_b_starts_le200"].sum()),
            "n_h_end_pit75": int(sub_df["has_h_end_id75"].sum()),
            "n_h_in_l_tsd": int((sub_df["h_in_l_own_tsd_exact"] | sub_df["h_in_l_own_tsd_tight"]).sum()),
            "n_h_in_younger": int(sub_df["h_in_l_younger_gt_peel_tol"].sum()),
            "n_h_in_rec": int(sub_df["h_in_rec_pass"].sum()),
            "n_h_in_ab_tsd": int((sub_df["h_in_ab_outer_tsd_exact"] | sub_df["h_in_ab_outer_tsd_tight"]).sum()),
        })

    _add_cfg_slice("overall", "union_all", df_atlas)
    for orig_col, orig_lbl in [
        ("in_strict32", "strict32"), ("in_changed58", "changed58"),
        ("in_named3", "named3"), ("in_chat15", "chat15"), ("in_split44", "split44"),
        ("strict_has_false_complete", "false_complete_23"), ("is_broken_supported3", "broken_supported3"),
    ]:
        _add_cfg_slice("origin", orig_lbl, df_atlas[df_atlas[orig_col]])
    for cls_v, grp in df_atlas.groupby("erv_class"):
        _add_cfg_slice("class", str(cls_v), grp)
    for tr_v, grp in df_atlas.groupby("elem_a_tier"):
        _add_cfg_slice("tier_A", str(tr_v), grp)

    ovn.atomic_write_tsv(pd.DataFrame(cfg_rows), os.path.join(out_dir, "f1_atlas_configs.tsv"))

    # ------------------------------------------------------------------
    # 4. EXACT 6 OPPOSITE-STRAND FALSE JOINS OF LAST NIGHT
    # ------------------------------------------------------------------
    print("  [F1 Atlas] Profiling the exact 6 opposite-strand false joins of last night...", flush=True)
    opp6 = extract_opp6_last_night(chroms, erv_by_chrom, base_elems_by_c, ne_by_chrom, ev, ev_lite, base_params, fam_counts, genome_len, wd)
    ovn.atomic_write_tsv(pd.DataFrame(opp6), os.path.join(out_dir, "f1_atlas_opp6.tsv"))
    print(f"  [F1 Atlas] Extracted {len(opp6)} opp-strand xfit false joins.", flush=True)

    # ------------------------------------------------------------------
    # 5. POWER CENSUS AT |m| <= 50, 100, 200 (f1_atlas_power.json)
    # ------------------------------------------------------------------
    print("  [F1 Atlas] Computing power census at |m| <= 50, 100, 200...", flush=True)
    pwr = power_census(chroms, base_elems_by_c, fk_map, max_raw=base_params["max_raw_span_cluster"])
    ovn.atomic_write_json(pwr, os.path.join(out_dir, "f1_atlas_power.json"))

    # ------------------------------------------------------------------
    # 6. EXTRACT BLOCK-LEVEL DETAILS FOR 10 REPRESENTATIVE TEXT DIAGRAMS
    # ------------------------------------------------------------------
    # Pick: 3 named, 3 broken, 2 conflicts (not in named/broken), 2 neither (with cont_m50, not in named/broken)
    sel_ids = []
    for r in df_atlas[df_atlas["in_named3"]].itertuples(index=False):
        sel_ids.append(("named", r.case_id))
    for r in df_atlas[df_atlas["is_broken_supported3"]].itertuples(index=False):
        if r.case_id not in {x[1] for x in sel_ids}:
            sel_ids.append(("broken", r.case_id))
    for r in df_atlas[(df_atlas["config_base"] == "both_conflict") & (~df_atlas["case_id"].isin({x[1] for x in sel_ids}))].head(2).itertuples(index=False):
        sel_ids.append(("conflict", r.case_id))
    for r in df_atlas[(df_atlas["config_base"] == "neither") & (df_atlas["h_in_cont_m50"]) & (~df_atlas["case_id"].isin({x[1] for x in sel_ids}))].head(2).itertuples(index=False):
        sel_ids.append(("neither", r.case_id))

    row_by_cid = {r["case_id"]: r for r in atlas_rows}
    diagrams = []
    for cat_lbl, cid in sel_ids:
        row = row_by_cid[cid]
        c, st = row["chrom"], row["strand"]
        ea = el_by_id.get(row["elem_a_id"])
        eb = el_by_id.get(row["elem_b_id"])
        fks_all = list(dict.fromkeys((ea["fkeys"] if ea else ()) + (eb["fkeys"] if eb else ()) + tuple(x for x in row["ltr_fkeys"].split(";") if x)))
        blocks = []
        for fk in fks_all:
            f = fk_map.get(fk)
            if f is None:
                continue
            owner_el = fk_to_el.get(fk)
            rl = ""
            if owner_el:
                for ok, orl in zip(owner_el["fkeys"], owner_el["roles"]):
                    if ok == fk:
                        rl = orl
                        break
            blocks.append({
                "fkey": fk, "model": f["frame_model"], "part": f["part"], "role": rl,
                "elem_id": owner_el["element_id"] if owner_el else "",
                "elem_struct": owner_el["struct"] if owner_el else "",
                "elem_tier": owner_el["tier"] if owner_el else "",
                "start": int(f["start"]), "end": int(f["end"]),
                "cons_start": int(f["cons_start"]), "cons_end": int(f["cons_end"]),
                "model_len": int(f["frame_model_len"]), "div": round(float(f["div"]), 1),
                "is_L": fk in set(row["ltr_fkeys"].split(";")),
            })
        if st == "+":
            blocks.sort(key=lambda b: (b["start"], b["end"]))
        else:
            blocks.sort(key=lambda b: (-b["end"], -b["start"]))
        diagrams.append({"category": cat_lbl, "case": row, "blocks_tx_order": blocks})

    ovn.atomic_write_json(diagrams, os.path.join(out_dir, "f1_atlas_diagrams.json"))
    fasta.close()
    print(f"[F1 Atlas] ALL DONE in {time.time() - t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
