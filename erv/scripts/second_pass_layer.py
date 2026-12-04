#!/usr/bin/env python3
"""
TEjoiner-ERV Second-Pass Layer Pilot v0 (`second_pass_layer_v0`, default OFF).

Runs strictly AFTER the frozen v0.7.1 DP engine on frozen `out_v071` (or `out_v071_mouse`)
tables. Does NOT modify `03_reconstruct_neon.py`, `scoring.py`, or any v0.7.1 parameters.
Imports all frozen biological/statistical scoring functions directly.

Modules:
  - E3     (labels only): recurrent_internal_ltr_like via null-calibrated k_model + H2b
                          independence + 5 descriptive columns + ancestral_shared_tsd.
  - F1     (main module): internal LTR taken as provirus end (Step 2).
  - tandem (labels only): full shared-LTR tandems with wear_a3 <= 200 & wear_b5 <= 200 (Step 3).
  - R2     (labels only): structure-only L1-mediated retrotransposed ERV copies (Step 3).

Byte-identity guarantee:
  - With `--second-pass-layer-v0` OFF (or empty modules), `elements.tsv`, `membership.tsv`,
    `relations.tsv`, and `alternatives.tsv` are byte-identical to the target-chrom slice of input.
  - Every element not explicitly acted on by an F1 `corrected` action is preserved byte-identical
    in `elements.tsv` and `membership.tsv`.
"""

import argparse
import bisect
import collections
import datetime
import hashlib
import json
import math
import os
import pickle
import random
import shutil
import sys
import tempfile
import time
import numpy as np
import pandas as pd

V05_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if os.path.join(V05_DIR, "scripts") not in sys.path:
    sys.path.insert(0, os.path.join(V05_DIR, "scripts"))

import v08_ovn_common as ovn
import learn_h2b_homology as h2b
import run_v08_feas_e3 as e3mod
import run_v08_ovn_audit as auditmod
import run_v08_f1_atlas as f1atlas
import run_v08_f1_dryrun_r2 as r2mod
from seq_utils import IndexedFasta, LTRIdentityScorer, revcomp, check_erv_tsd, check_ltr_self_tsd, check_non_erv_tsd
from scoring import evaluate_seam
from watchdog import (
    ResourceWatchdog,
    read_mem_swap_gib,
    read_cpu_temp_c,
    read_disk_free_gib,
    set_single_thread_blas,
    atomic_write_json,
    atomic_write_tsv,
    DEFAULT_DISK_PATH,
)

rec03 = ovn.rec03

# Unified layer_actions.tsv schema (one row per action: corrected, flagged_with_alternative, or label)
LAYER_ACTION_COLS = [
    "action_id", "module", "action", "reason_code",
    "chrom", "start", "end", "strand", "igv_coords_2kb",
    "element_id_a", "element_id_b", "new_element_id",
    "erv_class", "v071_tier_a", "v071_tier_b", "new_tier",
    "v071_struct_a", "v071_struct_b", "new_struct",
    "host_model", "ltr_model", "m_val",
    # F1 evidence columns
    "h_end_a_outer_tsd", "h_end_b_outer_tsd", "h_end_b_start_le200",
    "h_end_a_ltr_ident", "h_end_a_pit", "h_end_a_pit_ge75", "h_end_any",
    "h_inside_l_own_tsd", "h_inside_l_younger", "h_inside_recurrent",
    "h_inside_ab_outer_tsd", "h_inside_any",
    "protected_complete", "join_as_insert_score", "ltr_handling",
    # E3 evidence columns
    "e3_key_id", "e3_n_raw", "e3_n_indep", "e3_n_chroms", "e3_k_model",
    "e3_passes_reg_4_3", "e3_ltr_cons_cov", "e3_med_div_diff",
    "e3_tg_ca_frac", "e3_own_tsd_rate_amended", "e3_h2b_cons_ext",
    "e3_ancestral_shared_tsd",
    # Tandem evidence columns
    "tandem_owner", "tandem_wear_a3", "tandem_wear_b5",
    "tandem_int_3ltr_score", "tandem_ltr5_int_score",
    # R2 evidence columns
    "r2_category", "r2_l5_start_trunc_bp", "r2_l3_end_trunc_bp",
    "r2_polya_offset", "r2_polya_len", "r2_polya_a_frac",
    "r2_tsd_k", "r2_tsd_motif",
    # Alternative partition string (v0.7.1 alternatives.tsv syntax)
    "alternative_partition",
]


def igv_2kb(chrom, start, end):
    return f"{chrom}:{max(1, int(start) - 2000)}-{int(end) + 2000}"


def make_daytime_watchdog(log_dir=None):
    """Daytime light-mode watchdog: <=4 threads, 85C pause / 75C resume, MemAvailable >= 12 GiB."""
    set_single_thread_blas()
    ld = log_dir or os.path.join(V05_DIR, "logs")
    return ResourceWatchdog(
        log_dir=ld,
        disk_path=DEFAULT_DISK_PATH,
        max_temp_stop_c=85.0,
        resume_temp_c=75.0,
        max_threads_hard=4,
        max_load_plus_threads=8.0,
    )


def daytime_resource_guard(wd, step, min_mem_gib=12.0, pause_temp_c=85.0, resume_temp_c=75.0, min_disk_gib=20.0, poll_s=15):
    """Pause cleanly if daytime laptop limits are breached; log to logs/resources_<date>.tsv."""
    if wd is None:
        return
    paused_temp = False
    while True:
        mem_gib, swap_gib = read_mem_swap_gib()
        temp_c = read_cpu_temp_c()
        disk_gib = read_disk_free_gib(wd.disk_path)
        try:
            load1 = os.getloadavg()[0]
        except OSError:
            load1 = 0.0
        reason = None
        if disk_gib < min_disk_gib:
            reason = f"PAUSE_DISK({disk_gib:.1f}GiB<{min_disk_gib})"
        elif mem_gib < min_mem_gib:
            reason = f"PAUSE_MEM({mem_gib:.1f}GiB<{min_mem_gib})"
        elif temp_c is not None and (temp_c >= pause_temp_c or (paused_temp and temp_c > resume_temp_c)):
            paused_temp = True
            reason = f"PAUSE_TEMP({temp_c:.1f}C)"
        if reason is None:
            wd._log_row(step, 1, load1, mem_gib, swap_gib, temp_c, disk_gib, "OK")
            return
        wd._log_row(step, 1, load1, mem_gib, swap_gib, temp_c, disk_gib, reason)
        time.sleep(poll_s)


def _alt_locus_chrom(locus_id):
    """Extract chromosome from v0.7.1 locus_id formatted as LOC_<chrom>_{P|M}_<idx>."""
    if not locus_id.startswith("LOC_"):
        return ""
    # Split from right twice: _P_000001 or _M_000001
    parts = locus_id.rsplit("_", 2)
    if len(parts) == 3 and parts[1] in ("P", "M"):
        return parts[0][4:]
    return ""


def stream_filter_v071_raw(in_dir, chroms):
    """
    Stream-read raw lines of `elements.tsv`, `membership.tsv`, `relations.tsv`, and
    `alternatives.tsv` strictly for `chroms` (never touching excluded chromosomes).
    Returns dict of headers + raw line lists (preserving exact bytes including newline)
    and element metadata parsed from kept `elements.tsv` / `membership.tsv` / `relations.tsv`.
    """
    cset = set(chroms) if chroms is not None else None

    # 1. elements.tsv
    el_path = os.path.join(in_dir, "elements.tsv")
    el_header = ""
    el_lines = []
    kept_eids = set()
    el_meta = {}
    with open(el_path, "rb") as fh:
        el_header = fh.readline()
        for raw in fh:
            line = raw.decode("utf-8")
            cols = line.rstrip("\r\n").split("\t")
            chrom = cols[1]
            if cset is not None and chrom not in cset:
                continue
            eid = cols[0]
            kept_eids.add(eid)
            el_lines.append((eid, raw))
            el_meta[eid] = {
                "element_id": eid,
                "chrom": chrom,
                "start": int(cols[2]),
                "end": int(cols[3]),
                "strand": cols[4],
                "struct": cols[5],
                "families": cols[6],
                "n_fragments": int(cols[7]),
                "tier": cols[8],
                "score": float(cols[9]),
                "margin": float(cols[10]),
                "demotion_reason": cols[11] if len(cols) > 11 else "",
                "member_div_range": cols[12] if len(cols) > 12 else "0.0",
                "cons_region_effect_flag": cols[13] if len(cols) > 13 else "False",
                "fkeys": [],
                "roles": [],
                "peeled": False,
            }

    # 2. membership.tsv
    mem_path = os.path.join(in_dir, "membership.tsv")
    mem_lines = []
    mem_tmp = collections.defaultdict(list)
    with open(mem_path, "rb") as fh:
        mem_header = fh.readline()
        for raw in fh:
            tab_idx = raw.find(b"\t")
            eid = raw[:tab_idx].decode("utf-8")
            if eid not in kept_eids:
                continue
            mem_lines.append((eid, raw))
            cols = raw.decode("utf-8").rstrip("\r\n").split("\t")
            mem_tmp[eid].append((int(cols[3]), cols[1], cols[2]))
    for eid, items in mem_tmp.items():
        items.sort(key=lambda x: x[0])
        el_meta[eid]["fkeys"] = tuple(x[1] for x in items)
        el_meta[eid]["roles"] = tuple(x[2] for x in items)

    # 3. relations.tsv
    rel_path = os.path.join(in_dir, "relations.tsv")
    rel_lines = []
    rel_rows = []
    with open(rel_path, "rb") as fh:
        rel_header = fh.readline()
        for raw in fh:
            cols = raw.decode("utf-8").rstrip("\r\n").split("\t")
            if len(cols) < 3:
                continue
            ea_id, rtype, eb_id = cols[0], cols[1], cols[2]
            if ea_id not in kept_eids and eb_id not in kept_eids:
                continue
            ev_str = cols[3] if len(cols) > 3 else ""
            rel_lines.append((ea_id, rtype, eb_id, ev_str, raw))
            rel_rows.append((ea_id, rtype, eb_id, ev_str))
            if rtype == "nested_in" and ea_id in el_meta:
                el_meta[ea_id]["peeled"] = True

    # 4. alternatives.tsv
    alt_path = os.path.join(in_dir, "alternatives.tsv")
    alt_lines = []
    with open(alt_path, "rb") as fh:
        alt_header = fh.readline()
        for raw in fh:
            if cset is not None:
                parts = raw.split(b"\t", 3)
                lid = parts[0].decode("utf-8")
                prim_eid = parts[2].decode("utf-8") if len(parts) > 2 else ""
                if _alt_locus_chrom(lid) not in cset and not any(pe in kept_eids for pe in prim_eid.split(";") if pe):
                    continue
            alt_lines.append(raw)

    return {
        "headers": {
            "elements": el_header,
            "membership": mem_header,
            "relations": rel_header,
            "alternatives": alt_header,
        },
        "el_lines": el_lines,
        "mem_lines": mem_lines,
        "rel_lines": rel_lines,
        "alt_lines": alt_lines,
        "el_meta": el_meta,
        "rel_rows": rel_rows,
        "kept_eids": kept_eids,
    }


def _atomic_write_bytes(chunks_iter, out_path):
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    tmp_path = out_path + f".tmp.{os.getpid()}"
    with open(tmp_path, "wb") as fh:
        for ch in chunks_iter:
            fh.write(ch)
    os.replace(tmp_path, out_path)


def file_sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _make_action_row(**kwargs):
    row = {c: "" for c in LAYER_ACTION_COLS}
    row.update(kwargs)
    return row


# ---------------------------------------------------------------------------
# Module E3 (labels only): recurrent_internal_ltr_like
# ---------------------------------------------------------------------------

def _collect_e3_candidates_from_v071(el_meta, rel_rows, chroms, erv_by_chrom, ev, fasta):
    """
    Collect all nested_in solo_LTR elements inside continuous host int_int seams (|m| <= 50)
    on `chroms`, computing exact frozen TSD motifs via `auditmod._eval_solo_tsd_with_motif`.
    """
    cset = set(chroms)
    fk_map = {f["fkey"]: f for c in chroms for f in erv_by_chrom.get(c, ())}
    cands = []
    cid_n = 0
    seen_pairs = set()

    for ea_id, rtype, eb_id, ev_str in rel_rows:
        if rtype != "nested_in":
            continue
        ea = el_meta.get(ea_id)
        eb = el_meta.get(eb_id)
        if ea is None or eb is None or ea["chrom"] not in cset:
            continue
        if ea["struct"] != "solo_LTR":
            continue
        pk = (ea_id, eb_id)
        if pk in seen_pairs:
            continue
        c_frags = [fk_map[k] for k in ea["fkeys"] if k in fk_map]
        h_frags = [fk_map[k] for k in eb["fkeys"] if k in fk_map]
        if not c_frags or len(h_frags) < 2:
            continue
        cs_g, ce_g = ea["start"], ea["end"]
        match_seam = None
        for (fa, rla), (fb, rlb) in zip(
            zip(h_frags[:-1], eb["roles"][:-1]),
            zip(h_frags[1:], eb["roles"][1:]),
        ):
            if rla != "int" or rlb != "int" or fa["frame_model"] != fb["frame_model"]:
                continue
            gs, ge = (fa["end"] + 1, fb["start"] - 1) if eb["strand"] == "+" else (fb["end"] + 1, fa["start"] - 1)
            if gs - 50 <= cs_g and ce_g <= ge + 50:
                m_val = fb["cons_start"] - fa["cons_end"] - 1
                if abs(m_val) <= 50:
                    match_seam = (fa, fb, m_val)
                    break
        if match_seam is None:
            continue
        seen_pairs.add(pk)
        fa, fb, m_val = match_seam
        cid_n += 1
        c = ea["chrom"]
        ltr_div = sum(f["div"] * (f["end"] - f["start"] + 1) for f in c_frags) / max(
            1, sum(f["end"] - f["start"] + 1 for f in c_frags)
        )
        h_ints = [f for f, rl in zip(h_frags, eb["roles"]) if rl == "int"]
        host_div_int = sum(f["div"] * (f["end"] - f["start"] + 1) for f in h_ints) / max(
            1, sum(f["end"] - f["start"] + 1 for f in h_ints)
        )
        la_bp = fa["end"] - fa["start"] + 1
        lb_bp = fb["end"] - fb["start"] + 1
        host_div_seam = (fa["div"] * la_bp + fb["div"] * lb_bp) / max(1, la_bp + lb_bp)
        cons_pos = 0.5 * (fa["cons_end"] + fb["cons_start"])
        rel_orient = "same" if ea["strand"] == eb["strand"] else "opp"
        l_cov = min(
            1.0,
            sum(f["cons_end"] - f["cons_start"] + 1 for f in c_frags)
            / max(1, c_frags[0].get("frame_model_len", 1)),
        )
        sq_l = fasta.fetch(c, cs_g, ce_g).upper()
        if ea["strand"] == "-":
            sq_l = revcomp(sq_l)
        has_tg_ca = bool(len(sq_l) >= 4 and sq_l[:2] == "TG" and sq_l[-2:] == "CA")

        # Frozen amended TSD evaluation with host-strand-oriented motif (from auditmod)
        tsd_obs = auditmod._eval_solo_tsd_with_motif(
            fasta, ev, c, cs_g, ce_g, c_frags, ea["roles"], eb["strand"], shift_bp=0
        )
        own_tsd_exact = bool(tsd_obs and tsd_obs["exact"] and tsd_obs["wmax"] <= 35)
        own_tsd_tight = bool(tsd_obs and tsd_obs["tight"] and tsd_obs["wmax"] <= 35)
        own_tsd_r7 = bool(tsd_obs and tsd_obs["r7"])
        tsd_motif = (tsd_obs["motif_fam"] if (tsd_obs and own_tsd_exact) else "")

        cands.append({
            "cid": f"E3C{cid_n}",
            "chrom": c,
            "child_id": ea_id,
            "child_start": cs_g,
            "child_end": ce_g,
            "child_strand": ea["strand"],
            "child_tier": ea["tier"],
            "child_struct": ea["struct"],
            "child_fkeys": ea["fkeys"],
            "child_frags": c_frags,
            "child_roles": ea["roles"],
            "ltr_model": c_frags[0]["frame_model"],
            "ltr_class": c_frags[0]["eff_class"],
            "ltr_div": round(ltr_div, 3),
            "ltr_cons_cov": round(l_cov, 4),
            "has_tg_ca": has_tg_ca,
            "own_tsd": own_tsd_exact,
            "own_tsd_tight": own_tsd_tight,
            "own_tsd_r7": own_tsd_r7,
            "tsd_motif": tsd_motif,
            "host_id": eb_id,
            "host_start": eb["start"],
            "host_end": eb["end"],
            "host_strand": eb["strand"],
            "host_tier": eb["tier"],
            "host_struct": eb["struct"],
            "host_model": fa["frame_model"],
            "host_model_len": int(fa.get("frame_model_len", 5000)),
            "host_class": fa["eff_class"],
            "host_div_int": round(host_div_int, 3),
            "host_div_seam": round(host_div_seam, 3),
            "fa": fa,
            "fb": fb,
            "host_frags": h_frags,
            "host_roles": eb["roles"],
            "cons_pos": round(cons_pos, 1),
            "m_val": int(m_val),
            "rel_orient": rel_orient,
            "orig_rel_ev": ev_str,
        })
    return cands


def fit_e3_recurrent_keys(cands, chroms, erv_by_chrom, ne_by_chrom, fasta, seed=42):
    """
    Learn null-calibrated per-host-model `k_model` (100 shuffled-pos reps, key FDR u95 <= 5%)
    and run frozen H2b 3-tier independence (`run_v08_feas_e3`) on candidate clusters.
    Returns `(accepted_nullcal, accepted_reg43, k_model_map)`.
    """
    by_triple = collections.defaultdict(list)
    by_host_model = collections.defaultdict(list)
    for row in cands:
        by_triple[(row["host_model"], row["ltr_model"], row["rel_orient"])].append(row)
        by_host_model[row["host_model"]].append(row)

    # 1. Null-calibrated per-host-model k_model (100 shuffled-position replicates, seed=42)
    rng = random.Random(seed)
    k_model_map = {}
    for hm, hrows in sorted(by_host_model.items()):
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

    # 2. Build repeat interval index for frozen H2b independence
    all_rep_ivs = {}
    all_rep_starts = {}
    for c in chroms:
        ivs = []
        for f in erv_by_chrom.get(c, ()):
            ivs.append((int(f["start"]), int(f["end"])))
        for x in ne_by_chrom.get(c, ()):
            ivs.append((int(x[0]), int(x[1])))
        m_ivs = h2b._merge_ivs(ivs)
        all_rep_ivs[c] = m_ivs
        all_rep_starts[c] = [x[0] for x in m_ivs]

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
        with tempfile.TemporaryDirectory(prefix="v08_layer_e3_h2b_") as td:
            body_tol, _ = e3mod.calibrate_body_tol(chroms, erv_by_chrom, fasta, td, seed=seed)
            indep_by_g, _, _ = e3mod.run_h2b_independence_on_groups(
                cand_groups, fasta, all_rep_starts, all_rep_ivs, body_tol, td, tag="layer_e3"
            )
        key_idx = 0
        for gidx, (cl, (hm, lm, ro, k_req)) in enumerate(zip(cand_groups, cand_meta)):
            indep_cl = indep_by_g.get(gidx, [])
            n_ind = len(indep_cl)
            n_chr = len({r["chrom"] for r in indep_cl})
            pass_nc = (n_ind >= k_req and k_req < 999)
            pass_43 = (n_ind >= 4 and n_chr >= 3)
            if not (pass_nc or pass_43):
                continue
            key_idx += 1
            med_pos = round(float(np.median([r["cons_pos"] for r in cl])), 1)
            # Amended TSD check: identical host-strand TSD motif shared by >= 2 loci is ancestral
            motifs = [r["tsd_motif"] for r in cl if r["tsd_motif"]]
            shared_motif = ""
            if motifs:
                top_m, top_cnt = collections.Counter(motifs).most_common(1)[0]
                if top_cnt >= 2 and top_cnt >= 0.5 * len(motifs):
                    shared_motif = top_m
            n_own_tsd_raw = sum(1 for r in cl if r["own_tsd"])
            n_own_tsd_amended = sum(
                1 for r in cl if r["own_tsd"] and (not shared_motif or r["tsd_motif"] != shared_motif)
            )
            own_tsd_rate_amended = round(n_own_tsd_amended / max(1, len(cl)), 4)
            med_m = float(np.median([abs(r["m_val"]) for r in cl]))
            ltr_cov_med = round(float(np.median([r["ltr_cons_cov"] for r in cl])), 4)
            med_div_diff = round(float(np.median([r["ltr_div"] - r["host_div_int"] for r in cl])), 3)
            tg_ca_frac = round(float(np.mean([r["has_tg_ca"] for r in cl])), 4)
            h2b_cons_ext = bool(med_m <= 15 and n_own_tsd_amended == 0 and ro == "same" and ltr_cov_med < 0.75)
            rec = {
                "key_id": f"E3K{key_idx:03d}",
                "host_model": hm,
                "ltr_model": lm,
                "rel_orient": ro,
                "med_cons_pos": med_pos,
                "raw_loci": len(cl),
                "indep_loci": n_ind,
                "indep_chroms": n_chr,
                "k_model_thresh": int(k_req),
                "pass_null_calibrated": bool(pass_nc),
                "pass_registered_4_3": bool(pass_43),
                "ltr_cons_cov": ltr_cov_med,
                "med_div_diff": med_div_diff,
                "tg_ca_frac": tg_ca_frac,
                "own_tsd_raw_n": int(n_own_tsd_raw),
                "own_tsd_amended_n": int(n_own_tsd_amended),
                "own_tsd_rate_amended": own_tsd_rate_amended,
                "h2b_cons_ext": h2b_cons_ext,
                "ancestral_shared_tsd": shared_motif,
                "member_pairs": [(r["child_id"], r["host_id"]) for r in cl],
            }
            if pass_nc:
                accepted_nullcal.append(rec)
            if pass_43:
                accepted_reg43.append(rec)
    return accepted_nullcal, accepted_reg43, k_model_map


def match_e3_key(host_model, ltr_model, rel_orient, cons_pos, keys, pos_tol=20.0):
    """Return matching recurrent key dict if (host_model, ltr_model, rel_orient, cons_pos +- tol) matches."""
    for k in keys:
        if (
            k["host_model"] == host_model
            and k["ltr_model"] == ltr_model
            and k["rel_orient"] == rel_orient
            and abs(float(cons_pos) - float(k["med_cons_pos"])) <= pos_tol
        ):
            return k
    return None


def run_module_e3(v071_data, chroms, erv_by_chrom, ne_by_chrom, ev, fasta, train_data=None, train_chroms=None):
    """
    Execute Module E3 (labels only).
    If `train_data` and `train_chroms` are provided (2-fold cross-fit), learn `k_model` and
    recurrent keys strictly on `train_chroms` and apply them to `chroms`.
    Returns:
      - rel_relabel_map: {(child_id, host_id): (new_rel_type, new_evidence)}
      - actions: list of layer_actions dicts
      - accepted_nullcal: list of accepted key dicts (used by F1 H_inside #3)
      - summary: dict
    """
    target_cands = _collect_e3_candidates_from_v071(
        v071_data["el_meta"], v071_data["rel_rows"], chroms, erv_by_chrom, ev, fasta
    )
    if train_data is not None and train_chroms is not None:
        train_cands = _collect_e3_candidates_from_v071(
            train_data["el_meta"], train_data["rel_rows"], train_chroms, erv_by_chrom, ev, fasta
        )
        accepted_nc, accepted_43, k_model_map = fit_e3_recurrent_keys(
            train_cands, train_chroms, erv_by_chrom, ne_by_chrom, fasta, seed=42
        )
    else:
        accepted_nc, accepted_43, k_model_map = fit_e3_recurrent_keys(
            target_cands, chroms, erv_by_chrom, ne_by_chrom, fasta, seed=42
        )

    rel_relabel_map = {}
    actions = []
    act_idx = 0
    for r in target_cands:
        k = match_e3_key(r["host_model"], r["ltr_model"], r["rel_orient"], r["cons_pos"], accepted_nc, pos_tol=20.0)
        if k is None:
            continue
        pair = (r["child_id"], r["host_id"])
        ev_extra = (
            f"e3_key={k['key_id']};k_model={k['k_model_thresh']};indep={k['indep_loci']};"
            f"reg43={int(k['pass_registered_4_3'])};"
            f"ancestral_shared_tsd={k['ancestral_shared_tsd'] or 'none'}"
        )
        new_ev = f"{r['orig_rel_ev']};{ev_extra}" if r["orig_rel_ev"] else ev_extra
        rel_relabel_map[pair] = ("recurrent_internal_ltr_like", new_ev)
        act_idx += 1
        actions.append(_make_action_row(
            action_id=f"E3_{act_idx:05d}",
            module="E3",
            action="label",
            reason_code="recurrent_internal_ltr_like",
            chrom=r["chrom"],
            start=r["child_start"],
            end=r["child_end"],
            strand=r["child_strand"],
            igv_coords_2kb=igv_2kb(r["chrom"], r["host_start"], r["host_end"]),
            element_id_a=r["child_id"],
            element_id_b=r["host_id"],
            new_element_id=r["child_id"],
            erv_class=r["host_class"],
            v071_tier_a=r["child_tier"],
            v071_tier_b=r["host_tier"],
            new_tier=r["child_tier"],
            v071_struct_a=r["child_struct"],
            v071_struct_b=r["host_struct"],
            new_struct=r["child_struct"],
            host_model=r["host_model"],
            ltr_model=r["ltr_model"],
            m_val=r["m_val"],
            e3_key_id=k["key_id"],
            e3_n_raw=k["raw_loci"],
            e3_n_indep=k["indep_loci"],
            e3_n_chroms=k["indep_chroms"],
            e3_k_model=k["k_model_thresh"],
            e3_passes_reg_4_3=k["pass_registered_4_3"],
            e3_ltr_cons_cov=k["ltr_cons_cov"],
            e3_med_div_diff=k["med_div_diff"],
            e3_tg_ca_frac=k["tg_ca_frac"],
            e3_own_tsd_rate_amended=k["own_tsd_rate_amended"],
            e3_h2b_cons_ext=k["h2b_cons_ext"],
            e3_ancestral_shared_tsd=k["ancestral_shared_tsd"] or "none",
        ))

    summary = {
        "n_candidates_nested_int_int_m50": len(target_cands),
        "n_keys_null_calibrated": len(accepted_nc),
        "n_keys_registered_4_3": len(accepted_43),
        "n_loci_labelled": len(rel_relabel_map),
        "keys_null_calibrated": [{kk: vv for kk, vv in d.items() if kk != "member_pairs"} for d in accepted_nc],
        "keys_registered_4_3": [{kk: vv for kk, vv in d.items() if kk != "member_pairs"} for d in accepted_43],
    }
    return rel_relabel_map, actions, accepted_nc, summary


# ---------------------------------------------------------------------------
# Module F1 (main module): internal LTR taken as provirus end
# ---------------------------------------------------------------------------

def _cap_tier_at_t3(tier):
    """PREREG Section 3.2: merged F1 elements get frozen tier capped at T3."""
    return "T3" if tier in ("T1", "T2") else tier


def _format_partition_str(frags_roles_groups):
    """Format partition string matching v0.7.1 alternatives.tsv syntax: [fk:role,...];[...]."""
    parts = []
    for grp in frags_roles_groups:
        parts.append("[" + ",".join(f"{fk}:{rl}" for fk, rl in grp) + "]")
    return ";".join(parts)


def _eval_complete_ltr_pit(elem, fk_map, fasta, scorer, f0_md, f0_cd):
    """Compute 5'-3' LTR identity & PIT vs f0 for a complete 5LTR-int-3LTR element."""
    if elem is None or elem["struct"] != "5LTR-int-3LTR":
        return None, None
    l5 = [fk_map[k] for k, rl in zip(elem["fkeys"], elem["roles"]) if rl == "5LTR" and k in fk_map]
    l3 = [fk_map[k] for k, rl in zip(elem["fkeys"], elem["roles"]) if rl == "3LTR" and k in fk_map]
    if not (l5 and l3):
        return None, None
    s5, e5 = min(f["start"] for f in l5), max(f["end"] for f in l5)
    s3, e3 = min(f["start"] for f in l3), max(f["end"] for f in l3)
    q5 = fasta.fetch(elem["chrom"], s5, e5)
    q3 = fasta.fetch(elem["chrom"], s3, e3)
    if elem["strand"] == "-":
        q5, q3 = revcomp(q5), revcomp(q3)
    ident, abp, _ = scorer.compare(q5, q3)
    if ident is None or abp < 80:
        return None, None
    d5 = sum(f["div"] * (f["end"] - f["start"] + 1) for f in l5) / max(1, sum(f["end"] - f["start"] + 1 for f in l5))
    d3 = sum(f["div"] * (f["end"] - f["start"] + 1) for f in l3) / max(1, sum(f["end"] - f["start"] + 1 for f in l3))
    db = f1atlas.div_bin_idx(0.5 * (d5 + d3))
    pit = f1atlas.compute_pit(float(ident), l5[0]["frame_model"], l5[0]["eff_class"], db, f0_md, f0_cd)
    return round(float(ident), 3), pit


def detect_f1_candidates(el_meta, chroms, fk_map, max_raw=60000, tol_m=50):
    """
    Fixed F1 candidate detector (matches `run_v08_ovn_f1_diag.py:run_block1b_candidates_and_short_completes`):
      An LTR fragment or contiguous block L used by out_v071 as 5LTR or 3LTR of element A,
      with an internal fragment of the same internal frame_model in a distinct element B
      on the same strand on the far side of L (within `max_raw`), and |m| <= `tol_m`.
    Returns list of candidate dicts (deduplicated on (fa_int_fkey, fb_int_fkey, ltr_fkeys)).
    """
    cset = set(chroms)
    elems_by_cs = collections.defaultdict(list)
    for e in el_meta.values():
        if e["chrom"] in cset and e["fkeys"]:
            elems_by_cs[(e["chrom"], e["strand"])].append(e)

    cands = []
    seen = set()
    for c in chroms:
        for strand in ("+", "-"):
            all_st = list(elems_by_cs.get((c, strand), ()))
            if not all_st:
                continue
            if strand == "+":
                all_st.sort(key=lambda e: (e["start"], e["end"]))
            else:
                all_st.sort(key=lambda e: (-e["end"], -e["start"]))

            int_elems = [(idx, e) for idx, e in enumerate(all_st) if "int" in e["roles"]]
            for pos_i, (idx_e, e) in enumerate(int_elems):
                efrags = [fk_map[k] for k in e["fkeys"] if k in fk_map]
                roles = e["roles"]
                if len(efrags) != len(roles):
                    continue

                # Case 1: e owns trailing 3LTR block L; scan downstream int elements
                if roles[-1] == "3LTR":
                    k = len(roles) - 1
                    while k > 0 and roles[k - 1] == "3LTR":
                        k -= 1
                    if k > 0 and roles[k - 1] == "int":
                        l_frags = efrags[k:]
                        fa_int = efrags[k - 1]
                        l_s = min(f["start"] for f in l_frags)
                        l_e = max(f["end"] for f in l_frags)
                        l_mid = 0.5 * (l_s + l_e)
                        fa_mid = 0.5 * (fa_int["start"] + fa_int["end"])
                        for _, eb in int_elems[pos_i + 1:pos_i + 12]:
                            g_raw = (eb["start"] - fa_int["end"] - 1) if strand == "+" else (fa_int["start"] - eb["end"] - 1)
                            if g_raw > max_raw:
                                break
                            eb_frags = [fk_map[fk] for fk in eb["fkeys"] if fk in fk_map]
                            fb_ints = [f for f, r in zip(eb_frags, eb["roles"]) if r == "int"]
                            if not fb_ints:
                                continue
                            fb_int = fb_ints[0]
                            if fb_int["frame_model"] != fa_int["frame_model"]:
                                continue
                            fb_mid = 0.5 * (fb_int["start"] + fb_int["end"])
                            if strand == "+" and not (fa_mid < l_mid < fb_mid):
                                continue
                            if strand == "-" and not (fb_mid < l_mid < fa_mid):
                                continue
                            m_val = int(fb_int["cons_start"] - fa_int["cons_end"] - 1)
                            if abs(m_val) <= tol_m:
                                l_fkeys = tuple(f["fkey"] for f in l_frags)
                                dk = (fa_int["fkey"], fb_int["fkey"], l_fkeys)
                                if dk not in seen:
                                    seen.add(dk)
                                    cands.append({
                                        "chrom": c, "strand": strand, "l_role_in_a": "3LTR",
                                        "a_elem": e, "b_elem": eb,
                                        "up_elem": e, "dn_elem": eb,
                                        "fa_int": fa_int, "fb_int": fb_int,
                                        "l_frags": l_frags, "l_fkeys": l_fkeys,
                                        "m_val": m_val, "g_raw": int(g_raw),
                                        "cons_pos": round(0.5 * (fa_int["cons_end"] + fb_int["cons_start"]), 1),
                                        "rel_orient": "same" if l_frags[0]["strand"] == strand else "opp",
                                    })
                                break

                # Case 2: e owns leading 5LTR block L; scan upstream int elements
                if roles[0] == "5LTR":
                    k = 0
                    while k < len(roles) - 1 and roles[k + 1] == "5LTR":
                        k += 1
                    if k + 1 < len(roles) and roles[k + 1] == "int":
                        l_frags = efrags[:k + 1]
                        fb_int = efrags[k + 1]
                        l_s = min(f["start"] for f in l_frags)
                        l_e = max(f["end"] for f in l_frags)
                        l_mid = 0.5 * (l_s + l_e)
                        fb_mid = 0.5 * (fb_int["start"] + fb_int["end"])
                        for _, ea in reversed(int_elems[max(0, pos_i - 12):pos_i]):
                            g_raw = (fb_int["start"] - ea["end"] - 1) if strand == "+" else (ea["start"] - fb_int["end"] - 1)
                            if g_raw > max_raw:
                                break
                            ea_frags = [fk_map[fk] for fk in ea["fkeys"] if fk in fk_map]
                            fa_ints = [f for f, r in zip(ea_frags, ea["roles"]) if r == "int"]
                            if not fa_ints:
                                continue
                            fa_int = fa_ints[-1]
                            if fa_int["frame_model"] != fb_int["frame_model"]:
                                continue
                            fa_mid = 0.5 * (fa_int["start"] + fa_int["end"])
                            if strand == "+" and not (fa_mid < l_mid < fb_mid):
                                continue
                            if strand == "-" and not (fb_mid < l_mid < fa_mid):
                                continue
                            m_val = int(fb_int["cons_start"] - fa_int["cons_end"] - 1)
                            if abs(m_val) <= tol_m:
                                l_fkeys = tuple(f["fkey"] for f in l_frags)
                                dk = (fa_int["fkey"], fb_int["fkey"], l_fkeys)
                                if dk not in seen:
                                    seen.add(dk)
                                    cands.append({
                                        "chrom": c, "strand": strand, "l_role_in_a": "5LTR",
                                        "a_elem": e, "b_elem": ea,
                                        "up_elem": ea, "dn_elem": e,
                                        "fa_int": fa_int, "fb_int": fb_int,
                                        "l_frags": l_frags, "l_fkeys": l_fkeys,
                                        "m_val": m_val, "g_raw": int(g_raw),
                                        "cons_pos": round(0.5 * (fa_int["cons_end"] + fb_int["cons_start"]), 1),
                                        "rel_orient": "same" if l_frags[0]["strand"] == strand else "opp",
                                    })
                                break
    return cands


def classify_f1_evidence(
    m_val,
    a_is_complete,
    b_is_complete,
    h_end_a_outer_tsd,
    h_end_b_outer_tsd,
    h_end_b_start_le200,
    h_end_a_pit_ge75,
    h_end_b_pit_ge75,
    h_inside_l_own_tsd,
    h_inside_l_younger,
    h_inside_recurrent,
    h_inside_ab_outer_tsd,
    join_as_insert_score,
    f1_mode="correct_flag",
):
    """
    Pure PREREG Section 3.2 F1 decision rule (identical to dry-run sens1_pit75 + seam > 0).
    Returns dict(action, reason_code, detail, h_end_any, h_inside_any, protected_complete, ltr_handling).
    """
    cont = abs(int(m_val)) <= 50
    h_end_any = bool(
        h_end_a_outer_tsd or h_end_b_outer_tsd or h_end_b_start_le200
        or h_end_a_pit_ge75 or h_end_b_pit_ge75
    )
    h_inside_any = bool(
        cont and (h_inside_l_own_tsd or h_inside_l_younger or h_inside_recurrent or h_inside_ab_outer_tsd)
    )
    protected_complete = bool((a_is_complete or b_is_complete) and h_end_any)

    if not cont:
        return {
            "action": "untouched", "reason_code": "f1_no_continuity", "detail": "no_continuity",
            "h_end_any": h_end_any, "h_inside_any": False,
            "protected_complete": protected_complete, "ltr_handling": "",
        }

    if h_inside_any and not h_end_any and not protected_complete:
        if join_as_insert_score is not None and not math.isnan(join_as_insert_score) and join_as_insert_score > 0.0:
            ltr_h = "peeled_nested_in" if (h_inside_l_own_tsd or h_inside_l_younger) else "kept_recurrent_internal_ltr_like"
            if f1_mode == "correct_flag":
                return {
                    "action": "corrected", "reason_code": "layer_corrected_f1", "detail": "h_inside_only",
                    "h_end_any": False, "h_inside_any": True,
                    "protected_complete": False, "ltr_handling": ltr_h,
                }
            return {
                "action": "flagged_with_alternative", "reason_code": "f1_internal_ltr_possible",
                "detail": "flag_only_mode",
                "h_end_any": False, "h_inside_any": True,
                "protected_complete": False, "ltr_handling": ltr_h,
            }
        return {
            "action": "untouched", "reason_code": "f1_seam_nonpositive", "detail": "seam_le_zero",
            "h_end_any": False, "h_inside_any": True,
            "protected_complete": False, "ltr_handling": "",
        }

    if h_inside_any and h_end_any:
        det = "protected_complete_conflict" if protected_complete else "conflict_both_sides"
        return {
            "action": "flagged_with_alternative", "reason_code": "f1_internal_ltr_possible",
            "detail": det,
            "h_end_any": True, "h_inside_any": True,
            "protected_complete": protected_complete, "ltr_handling": "",
        }

    if (not h_inside_any) and (not h_end_any):
        return {
            "action": "flagged_with_alternative", "reason_code": "f1_internal_ltr_possible",
            "detail": "continuity_only",
            "h_end_any": False, "h_inside_any": False,
            "protected_complete": False, "ltr_handling": "",
        }

    # (not h_inside_any) and h_end_any -> H_end only, untouched per PREREG
    return {
        "action": "untouched", "reason_code": "f1_h_end_only", "detail": "h_end_only",
        "h_end_any": True, "h_inside_any": False,
        "protected_complete": protected_complete, "ltr_handling": "",
    }


def _build_merged_frags_roles(up_elem, dn_elem, l_fkeys_set, fk_map, strand, keep_l_as_internal=False):
    """Build ordered merged (frags, roles) for up_elem + dn_elem with L peeled or kept."""
    items = []
    seen_fk = set()
    for elem in (up_elem, dn_elem):
        for fk, rl in zip(elem["fkeys"], elem["roles"]):
            if fk in seen_fk or fk not in fk_map:
                continue
            seen_fk.add(fk)
            f = fk_map[fk]
            if fk in l_fkeys_set:
                if keep_l_as_internal:
                    items.append((f, "recurrent_internal_ltr_like"))
            else:
                items.append((f, rl))
    if strand == "+":
        items.sort(key=lambda x: (x[0]["start"], x[0]["end"], x[0]["rm_row"]))
    else:
        items.sort(key=lambda x: (-x[0]["end"], -x[0]["start"], x[0]["rm_row"]))
    frags = [x[0] for x in items]
    roles = tuple(x[1] for x in items)
    return frags, roles


def _build_f0_pit_for_f1(cands, base_elems_by_c_train, fk_map_train, fk_map_target, fasta, scorer):
    """Build f0 solo-LTR PIT reference strictly for (lmod, db) and (cls, db) needed by complete A/B in cands."""
    needed_md = set()
    needed_cd = set()
    for cd in cands:
        for el in (cd["a_elem"], cd["b_elem"]):
            if el is None or el["struct"] != "5LTR-int-3LTR":
                continue
            l5 = [fk_map_target[k] for k, rl in zip(el["fkeys"], el["roles"]) if rl == "5LTR" and k in fk_map_target]
            l3 = [fk_map_target[k] for k, rl in zip(el["fkeys"], el["roles"]) if rl == "3LTR" and k in fk_map_target]
            if l5 and l3:
                d5 = sum(f["div"] * (f["end"] - f["start"] + 1) for f in l5) / max(1, sum(f["end"] - f["start"] + 1 for f in l5))
                d3 = sum(f["div"] * (f["end"] - f["start"] + 1) for f in l3) / max(1, sum(f["end"] - f["start"] + 1 for f in l3))
                db = f1atlas.div_bin_idx(0.5 * (d5 + d3))
                needed_md.add((l5[0]["frame_model"], db))
                needed_cd.add((l5[0]["eff_class"], db))
    if not needed_md and not needed_cd:
        return {}, {}
    return f1atlas.build_f0_pit_reference(base_elems_by_c_train, fk_map_train, fasta, scorer, needed_md, needed_cd)


def _prepare_chrom_scoring_ctx(chroms, el_meta, erv_by_chrom, ne_by_chrom, ev):
    """Build per-chrom pos_by_ms, pe_spans, fam_counts, genome_len for frozen evaluate_seam."""
    fam_counts = ovn.build_fam_counts(erv_by_chrom)
    genome_len = sum(ev["chrom_len"].get(c, 0) for c in erv_by_chrom)
    if genome_len <= 0:
        genome_len = sum(ev["chrom_len"].values())
    pos_ms_by_c = {}
    pe_by_c = {}
    for c in chroms:
        pms = collections.defaultdict(list)
        for f in erv_by_chrom.get(c, ()):
            if not f["is_non_erv"]:
                pms[(f["frame_model"], f["strand"])].append(f["start"])
        for k in pms:
            pms[k].sort()
        pos_ms_by_c[c] = pms

        psp = sorted(
            [
                (
                    int(e["start"]), int(e["end"]), 15.0,
                    ("tsd" if e["tier"] == "T1" else ("complete" if e["struct"] in ("5LTR-int-3LTR", "solo_LTR") else "weak")),
                    e["element_id"],
                )
                for e in el_meta.values()
                if e["chrom"] == c and e["peeled"]
            ],
            key=lambda x: x[0],
        )
        pe_by_c[c] = (psp, [x[0] for x in psp])
    return fam_counts, genome_len, pos_ms_by_c, pe_by_c


def evaluate_f1_candidate(
    cd, fk_map, fasta, scorer, f0_md, f0_cd, ev, ev_lite, params,
    accepted_e3_keys, ne_by_chrom, pos_ms_by_c, pe_by_c, fam_counts, genome_len,
    f1_mode="correct_flag",
):
    """Evaluate all frozen H_end, H_inside, and join_as_insert evidence for a single F1 candidate."""
    c = cd["chrom"]
    st = cd["strand"]
    ea = cd["a_elem"]
    eb = cd["b_elem"]
    up_e = cd["up_elem"]
    dn_e = cd["dn_elem"]
    fa_i = cd["fa_int"]
    fb_i = cd["fb_int"]
    l_frags = cd["l_frags"]
    l_fkeys_set = set(cd["l_fkeys"])
    m_val = int(cd["m_val"])

    a_frags = [fk_map[k] for k in ea["fkeys"] if k in fk_map]
    b_frags = [fk_map[k] for k in eb["fkeys"] if k in fk_map]
    a_is_comp = (ea["struct"] == "5LTR-int-3LTR")
    b_is_comp = (eb["struct"] == "5LTR-int-3LTR")

    # ---- H_end evidence ----
    a_tsd = f1atlas.eval_outer_tsd_span(fasta, ev, c, ea["start"], ea["end"], a_frags, ea["roles"], st) if a_is_comp else {"tight": False, "exact": False}
    b_tsd = f1atlas.eval_outer_tsd_span(fasta, ev, c, eb["start"], eb["end"], b_frags, eb["roles"], st) if b_is_comp else {"tight": False, "exact": False}
    h_end_a_outer_tsd = bool(a_tsd["exact"] or a_tsd["tight"])
    h_end_b_outer_tsd = bool(b_tsd["exact"] or b_tsd["tight"])
    h_end_b_start_le200 = bool(max(0, int(fb_i["cons_start"]) - 1) <= 200)

    a_ident, a_pit = _eval_complete_ltr_pit(ea, fk_map, fasta, scorer, f0_md, f0_cd) if a_is_comp else (None, None)
    b_ident, b_pit = _eval_complete_ltr_pit(eb, fk_map, fasta, scorer, f0_md, f0_cd) if b_is_comp else (None, None)
    h_end_a_pit_ge75 = bool(a_pit is not None and a_pit >= 0.75)
    h_end_b_pit_ge75 = bool(b_pit is not None and b_pit >= 0.75)

    # ---- H_inside evidence ----
    l_tsd = f1atlas.eval_ltr_own_tsd(fasta, ev, c, l_frags)
    h_inside_l_own_tsd = bool(l_tsd["exact"] or l_tsd["tight"])
    ltr_div = sum(f["div"] * (f["end"] - f["start"] + 1) for f in l_frags) / max(1, sum(f["end"] - f["start"] + 1 for f in l_frags))
    host_div_max = max(float(fa_i["div"]), float(fb_i["div"]))
    h_inside_l_younger = bool((host_div_max - ltr_div) > float(params["div_peel_tol"]))
    h_inside_recurrent = bool(
        match_e3_key(fa_i["frame_model"], l_frags[0]["frame_model"], cd["rel_orient"], cd["cons_pos"], accepted_e3_keys, pos_tol=20.0) is not None
    )

    ab_frags_no_l, ab_roles_no_l = _build_merged_frags_roles(up_e, dn_e, l_fkeys_set, fk_map, st, keep_l_as_internal=False)
    ab_struct = rec03.get_structure(ab_roles_no_l, ab_frags_no_l)
    ab_s = min(f["start"] for f in ab_frags_no_l) if ab_frags_no_l else min(ea["start"], eb["start"])
    ab_e = max(f["end"] for f in ab_frags_no_l) if ab_frags_no_l else max(ea["end"], eb["end"])
    same_outer_as_existing_comp = (
        (a_is_comp and ab_s == ea["start"] and ab_e == ea["end"])
        or (b_is_comp and ab_s == eb["start"] and ab_e == eb["end"])
    )
    if ab_struct == "5LTR-int-3LTR" and not same_outer_as_existing_comp:
        ab_tsd = f1atlas.eval_outer_tsd_span(fasta, ev, c, ab_s, ab_e, ab_frags_no_l, ab_roles_no_l, st)
        h_inside_ab_outer_tsd = bool(ab_tsd["exact"] or ab_tsd["tight"])
    else:
        h_inside_ab_outer_tsd = False

    # ---- Frozen seam evaluation across L (with L treated as an insert) ----
    ne_list = ne_by_chrom.get(c, [])
    ne_starts = [x[0] for x in ne_list]
    pe_sp, pe_st = pe_by_c[c]
    clen = ev["chrom_len"].get(c, 100_000_000)
    p_ins = dict(params, internal_ltr_not_end=True)
    sm_ins = evaluate_seam(
        fa_i, fb_i, ev_lite, p_ins, ne_starts, ne_list, pe_st, pe_sp,
        pos_ms_by_c[c], fam_counts, clen, genome_len, skipped_frags=tuple(l_frags),
        fasta=fasta, chrom=c, te_tsd_fn=check_non_erv_tsd,
    )
    join_as_insert_score = round(float(sm_ins["score"]), 4) if sm_ins is not None else float("nan")

    dec = classify_f1_evidence(
        m_val=m_val,
        a_is_complete=a_is_comp,
        b_is_complete=b_is_comp,
        h_end_a_outer_tsd=h_end_a_outer_tsd,
        h_end_b_outer_tsd=h_end_b_outer_tsd,
        h_end_b_start_le200=h_end_b_start_le200,
        h_end_a_pit_ge75=h_end_a_pit_ge75,
        h_end_b_pit_ge75=h_end_b_pit_ge75,
        h_inside_l_own_tsd=h_inside_l_own_tsd,
        h_inside_l_younger=h_inside_l_younger,
        h_inside_recurrent=h_inside_recurrent,
        h_inside_ab_outer_tsd=h_inside_ab_outer_tsd,
        join_as_insert_score=join_as_insert_score,
        f1_mode=f1_mode,
    )
    return {
        "cand": cd,
        "decision": dec,
        "sm_ins": sm_ins,
        "join_as_insert_score": join_as_insert_score,
        "ab_frags_no_l": ab_frags_no_l,
        "ab_roles_no_l": ab_roles_no_l,
        "ab_struct": ab_struct,
        "ab_start": ab_s,
        "ab_end": ab_e,
        "h_end_a_outer_tsd": h_end_a_outer_tsd,
        "h_end_b_outer_tsd": h_end_b_outer_tsd,
        "h_end_b_start_le200": h_end_b_start_le200,
        "h_end_a_ltr_ident": a_ident if a_ident is not None else "",
        "h_end_a_pit": a_pit if a_pit is not None else "",
        "h_end_a_pit_ge75": h_end_a_pit_ge75,
        "h_end_b_pit_ge75": h_end_b_pit_ge75,
        "h_inside_l_own_tsd": h_inside_l_own_tsd,
        "h_inside_l_younger": h_inside_l_younger,
        "h_inside_recurrent": h_inside_recurrent,
        "h_inside_ab_outer_tsd": h_inside_ab_outer_tsd,
    }


def run_module_f1(
    v071_data, chroms, erv_by_chrom, ne_by_chrom, ev, params, fdr_lookup, fasta,
    accepted_e3_keys, train_data=None, train_chroms=None, f1_mode="correct_flag",
):
    """
    Execute Module F1 on `chroms`.
    Returns:
      - mutations dict: el_replace_map, el_remove_ids, el_append_lines, mem_replace_map,
                        mem_remove_ids, mem_append_lines, rel_remove_pairs, rel_remap_ids,
                        rel_append_lines, alt_append_lines
      - actions: list of layer_actions dicts (corrected + flagged_with_alternative)
      - all_eval_rows: list of dicts for all detected |m|<=50 candidates (including untouched)
      - summary: dict (including descriptive |m|<=100 and |m|<=200 candidate counts)
    """
    el_meta = v071_data["el_meta"]
    fk_map = {f["fkey"]: f for c in chroms for f in erv_by_chrom.get(c, ())}
    max_raw = int(params["max_raw_span_cluster"])

    # Detection at |m|<=50 (active) + descriptive counts at |m|<=100 and |m|<=200
    cands_50 = detect_f1_candidates(el_meta, chroms, fk_map, max_raw=max_raw, tol_m=50)
    cands_100 = detect_f1_candidates(el_meta, chroms, fk_map, max_raw=max_raw, tol_m=100)
    cands_200 = detect_f1_candidates(el_meta, chroms, fk_map, max_raw=max_raw, tol_m=200)

    # Build f0 PIT reference (strictly on train_chroms if cross-fitting, else chroms)
    scorer = LTRIdentityScorer()
    if train_data is not None and train_chroms is not None:
        base_by_c_tr = collections.defaultdict(list)
        for e in train_data["el_meta"].values():
            base_by_c_tr[e["chrom"]].append(e)
        fk_map_tr = {f["fkey"]: f for c in train_chroms for f in erv_by_chrom.get(c, ())}
    else:
        base_by_c_tr = collections.defaultdict(list)
        for e in el_meta.values():
            base_by_c_tr[e["chrom"]].append(e)
        fk_map_tr = fk_map

    f0_md, f0_cd = _build_f0_pit_for_f1(cands_50, base_by_c_tr, fk_map_tr, fk_map, fasta, scorer)

    ev_lite = ovn.build_ev_lite(ev)
    fam_counts, genome_len, pos_ms_by_c, pe_by_c = _prepare_chrom_scoring_ctx(
        chroms, el_meta, erv_by_chrom, ne_by_chrom, ev
    )

    evaluated = []
    for cd in cands_50:
        res = evaluate_f1_candidate(
            cd, fk_map, fasta, scorer, f0_md, f0_cd, ev, ev_lite, params,
            accepted_e3_keys, ne_by_chrom, pos_ms_by_c, pe_by_c, fam_counts, genome_len,
            f1_mode=f1_mode,
        )
        evaluated.append(res)

    # Deterministic conflict resolution if two `corrected` candidates touch the same element:
    # prefer higher join_as_insert_score, tie-break by (chrom, start).
    corr_indices = [
        idx for idx, r in enumerate(evaluated)
        if r["decision"]["action"] == "corrected"
    ]
    corr_indices.sort(
        key=lambda idx: (
            -(evaluated[idx]["join_as_insert_score"] if not math.isnan(evaluated[idx]["join_as_insert_score"]) else -1e9),
            evaluated[idx]["cand"]["chrom"],
            evaluated[idx]["ab_start"],
        )
    )
    consumed_eids = set()
    accepted_corr_idx = set()
    for idx in corr_indices:
        cd = evaluated[idx]["cand"]
        u_id = cd["up_elem"]["element_id"]
        d_id = cd["dn_elem"]["element_id"]
        if u_id in consumed_eids or d_id in consumed_eids:
            # Demote overlapping second merge to flagged_with_alternative so no element is double-merged
            evaluated[idx]["decision"] = dict(
                evaluated[idx]["decision"],
                action="flagged_with_alternative",
                reason_code="f1_internal_ltr_possible",
                detail="overlap_with_higher_scoring_f1_correction",
            )
            continue
        consumed_eids.add(u_id)
        consumed_eids.add(d_id)
        accepted_corr_idx.add(idx)

    # Materialize outputs
    el_replace_map = {}
    el_remove_ids = set()
    el_append_lines = []
    mem_replace_map = {}
    mem_remove_ids = set()
    mem_append_lines = []
    rel_remove_pairs = set()
    rel_remap_ids = {}
    rel_append_lines = []
    alt_append_lines = []
    actions = []
    all_eval_rows = []
    act_idx = 0
    peel_ltr_idx = 0

    for idx, r in enumerate(evaluated):
        cd = r["cand"]
        dec = r["decision"]
        c = cd["chrom"]
        st = cd["strand"]
        ea = cd["a_elem"]
        eb = cd["b_elem"]
        up_e = cd["up_elem"]
        dn_e = cd["dn_elem"]
        fa_i = cd["fa_int"]
        fb_i = cd["fb_int"]
        l_frags = cd["l_frags"]
        l_fkeys_set = set(cd["l_fkeys"])
        cls = ovn.CLASS_MAP.get(fa_i["eff_class"], fa_i["eff_class"])

        keep_l = (dec["ltr_handling"] == "kept_recurrent_internal_ltr_like")
        m_frags, m_roles = _build_merged_frags_roles(up_e, dn_e, l_fkeys_set, fk_map, st, keep_l_as_internal=keep_l)
        if keep_l:
            alt_part_str = _format_partition_str([[(f["fkey"], rl) for f, rl in zip(m_frags, m_roles)]])
        else:
            alt_part_str = _format_partition_str([
                [(f["fkey"], rl) for f, rl in zip(m_frags, m_roles)],
                [(f["fkey"], "LTR_unknown") for f in l_frags],
            ])

        new_eid = up_e["element_id"]
        new_tier = ea["tier"]
        new_struct = ea["struct"]
        m_start = min(f["start"] for f in m_frags)
        m_end = max(f["end"] for f in m_frags)

        if dec["action"] == "corrected":
            # Evaluate all local seams along merged element (ignoring recurrent_internal_ltr_like markers)
            chain_f = [f for f, rl in zip(m_frags, m_roles) if rl != "recurrent_internal_ltr_like"]
            chain_r = tuple(rl for rl in m_roles if rl != "recurrent_internal_ltr_like")
            ne_list = ne_by_chrom.get(c, [])
            ne_starts = [x[0] for x in ne_list]
            pe_sp, pe_st = pe_by_c[c]
            clen = ev["chrom_len"].get(c, 100_000_000)
            p_ins = dict(params, internal_ltr_not_end=True)

            local_seams = []
            for f1_, f2_ in zip(chain_f[:-1], chain_f[1:]):
                if f1_["fkey"] == fa_i["fkey"] and f2_["fkey"] == fb_i["fkey"]:
                    if r["sm_ins"] is not None:
                        local_seams.append(r["sm_ins"])
                else:
                    sm_k = evaluate_seam(
                        f1_, f2_, ev_lite, params, ne_starts, ne_list, pe_st, pe_sp,
                        pos_ms_by_c[c], fam_counts, clen, genome_len, skipped_frags=(),
                        fasta=fasta, chrom=c, te_tsd_fn=check_non_erv_tsd,
                    )
                    if sm_k is not None:
                        local_seams.append(sm_k)

            x2_list = ev.get("x2_by_chrom", {}).get(c, [])
            x2_starts = [x["start"] for x in x2_list]
            new_struct = rec03.get_structure(chain_r, chain_f)
            end_ev = None
            if new_struct == "5LTR-int-3LTR":
                end_ev = rec03.evaluate_outer_ends(
                    fasta, scorer, c, x2_list, x2_starts, chain_f, chain_r, params, {}, ev=ev_lite
                )
            total_sc = round(
                sum(float(s["score"]) for s in local_seams)
                + (float(end_ev.get("end_bonus", 0.0)) if end_ev else 0.0),
                4,
            )
            eff_margin = round(max(0.0, min(up_e["margin"], dn_e["margin"], r["join_as_insert_score"])), 4)
            eobj = {
                "frags": chain_f,
                "roles": chain_r,
                "strand": st,
                "start": m_start,
                "end": m_end,
                "margin": eff_margin,
                "local_seams": local_seams,
                "end_ev": end_ev,
            }
            raw_tier, tier_reason = rec03.grade_element_tier(
                eobj, fasta, c, params, fdr_lookup=fdr_lookup, ev=ev_lite
            )
            new_tier = _cap_tier_at_t3(raw_tier)
            cap_note = f";capped_from={raw_tier}" if raw_tier != new_tier else ""
            dem_str = f"layer_corrected_f1({tier_reason}{cap_note})"
            fams_str = ";".join(dict.fromkeys(f["frame_model"] for f in m_frags))
            divs = [float(f["div"]) for f in m_frags]
            div_rng = round(max(divs) - min(divs), 2) if divs else 0.0
            cre_flag = str(any(bool(s.get("cons_region_effect", False)) for s in local_seams))

            el_replace_map[new_eid] = (
                f"{new_eid}\t{c}\t{m_start}\t{m_end}\t{st}\t{new_struct}\t{fams_str}\t"
                f"{len(m_frags)}\t{new_tier}\t{total_sc}\t{eff_margin}\t{dem_str}\t{div_rng}\t{cre_flag}\n"
            ).encode("utf-8")
            el_remove_ids.add(dn_e["element_id"])
            mem_replace_map[new_eid] = [
                f"{new_eid}\t{f['fkey']}\t{rl}\t{ord_i}\n".encode("utf-8")
                for ord_i, (f, rl) in enumerate(zip(m_frags, m_roles), 1)
            ]
            mem_remove_ids.add(dn_e["element_id"])
            rel_remap_ids[dn_e["element_id"]] = new_eid

            if dec["ltr_handling"] == "peeled_nested_in":
                peel_ltr_idx += 1
                ltr_eid = f"NEON_V08L_F1L{peel_ltr_idx:05d}"
                ls_g = min(f["start"] for f in l_frags)
                le_g = max(f["end"] for f in l_frags)
                l_roles = ("LTR_unknown",) * len(l_frags)
                l_eobj = {
                    "frags": l_frags, "roles": l_roles, "strand": l_frags[0]["strand"],
                    "start": ls_g, "end": le_g, "margin": 99.0, "local_seams": [], "end_ev": None,
                }
                l_raw_tier, _ = rec03.grade_element_tier(l_eobj, fasta, c, params, fdr_lookup=fdr_lookup, ev=ev_lite)
                l_tier = _cap_tier_at_t3(l_raw_tier)
                l_fams = ";".join(dict.fromkeys(f["frame_model"] for f in l_frags))
                l_divs = [float(f["div"]) for f in l_frags]
                l_div_rng = round(max(l_divs) - min(l_divs), 2) if l_divs else 0.0
                el_append_lines.append(
                    f"{ltr_eid}\t{c}\t{ls_g}\t{le_g}\t{l_frags[0]['strand']}\tsolo_LTR\t{l_fams}\t"
                    f"{len(l_frags)}\t{l_tier}\t0.0\t99.0\tlayer_corrected_f1_peeled_ltr\t{l_div_rng}\tFalse\n".encode("utf-8")
                )
                for ord_i, f in enumerate(l_frags, 1):
                    mem_append_lines.append(f"{ltr_eid}\t{f['fkey']}\tLTR_unknown\t{ord_i}\n".encode("utf-8"))
                rel_append_lines.append(
                    f"{ltr_eid}\tnested_in\t{new_eid}\tlayer_corrected_f1:peeled_internal_ltr;m={cd['m_val']}\n".encode("utf-8")
                )
            else:
                rel_append_lines.append(
                    f"{new_eid}\trecurrent_internal_ltr_like\t{new_eid}\tlayer_corrected_f1:ltr={','.join(cd['l_fkeys'])};m={cd['m_val']}\n".encode("utf-8")
                )

        elif dec["action"] == "flagged_with_alternative":
            loc_id = f"LOC_{c}_{'P' if st == '+' else 'M'}_F1_{idx + 1:05d}"
            alt_id = f"{loc_id}_alt_f1"
            sc_s = "" if math.isnan(r["join_as_insert_score"]) else f"{r['join_as_insert_score']:.4f}"
            alt_append_lines.append(
                f"{loc_id}\t{alt_id}\t{ea['element_id']}\tf1_internal_ltr_possible\tsecond_pass_layer_v0\t"
                f"f1_detail\t{dec['detail']}\t{alt_part_str}\t{sc_s}\t0.0\n".encode("utf-8")
            )

        act_row = _make_action_row(
            action_id=f"F1_{idx + 1:05d}",
            module="F1",
            action=dec["action"],
            reason_code=f"{dec['reason_code']}:{dec['detail']}" if dec["detail"] else dec["reason_code"],
            chrom=c,
            start=m_start,
            end=m_end,
            strand=st,
            igv_coords_2kb=igv_2kb(c, m_start, m_end),
            element_id_a=ea["element_id"],
            element_id_b=eb["element_id"],
            new_element_id=(new_eid if dec["action"] == "corrected" else ""),
            erv_class=cls,
            v071_tier_a=ea["tier"],
            v071_tier_b=eb["tier"],
            new_tier=(new_tier if dec["action"] == "corrected" else ea["tier"]),
            v071_struct_a=ea["struct"],
            v071_struct_b=eb["struct"],
            new_struct=(new_struct if dec["action"] == "corrected" else ea["struct"]),
            host_model=fa_i["frame_model"],
            ltr_model=l_frags[0]["frame_model"],
            m_val=cd["m_val"],
            h_end_a_outer_tsd=r["h_end_a_outer_tsd"],
            h_end_b_outer_tsd=r["h_end_b_outer_tsd"],
            h_end_b_start_le200=r["h_end_b_start_le200"],
            h_end_a_ltr_ident=r["h_end_a_ltr_ident"],
            h_end_a_pit=r["h_end_a_pit"],
            h_end_a_pit_ge75=r["h_end_a_pit_ge75"],
            h_end_any=dec["h_end_any"],
            h_inside_l_own_tsd=r["h_inside_l_own_tsd"],
            h_inside_l_younger=r["h_inside_l_younger"],
            h_inside_recurrent=r["h_inside_recurrent"],
            h_inside_ab_outer_tsd=r["h_inside_ab_outer_tsd"],
            h_inside_any=dec["h_inside_any"],
            protected_complete=dec["protected_complete"],
            join_as_insert_score=("" if math.isnan(r["join_as_insert_score"]) else r["join_as_insert_score"]),
            ltr_handling=dec["ltr_handling"],
            alternative_partition=alt_part_str,
        )
        all_eval_rows.append(act_row)
        if dec["action"] in ("corrected", "flagged_with_alternative"):
            act_idx += 1
            act_row_out = dict(act_row, action_id=f"F1_{act_idx:05d}")
            actions.append(act_row_out)

    by_action = collections.Counter(r["action"] for r in all_eval_rows)
    by_class = collections.defaultdict(lambda: collections.Counter())
    by_tier = collections.defaultdict(lambda: collections.Counter())
    for r in all_eval_rows:
        by_class[r["erv_class"]][r["action"]] += 1
        by_tier[r["v071_tier_a"]][r["action"]] += 1

    mutations = {
        "el_replace_map": el_replace_map,
        "el_remove_ids": el_remove_ids,
        "el_append_lines": el_append_lines,
        "mem_replace_map": mem_replace_map,
        "mem_remove_ids": mem_remove_ids,
        "mem_append_lines": mem_append_lines,
        "rel_remove_pairs": rel_remove_pairs,
        "rel_remap_ids": rel_remap_ids,
        "rel_append_lines": rel_append_lines,
        "alt_append_lines": alt_append_lines,
    }
    summary = {
        "n_candidates_m50": len(cands_50),
        "n_candidates_m100_descriptive": len(cands_100),
        "n_candidates_m200_descriptive": len(cands_200),
        "n_corrected": int(by_action.get("corrected", 0)),
        "n_flagged_with_alternative": int(by_action.get("flagged_with_alternative", 0)),
        "n_untouched": int(by_action.get("untouched", 0)),
        "by_class": {k: dict(v) for k, v in sorted(by_class.items())},
        "by_v071_tier_a": {k: dict(v) for k, v in sorted(by_tier.items())},
        "ltr_handling_counts": dict(collections.Counter(r["ltr_handling"] for r in all_eval_rows if r["action"] == "corrected")),
    }
    return mutations, actions, all_eval_rows, summary


def run_f1_opposite_strand_control(
    v071_data, chroms, erv_by_chrom, ne_by_chrom, ev, params, fasta,
    accepted_e3_keys, train_data=None, train_chroms=None,
):
    """
    Opposite-strand control through the EXACT same F1 module (PREREG Step 4.2):
    Builds opposite-strand pseudo-configurations exactly as in `run_v08_ovn_f1.py`
    (nearby opposite-strand internal-bearing elements A and B of the same internal frame_model
    with an end-used LTR block L between them, flipping B into A's strand frame) and passes
    them through `evaluate_f1_candidate` unchanged.
    """
    el_meta = v071_data["el_meta"]
    fk_map = {f["fkey"]: f for c in chroms for f in erv_by_chrom.get(c, ())}
    max_raw = int(params["max_raw_span_cluster"])
    max_skip = int(params["dp_max_skip"])
    cset = set(chroms)

    # Build opposite-strand pseudo-candidates matching run_v08_ovn_f1.py geometry
    pseudo_cands = []
    pseudo_fk_map = dict(fk_map)
    seen = set()

    for c in chroms:
        non_pe = [e for e in el_meta.values() if e["chrom"] == c and not e["peeled"] and e["fkeys"]]
        non_pe.sort(key=lambda e: (e["start"], e["end"]))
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
                if "int" not in eb["roles"]:
                    continue
                ea_cls = fk_map[ea["fkeys"][0]]["eff_class"] if ea["fkeys"][0] in fk_map else ""
                eb_cls = fk_map[eb["fkeys"][0]]["eff_class"] if eb["fkeys"][0] in fk_map else ""
                if ea_cls != eb_cls:
                    continue
                mb_set = {fk_map[k]["frame_model"] for k, r in zip(eb["fkeys"], eb["roles"]) if r == "int" and k in fk_map}
                if not (ma_set & mb_set):
                    continue
                if not ("5LTR" in ea["roles"] or "3LTR" in ea["roles"] or "5LTR" in eb["roles"] or "3LTR" in eb["roles"]):
                    continue

                # Flip eb into ea's strand frame (exact bijection as in run_v08_ovn_f1.py)
                target_st = ea["strand"]
                eb_flipped_fks = []
                eb_flipped_rls = []
                # Reversing strand flips 5LTR<->3LTR and reverses transcription order
                flip_role = {"5LTR": "3LTR", "3LTR": "5LTR", "int": "int", "LTR_unknown": "LTR_unknown"}
                for fk, rl in zip(reversed(eb["fkeys"]), reversed(eb["roles"])):
                    if fk not in fk_map:
                        continue
                    pfk = f"OPP_{fk}"
                    if pfk not in pseudo_fk_map:
                        nf = dict(fk_map[fk])
                        nf["fkey"] = pfk
                        nf["strand"] = target_st
                        pseudo_fk_map[pfk] = nf
                    eb_flipped_fks.append(pfk)
                    eb_flipped_rls.append(flip_role.get(rl, rl))
                if not eb_flipped_fks:
                    continue
                eb_pseudo = dict(eb, element_id=f"OPP_{eb['element_id']}", strand=target_st,
                                 fkeys=tuple(eb_flipped_fks), roles=tuple(eb_flipped_rls),
                                 struct=rec03.get_structure(eb_flipped_rls, [pseudo_fk_map[k] for k in eb_flipped_fks]))

                # Order (ea, eb_pseudo) in target_st transcription order
                if target_st == "+":
                    up_e, dn_e = ea, eb_pseudo
                else:
                    up_e, dn_e = eb_pseudo, ea

                up_fr = [pseudo_fk_map[k] for k in up_e["fkeys"] if k in pseudo_fk_map]
                dn_fr = [pseudo_fk_map[k] for k in dn_e["fkeys"] if k in pseudo_fk_map]

                # Check up_e trailing 3LTR and dn_e leading 5LTR
                checks = []
                if up_e["roles"][-1] == "3LTR":
                    k = len(up_e["roles"]) - 1
                    while k > 0 and up_e["roles"][k - 1] == "3LTR":
                        k -= 1
                    if k > 0 and up_e["roles"][k - 1] == "int":
                        dn_ints = [f for f, r in zip(dn_fr, dn_e["roles"]) if r == "int"]
                        if dn_ints:
                            checks.append(("3LTR", up_e, dn_e, up_fr[k - 1], dn_ints[0], up_fr[k:]))
                if dn_e["roles"][0] == "5LTR":
                    k = 0
                    while k < len(dn_e["roles"]) - 1 and dn_e["roles"][k + 1] == "5LTR":
                        k += 1
                    if k + 1 < len(dn_e["roles"]) and dn_e["roles"][k + 1] == "int":
                        up_ints = [f for f, r in zip(up_fr, up_e["roles"]) if r == "int"]
                        if up_ints:
                            checks.append(("5LTR", dn_e, up_e, up_ints[-1], dn_fr[k + 1], dn_fr[:k + 1]))

                for l_role, a_el, b_el, fa_i, fb_i, l_frags in checks:
                    if fa_i["frame_model"] != fb_i["frame_model"]:
                        continue
                    l_mid = 0.5 * (min(f["start"] for f in l_frags) + max(f["end"] for f in l_frags))
                    fa_mid = 0.5 * (fa_i["start"] + fa_i["end"])
                    fb_mid = 0.5 * (fb_i["start"] + fb_i["end"])
                    if target_st == "+" and not (fa_mid < l_mid < fb_mid):
                        continue
                    if target_st == "-" and not (fb_mid < l_mid < fa_mid):
                        continue
                    m_val = int(fb_i["cons_start"] - fa_i["cons_end"] - 1)
                    if abs(m_val) > 50:
                        continue
                    l_fkeys = tuple(f["fkey"] for f in l_frags)
                    dk = (c, fa_i["fkey"], fb_i["fkey"], l_fkeys)
                    if dk in seen:
                        continue
                    seen.add(dk)
                    # True original relative orientation of L vs host A
                    l_orig_st = fk_map[l_frags[0]["fkey"].replace("OPP_", "")]["strand"]
                    orig_a_st = ea["strand"]
                    pseudo_cands.append({
                        "chrom": c, "strand": target_st, "l_role_in_a": l_role,
                        "a_elem": a_el, "b_elem": b_el,
                        "up_elem": up_e, "dn_elem": dn_e,
                        "fa_int": fa_i, "fb_int": fb_i,
                        "l_frags": l_frags, "l_fkeys": l_fkeys,
                        "m_val": m_val,
                        "g_raw": int(abs(fb_i["start"] - fa_i["end"])),
                        "cons_pos": round(0.5 * (fa_i["cons_end"] + fb_i["cons_start"]), 1),
                        "rel_orient": "same" if l_orig_st == orig_a_st else "opp",
                    })

    scorer = LTRIdentityScorer()
    if train_data is not None and train_chroms is not None:
        base_by_c_tr = collections.defaultdict(list)
        for e in train_data["el_meta"].values():
            base_by_c_tr[e["chrom"]].append(e)
        fk_map_tr = {f["fkey"]: f for c in train_chroms for f in erv_by_chrom.get(c, ())}
    else:
        base_by_c_tr = collections.defaultdict(list)
        for e in el_meta.values():
            base_by_c_tr[e["chrom"]].append(e)
        fk_map_tr = fk_map

    f0_md, f0_cd = _build_f0_pit_for_f1(pseudo_cands, base_by_c_tr, fk_map_tr, pseudo_fk_map, fasta, scorer)
    ev_lite = ovn.build_ev_lite(ev)
    fam_counts, genome_len, pos_ms_by_c, pe_by_c = _prepare_chrom_scoring_ctx(
        chroms, el_meta, erv_by_chrom, ne_by_chrom, ev
    )

    rows = []
    for cd in pseudo_cands:
        res = evaluate_f1_candidate(
            cd, pseudo_fk_map, fasta, scorer, f0_md, f0_cd, ev, ev_lite, params,
            accepted_e3_keys, ne_by_chrom, pos_ms_by_c, pe_by_c, fam_counts, genome_len,
            f1_mode="correct_flag",
        )
        dec = res["decision"]
        rows.append({
            "chrom": cd["chrom"],
            "strand": cd["strand"],
            "host_model": cd["fa_int"]["frame_model"],
            "ltr_model": cd["l_frags"][0]["frame_model"],
            "m_val": cd["m_val"],
            "action": dec["action"],
            "reason_code": dec["reason_code"],
            "detail": dec["detail"],
            "h_end_any": dec["h_end_any"],
            "h_inside_any": dec["h_inside_any"],
            "h_inside_l_own_tsd": res["h_inside_l_own_tsd"],
            "h_inside_l_younger": res["h_inside_l_younger"],
            "h_inside_recurrent": res["h_inside_recurrent"],
            "h_inside_ab_outer_tsd": res["h_inside_ab_outer_tsd"],
            "join_as_insert_score": res["join_as_insert_score"],
            "igv_coords_2kb": igv_2kb(cd["chrom"], res["ab_start"], res["ab_end"]),
        })
    cnt = collections.Counter(r["action"] for r in rows)
    return {
        "n_opp_pseudo_candidates_m50": len(rows),
        "n_opp_corrected": int(cnt.get("corrected", 0)),
        "n_opp_flagged": int(cnt.get("flagged_with_alternative", 0)),
        "n_opp_untouched": int(cnt.get("untouched", 0)),
        "rows": rows,
    }


# ---------------------------------------------------------------------------
# Module tandem (labels only): full boundary-consistent shared-LTR tandems
# ---------------------------------------------------------------------------

def is_full_boundary_tandem(wear_a3, wear_b5, struct_a, struct_b, owner, sc_int3, sc_5int, compat_int3, compat_5int, max_wear=200):
    """Pure PREREG Section 3.3 predicate for full shared-LTR tandems."""
    if wear_a3 > max_wear or wear_b5 > max_wear:
        return False
    if sc_int3 is None or sc_5int is None or sc_int3 <= 0.0 or sc_5int <= 0.0:
        return False
    if compat_int3 == "nonsib_fallback" or compat_5int == "nonsib_fallback":
        return False
    if owner == "a_3LTR":
        return (struct_a == "5LTR-int-3LTR" and struct_b == "int-3LTR")
    if owner == "b_5LTR":
        return (struct_a == "5LTR-int" and struct_b == "5LTR-int-3LTR")
    return False


def run_module_tandem(v071_data, chroms, erv_by_chrom, ne_by_chrom, ev, params, fasta):
    """
    Execute Module `tandem` (labels only; zero partition or tier change).
    Detects full shared-LTR tandems (`5LTR-int-L-int-3LTR`) with `wear_a3 <= 200` and
    `wear_b5 <= 200`, compatible internal models, and both frozen `int_3LTR` and `5LTR_int`
    `evaluate_seam > 0` (`fam_compat != nonsib_fallback`).
    Labels relation `shared_ltr` on BOTH partners in `relations.tsv` and emits `action=label`
    in `layer_actions.tsv`.
    """
    el_meta = v071_data["el_meta"]
    fk_map = {f["fkey"]: f for c in chroms for f in erv_by_chrom.get(c, ())}
    cross_compat = (ev or {}).get("cross_compat", {})
    ev_lite = ovn.build_ev_lite(ev)
    fam_counts, genome_len, pos_ms_by_c, pe_by_c = _prepare_chrom_scoring_ctx(
        chroms, el_meta, erv_by_chrom, ne_by_chrom, ev
    )
    max_raw = int(params["max_raw_span_cluster"])

    def _compat_ints(ma, mb):
        if ma & mb:
            return True
        return any(((a, b) in cross_compat or (b, a) in cross_compat) for a in ma for b in mb)

    rel_append_lines = []
    actions = []
    act_idx = 0
    found_pairs = []

    for c in chroms:
        ne_list = ne_by_chrom.get(c, [])
        ne_starts = [x[0] for x in ne_list]
        pe_sp, pe_st = pe_by_c[c]
        clen = ev["chrom_len"].get(c, 100_000_000)

        for st in ("+", "-"):
            top_el = [e for e in el_meta.values() if e["chrom"] == c and e["strand"] == st and not e["peeled"] and e["fkeys"]]
            if st == "+":
                top_el.sort(key=lambda x: (x["start"], x["end"]))
            else:
                top_el.sort(key=lambda x: (-x["end"], -x["start"]))

            # Remove contained elements (exact match to 03_reconstruct_neon.py:apply_shared_ltr_tandems)
            # Keep only non-contained top-level elements on this strand
            non_cont = []
            for idx_e, e in enumerate(top_el):
                contained = False
                for o in top_el[max(0, idx_e - 10):min(len(top_el), idx_e + 11)]:
                    if o["element_id"] == e["element_id"]:
                        continue
                    if o["start"] < e["start"] and e["end"] < o["end"]:
                        contained = True
                        break
                if not contained:
                    non_cont.append(e)

            for ea, eb in zip(non_cont[:-1], non_cont[1:]):
                if "int" not in ea["roles"] or "int" not in eb["roles"]:
                    continue
                ea_fr = [fk_map[k] for k in ea["fkeys"] if k in fk_map]
                eb_fr = [fk_map[k] for k in eb["fkeys"] if k in fk_map]
                if len(ea_fr) != len(ea["roles"]) or len(eb_fr) != len(eb["roles"]):
                    continue
                if ea_fr[0]["eff_class"] != eb_fr[0]["eff_class"]:
                    continue
                ma = {f["frame_model"] for f, r in zip(ea_fr, ea["roles"]) if r == "int"}
                mb = {f["frame_model"] for f, r in zip(eb_fr, eb["roles"]) if r == "int"}
                if not _compat_ints(ma, mb):
                    continue

                owner = None
                fa_int = fb_int = None
                l_frags = None
                if ea["struct"] == "5LTR-int-3LTR" and eb["struct"] == "int-3LTR" and ea["roles"][-1] == "3LTR" and eb["roles"][0] == "int":
                    k = len(ea["roles"]) - 1
                    while k > 0 and ea["roles"][k - 1] == "3LTR":
                        k -= 1
                    if k > 0 and ea["roles"][k - 1] == "int":
                        owner = "a_3LTR"
                        fa_int = ea_fr[k - 1]
                        l_frags = ea_fr[k:]
                        fb_int = eb_fr[0]
                elif ea["struct"] == "5LTR-int" and eb["struct"] == "5LTR-int-3LTR" and ea["roles"][-1] == "int" and eb["roles"][0] == "5LTR":
                    k = 0
                    while k < len(eb["roles"]) - 1 and eb["roles"][k + 1] == "5LTR":
                        k += 1
                    if k + 1 < len(eb["roles"]) and eb["roles"][k + 1] == "int":
                        owner = "b_5LTR"
                        fa_int = ea_fr[-1]
                        l_frags = eb_fr[:k + 1]
                        fb_int = eb_fr[k + 1]

                if owner is None:
                    continue

                g_ab = (eb["start"] - ea["end"] - 1) if st == "+" else (ea["start"] - eb["end"] - 1)
                if g_ab > max_raw:
                    continue

                wear_a3 = max(0, int(fa_int.get("frame_model_len", 1)) - int(fa_int["cons_end"]))
                wear_b5 = max(0, int(fb_int["cons_start"]) - 1)
                if wear_a3 > 200 or wear_b5 > 200:
                    continue

                sm_a = evaluate_seam(
                    fa_int, l_frags[0], ev_lite, params, ne_starts, ne_list, pe_st, pe_sp,
                    pos_ms_by_c[c], fam_counts, clen, genome_len, skipped_frags=(),
                    fasta=fasta, chrom=c, te_tsd_fn=check_non_erv_tsd,
                )
                sm_b = evaluate_seam(
                    l_frags[-1], fb_int, ev_lite, params, ne_starts, ne_list, pe_st, pe_sp,
                    pos_ms_by_c[c], fam_counts, clen, genome_len, skipped_frags=(),
                    fasta=fasta, chrom=c, te_tsd_fn=check_non_erv_tsd,
                )
                sc_a = float(sm_a["score"]) if (sm_a is not None and sm_a["seam_type"] == "int_3LTR") else None
                sc_b = float(sm_b["score"]) if (sm_b is not None and sm_b["seam_type"] == "5LTR_int") else None
                cp_a = sm_a.get("fam_compat", "") if sm_a is not None else ""
                cp_b = sm_b.get("fam_compat", "") if sm_b is not None else ""

                if not is_full_boundary_tandem(wear_a3, wear_b5, ea["struct"], eb["struct"], owner, sc_a, sc_b, cp_a, cp_b, max_wear=200):
                    continue

                ts = min(ea["start"], eb["start"])
                te = max(ea["end"], eb["end"])
                l_fks_str = ",".join(f["fkey"] for f in l_frags)
                ev_str = (
                    f"layer_tandem_v0;ltr={l_fks_str};owner={owner};"
                    f"wear_a3={wear_a3};wear_b5={wear_b5};"
                    f"int_3ltr_score={sc_a:.4f};ltr5_int_score={sc_b:.4f}"
                )
                # Label relation shared_ltr on BOTH partners
                rel_append_lines.append(f"{ea['element_id']}\tshared_ltr\t{eb['element_id']}\t{ev_str}\n".encode("utf-8"))
                rel_append_lines.append(f"{eb['element_id']}\tshared_ltr\t{ea['element_id']}\t{ev_str}\n".encode("utf-8"))

                act_idx += 1
                cls = ovn.CLASS_MAP.get(ea_fr[0]["eff_class"], ea_fr[0]["eff_class"])
                actions.append(_make_action_row(
                    action_id=f"TD_{act_idx:05d}",
                    module="tandem",
                    action="label",
                    reason_code="shared_ltr",
                    chrom=c,
                    start=ts,
                    end=te,
                    strand=st,
                    igv_coords_2kb=igv_2kb(c, ts, te),
                    element_id_a=ea["element_id"],
                    element_id_b=eb["element_id"],
                    new_element_id="",
                    erv_class=cls,
                    v071_tier_a=ea["tier"],
                    v071_tier_b=eb["tier"],
                    new_tier=ea["tier"],
                    v071_struct_a=ea["struct"],
                    v071_struct_b=eb["struct"],
                    new_struct=ea["struct"],
                    host_model=fa_int["frame_model"],
                    ltr_model=l_frags[0]["frame_model"],
                    tandem_owner=owner,
                    tandem_wear_a3=wear_a3,
                    tandem_wear_b5=wear_b5,
                    tandem_int_3ltr_score=round(sc_a, 4),
                    tandem_ltr5_int_score=round(sc_b, 4),
                ))
                found_pairs.append({
                    "chrom": c, "start": ts, "end": te, "strand": st, "igv_coords_2kb": igv_2kb(c, ts, te),
                    "element_id_a": ea["element_id"], "element_id_b": eb["element_id"],
                    "owner": owner, "erv_class": cls, "host_model": fa_int["frame_model"],
                    "ltr_model": l_frags[0]["frame_model"], "wear_a3": wear_a3, "wear_b5": wear_b5,
                    "int_3ltr_score": round(sc_a, 4), "ltr5_int_score": round(sc_b, 4),
                })

    summary = {
        "n_full_boundary_tandems": len(found_pairs),
        "by_class": dict(collections.Counter(p["erv_class"] for p in found_pairs)),
        "pairs": found_pairs,
    }
    return rel_append_lines, actions, summary


# ---------------------------------------------------------------------------
# Module R2 (labels only): structure-only L1-mediated retrotransposed ERV copies
# (ZERO family names anywhere in the detector!)
# ---------------------------------------------------------------------------

def detect_r2_structural_truncation(struct, frags, roles):
    """
    Strictly structural LTR truncation check (ZERO family names read!).
    Matches `scripts/run_v08_f1_dryrun_r2.py` Part B thresholds verbatim:
      - complete_both_ltr_trunc (`5LTR-int-3LTR`): 5'LTR start trunc >= 100 bp & >= 15%
                                                   AND 3'LTR end trunc >= 100 bp & >= 15%.
      - partial_int_3ltr_trunc (`int-3LTR`):       3'LTR end trunc >= 100 bp & >= 15%.
    Returns `(category, l5_start_trunc_bp, l3_end_trunc_bp)` or `(None, 0, 0)`.
    """
    if struct == "5LTR-int-3LTR":
        l5 = [f for f, rl in zip(frags, roles) if rl == "5LTR"]
        l3 = [f for f, rl in zip(frags, roles) if rl == "3LTR"]
        if not (l5 and l3):
            return None, 0, 0
        l5_cs = min(int(f["cons_start"]) for f in l5)
        l5_mlen = max(1, int(l5[0].get("frame_model_len", 1)))
        l5_trunc = max(0, l5_cs - 1)
        l5_frac = l5_trunc / l5_mlen

        l3_ce = max(int(f["cons_end"]) for f in l3)
        l3_mlen = max(1, int(l3[-1].get("frame_model_len", 1)))
        l3_trunc = max(0, l3_mlen - l3_ce)
        l3_frac = l3_trunc / l3_mlen

        if (
            l5_trunc >= r2mod.R2_LTR5_MIN_START_BP and l5_frac >= r2mod.R2_LTR5_MIN_START_FRAC
            and l3_trunc >= r2mod.R2_LTR3_MIN_END_TRUNC_BP and l3_frac >= r2mod.R2_LTR3_MIN_END_TRUNC_FRAC
        ):
            return "complete_both_ltr_trunc", int(l5_trunc), int(l3_trunc)
        return None, int(l5_trunc), int(l3_trunc)

    if struct == "int-3LTR":
        l3 = [f for f, rl in zip(frags, roles) if rl == "3LTR"]
        if not l3:
            return None, 0, 0
        l3_ce = max(int(f["cons_end"]) for f in l3)
        l3_mlen = max(1, int(l3[-1].get("frame_model_len", 1)))
        l3_trunc = max(0, l3_mlen - l3_ce)
        l3_frac = l3_trunc / l3_mlen
        if l3_trunc >= r2mod.R2_LTR3_MIN_END_TRUNC_BP and l3_frac >= r2mod.R2_LTR3_MIN_END_TRUNC_FRAC:
            return "partial_int_3ltr_trunc", 0, int(l3_trunc)
        return None, 0, int(l3_trunc)

    return None, 0, 0


def run_module_r2(v071_data, chroms, erv_by_chrom, fasta):
    """
    Execute Module `R2` (labels only; zero partition or tier change; zero family names in detector).
    Imports frozen `r2mod.eval_r2_flanks` directly.
    """
    el_meta = v071_data["el_meta"]
    cset = set(chroms)
    fk_map = {f["fkey"]: f for c in chroms for f in erv_by_chrom.get(c, ())}

    rel_append_lines = []
    actions = []
    act_idx = 0
    n_trunc = collections.Counter()
    n_polya = collections.Counter()
    n_both = collections.Counter()
    posthoc_fams = collections.defaultdict(collections.Counter)

    elems_sorted = sorted(
        (e for e in el_meta.values() if e["chrom"] in cset and e["struct"] in ("5LTR-int-3LTR", "int-3LTR") and e["fkeys"]),
        key=lambda e: (e["chrom"], e["start"], e["end"]),
    )

    for e in elems_sorted:
        frags = [fk_map[k] for k in e["fkeys"] if k in fk_map]
        if len(frags) != len(e["roles"]):
            continue
        cat, l5_tr, l3_tr = detect_r2_structural_truncation(e["struct"], frags, e["roles"])
        if cat is None:
            continue
        n_trunc[cat] += 1
        fl = r2mod.eval_r2_flanks(fasta, e["chrom"], e["start"], e["end"], e["strand"], shift_bp=0)
        if fl is None:
            continue
        if fl["has_polya"]:
            n_polya[cat] += 1
        if not fl["has_both"]:
            continue
        n_both[cat] += 1

        ev_str = (
            f"layer_r2_v0;cat={cat};l5_trunc={l5_tr};l3_trunc={l3_tr};"
            f"polya_off={fl['polya_offset']};polya_len={fl['polya_len']};"
            f"polya_afrac={fl['polya_frac']:.3f};tsd_k={fl['tsd_k']};tsd_motif={fl['tsd_motif']}"
        )
        rel_append_lines.append(
            f"{e['element_id']}\tl1_mediated_copy_candidate\t{e['element_id']}\t{ev_str}\n".encode("utf-8")
        )
        act_idx += 1
        # Post-hoc descriptive metadata ONLY (never used in detection!)
        cls = ovn.CLASS_MAP.get(frags[0]["eff_class"], frags[0]["eff_class"])
        posthoc_fams[cat][e["families"]] += 1
        actions.append(_make_action_row(
            action_id=f"R2_{act_idx:05d}",
            module="R2",
            action="label",
            reason_code="l1_mediated_copy_candidate",
            chrom=e["chrom"],
            start=e["start"],
            end=e["end"],
            strand=e["strand"],
            igv_coords_2kb=igv_2kb(e["chrom"], e["start"], e["end"]),
            element_id_a=e["element_id"],
            element_id_b=e["element_id"],
            new_element_id=e["element_id"],
            erv_class=cls,
            v071_tier_a=e["tier"],
            v071_tier_b="",
            new_tier=e["tier"],
            v071_struct_a=e["struct"],
            v071_struct_b="",
            new_struct=e["struct"],
            r2_category=cat,
            r2_l5_start_trunc_bp=l5_tr,
            r2_l3_end_trunc_bp=l3_tr,
            r2_polya_offset=fl["polya_offset"],
            r2_polya_len=fl["polya_len"],
            r2_polya_a_frac=round(fl["polya_frac"], 4),
            r2_tsd_k=fl["tsd_k"],
            r2_tsd_motif=fl["tsd_motif"],
        ))

    summary = {
        "n_struct_truncated": dict(n_trunc),
        "n_with_polya": dict(n_polya),
        "n_labelled_polya_and_tsd": dict(n_both),
        "n_total_labelled": int(sum(n_both.values())),
        "metadata_only_prereg_rule_lt50": bool(sum(n_both.values()) < 50),
        "posthoc_top_families": {
            cat: dict(cnt.most_common(10)) for cat, cnt in posthoc_fams.items()
        },
    }
    return rel_append_lines, actions, summary


# ---------------------------------------------------------------------------
# Main layer runner (atomic byte-identical writer)
# ---------------------------------------------------------------------------

def resolve_species_paths(species):
    if species == "human":
        return {
            "in_dir": os.path.join(V05_DIR, "out_v071"),
            "erv_pkl": os.path.join(V05_DIR, "../neon/work/erv_fragments.pkl"),
            "ne_pkl": os.path.join(V05_DIR, "../neon/work/non_erv_insertions.pkl"),
            "ev_pkl": os.path.join(V05_DIR, "work/v06_ev_h39_wg.pkl"),
            "params_json": os.path.join(V05_DIR, "config/v071_params.json"),
            "fdr_json": os.path.join(V05_DIR, "config/fdr_lookup_v05.json"),
            "fasta": ovn.HFA,
            "default_chroms": list(ovn.DEV_CHROMS_H39),
        }
    if species == "mouse":
        return {
            "in_dir": os.path.join(V05_DIR, "out_v071_mouse"),
            "erv_pkl": os.path.join(V05_DIR, "data/mouse/mouse_all_erv.pkl"),
            "ne_pkl": os.path.join(V05_DIR, "data/mouse/mouse_all_non_erv.pkl"),
            "ev_pkl": os.path.join(V05_DIR, "work/v07_ev_mm_chr1_3.pkl"),
            "params_json": os.path.join(V05_DIR, "config/v071_params.json"),
            "fdr_json": os.path.join(V05_DIR, "config/fdr_lookup_v05.json"),
            "fasta": ovn.MFA,
            "default_chroms": list(ovn.MM39_CHROMS),
        }
    raise ValueError(f"Unsupported species: {species}")


def write_layer_outputs(
    out_dir,
    v071_data,
    actions,
    el_replace_map=None,
    el_remove_ids=None,
    el_append_lines=None,
    mem_replace_map=None,
    mem_remove_ids=None,
    mem_append_lines=None,
    rel_relabel_map=None,
    rel_remove_pairs=None,
    rel_remap_ids=None,
    rel_append_lines=None,
    alt_append_lines=None,
):
    """
    Write `elements.tsv`, `membership.tsv`, `relations.tsv`, `alternatives.tsv`, and
    `layer_actions.tsv` atomically, preserving exact original bytes for every untouched row.
    """
    os.makedirs(out_dir, exist_ok=True)
    el_replace_map = el_replace_map or {}
    el_remove_ids = el_remove_ids or set()
    el_append_lines = el_append_lines or []
    mem_replace_map = mem_replace_map or {}
    mem_remove_ids = mem_remove_ids or set()
    mem_append_lines = mem_append_lines or []
    rel_relabel_map = rel_relabel_map or {}
    rel_remove_pairs = rel_remove_pairs or set()
    rel_remap_ids = rel_remap_ids or {}
    rel_append_lines = rel_append_lines or []
    alt_append_lines = alt_append_lines or []

    # 1. elements.tsv
    def _gen_el():
        yield v071_data["headers"]["elements"]
        for eid, raw in v071_data["el_lines"]:
            if eid in el_remove_ids:
                continue
            if eid in el_replace_map:
                yield el_replace_map[eid]
            else:
                yield raw
        for raw in el_append_lines:
            yield raw

    _atomic_write_bytes(_gen_el(), os.path.join(out_dir, "elements.tsv"))

    # 2. membership.tsv
    def _gen_mem():
        yield v071_data["headers"]["membership"]
        emitted_replaced = set()
        for eid, raw in v071_data["mem_lines"]:
            if eid in mem_remove_ids:
                continue
            if eid in mem_replace_map:
                if eid not in emitted_replaced:
                    emitted_replaced.add(eid)
                    for r2 in mem_replace_map[eid]:
                        yield r2
            else:
                yield raw
        for raw in mem_append_lines:
            yield raw

    _atomic_write_bytes(_gen_mem(), os.path.join(out_dir, "membership.tsv"))

    # 3. relations.tsv
    def _gen_rel():
        yield v071_data["headers"]["relations"]
        for ea_id, rtype, eb_id, ev_str, raw in v071_data["rel_lines"]:
            if (ea_id, rtype, eb_id) in rel_remove_pairs:
                continue
            nea = rel_remap_ids.get(ea_id, ea_id)
            neb = rel_remap_ids.get(eb_id, eb_id)
            if nea != ea_id or neb != eb_id:
                if rtype == "nested_in" and nea == neb:
                    continue
                if rtype == "nested_in" and (ea_id, eb_id) in rel_relabel_map:
                    new_rt, new_ev = rel_relabel_map[(ea_id, eb_id)]
                    yield f"{nea}\t{new_rt}\t{neb}\t{new_ev}\n".encode("utf-8")
                else:
                    yield f"{nea}\t{rtype}\t{neb}\t{ev_str}\n".encode("utf-8")
            elif rtype == "nested_in" and (ea_id, eb_id) in rel_relabel_map:
                new_rt, new_ev = rel_relabel_map[(ea_id, eb_id)]
                yield f"{ea_id}\t{new_rt}\t{eb_id}\t{new_ev}\n".encode("utf-8")
            else:
                yield raw
        for raw in rel_append_lines:
            yield raw

    _atomic_write_bytes(_gen_rel(), os.path.join(out_dir, "relations.tsv"))

    # 4. alternatives.tsv
    def _gen_alt():
        yield v071_data["headers"]["alternatives"]
        for raw in v071_data["alt_lines"]:
            yield raw
        for raw in alt_append_lines:
            yield raw

    _atomic_write_bytes(_gen_alt(), os.path.join(out_dir, "alternatives.tsv"))

    # 5. layer_actions.tsv
    df_act = pd.DataFrame(actions, columns=LAYER_ACTION_COLS)
    atomic_write_tsv(df_act, os.path.join(out_dir, "layer_actions.tsv"))


def run_second_pass_layer(
    in_dir,
    out_dir,
    chroms,
    second_pass_layer_v0=False,
    modules=("e3", "f1", "tandem", "r2"),
    species="human",
    erv_pkl=None,
    ne_pkl=None,
    ev_pkl=None,
    params_json=None,
    fdr_json=None,
    fasta_path=None,
    train_chroms=None,
    f1_mode="correct_flag",
    no_align_evidence=False,
    wd=None,
):
    """
    Top-level entry point for the second-pass layer.
    When `second_pass_layer_v0=False` (default), writes a byte-identical copy of the target
    chroms slice (or full input when `chroms is None`) and an empty `layer_actions.tsv`.
    """
    t0 = time.time()
    os.makedirs(out_dir, exist_ok=True)
    paths = resolve_species_paths(species)
    in_dir = in_dir or paths["in_dir"]
    erv_pkl = erv_pkl or paths["erv_pkl"]
    ne_pkl = ne_pkl or paths["ne_pkl"]
    ev_pkl = ev_pkl or paths["ev_pkl"]
    params_json = params_json or paths["params_json"]
    fdr_json = fdr_json or paths["fdr_json"]
    fasta_path = fasta_path or paths["fasta"]

    if wd is not None:
        daytime_resource_guard(wd, f"layer_start_{species}")

    chroms_arg = None if (chroms is None or chroms == "ALL") else list(chroms)
    v071_data = stream_filter_v071_raw(in_dir, chroms_arg)
    target_chroms = chroms_arg if chroms_arg is not None else list(dict.fromkeys(e["chrom"] for e in v071_data["el_meta"].values()))
    active_mods = set(m.lower() for m in modules) if second_pass_layer_v0 else set()

    if not second_pass_layer_v0 or not active_mods:
        write_layer_outputs(out_dir, v071_data, actions=[])
        summary = {
            "second_pass_layer_v0": False,
            "modules": [],
            "species": species,
            "chroms": "ALL" if chroms_arg is None else target_chroms,
            "n_chroms": len(target_chroms),
            "n_elements_in": len(v071_data["el_lines"]),
            "n_actions": 0,
            "elapsed_s": round(time.time() - t0, 2),
        }
        atomic_write_json(summary, os.path.join(out_dir, "layer_summary.json"))
        return summary

    # Load frozen inputs only for needed chromosomes (+ train_chroms if cross-fitting / dev-trained GW)
    need_chroms = list(dict.fromkeys(target_chroms + (list(train_chroms) if train_chroms else [])))
    with open(erv_pkl, "rb") as fh:
        erv_all = pickle.load(fh)
    with open(ne_pkl, "rb") as fh:
        ne_all = pickle.load(fh)
    with open(ev_pkl, "rb") as fh:
        ev = pickle.load(fh)
    with open(params_json, "r") as fh:
        params = json.load(fh)
    fdr_lookup = ovn.load_fdr_lookup(fdr_json)

    # Filter pickles strictly to need_chroms (never touch excluded chroms)
    erv_by_chrom = {c: erv_all.get(c, []) for c in need_chroms}
    ne_by_chrom = {c: ne_all.get(c, []) for c in need_chroms}
    del erv_all, ne_all

    if no_align_evidence:
        erv_by_chrom, _ = rec03.validate_and_prepare_inputs(
            erv_by_chrom, ev, [c for c in need_chroms if c in erv_by_chrom], no_align_evidence=True
        )

    train_data = None
    if train_chroms is not None:
        tr_set = set(train_chroms)
        if tr_set.issubset(set(target_chroms)):
            tr_el = {eid: e for eid, e in v071_data["el_meta"].items() if e["chrom"] in tr_set}
            tr_rel = [r for r in v071_data["rel_rows"] if r[0] in tr_el or r[2] in tr_el]
            train_data = {"el_meta": tr_el, "rel_rows": tr_rel}
        else:
            train_data = stream_filter_v071_raw(in_dir, train_chroms)

    chroms = target_chroms

    fasta = IndexedFasta(fasta_path)
    actions = []
    rel_relabel_map = {}
    el_replace_map = {}
    el_remove_ids = set()
    el_append_lines = []
    mem_replace_map = {}
    mem_remove_ids = set()
    mem_append_lines = []
    rel_remove_pairs = set()
    rel_remap_ids = {}
    rel_append_lines = []
    alt_append_lines = []
    mod_summaries = {}

    try:
        accepted_e3_keys = []
        if "e3" in active_mods or "f1" in active_mods:
            if wd is not None:
                daytime_resource_guard(wd, f"layer_e3_{species}")
            e3_rel_map, e3_actions, accepted_e3_keys, e3_sum = run_module_e3(
                v071_data, chroms, erv_by_chrom, ne_by_chrom, ev, fasta,
                train_data=train_data, train_chroms=train_chroms,
            )
            if "e3" in active_mods:
                rel_relabel_map.update(e3_rel_map)
                actions.extend(e3_actions)
                mod_summaries["e3"] = e3_sum
                if e3_sum["keys_null_calibrated"] or e3_sum["keys_registered_4_3"]:
                    all_k = {d["key_id"]: d for d in e3_sum["keys_null_calibrated"] + e3_sum["keys_registered_4_3"]}
                    atomic_write_tsv(pd.DataFrame(list(all_k.values())), os.path.join(out_dir, "e3_keys.tsv"))
            else:
                mod_summaries["e3_for_f1_only"] = {
                    "n_keys_null_calibrated": len(accepted_e3_keys),
                }

        if "f1" in active_mods:
            if wd is not None:
                daytime_resource_guard(wd, f"layer_f1_{species}")
            f1_mut, f1_actions, f1_all_rows, f1_sum = run_module_f1(
                v071_data, chroms, erv_by_chrom, ne_by_chrom, ev, params, fdr_lookup, fasta,
                accepted_e3_keys, train_data=train_data, train_chroms=train_chroms, f1_mode=f1_mode,
            )
            el_replace_map.update(f1_mut["el_replace_map"])
            el_remove_ids.update(f1_mut["el_remove_ids"])
            el_append_lines.extend(f1_mut["el_append_lines"])
            mem_replace_map.update(f1_mut["mem_replace_map"])
            mem_remove_ids.update(f1_mut["mem_remove_ids"])
            mem_append_lines.extend(f1_mut["mem_append_lines"])
            rel_remove_pairs.update(f1_mut["rel_remove_pairs"])
            rel_remap_ids.update(f1_mut["rel_remap_ids"])
            rel_append_lines.extend(f1_mut["rel_append_lines"])
            alt_append_lines.extend(f1_mut["alt_append_lines"])
            actions.extend(f1_actions)
            mod_summaries["f1"] = f1_sum
            atomic_write_tsv(pd.DataFrame(f1_all_rows, columns=LAYER_ACTION_COLS), os.path.join(out_dir, "f1_candidates_all.tsv"))

        if "tandem" in active_mods:
            if wd is not None:
                daytime_resource_guard(wd, f"layer_tandem_{species}")
            td_rel, td_actions, td_sum = run_module_tandem(
                v071_data, chroms, erv_by_chrom, ne_by_chrom, ev, params, fasta
            )
            rel_append_lines.extend(td_rel)
            actions.extend(td_actions)
            mod_summaries["tandem"] = td_sum

        if "r2" in active_mods:
            if wd is not None:
                daytime_resource_guard(wd, f"layer_r2_{species}")
            r2_rel, r2_actions, r2_sum = run_module_r2(
                v071_data, chroms, erv_by_chrom, fasta
            )
            rel_append_lines.extend(r2_rel)
            actions.extend(r2_actions)
            mod_summaries["r2"] = r2_sum
    finally:
        fasta.close()

    write_layer_outputs(
        out_dir,
        v071_data,
        actions=actions,
        el_replace_map=el_replace_map,
        el_remove_ids=el_remove_ids,
        el_append_lines=el_append_lines,
        mem_replace_map=mem_replace_map,
        mem_remove_ids=mem_remove_ids,
        mem_append_lines=mem_append_lines,
        rel_relabel_map=rel_relabel_map,
        rel_remove_pairs=rel_remove_pairs,
        rel_remap_ids=rel_remap_ids,
        rel_append_lines=rel_append_lines,
        alt_append_lines=alt_append_lines,
    )

    summary = {
        "second_pass_layer_v0": True,
        "modules": sorted(active_mods),
        "f1_mode": f1_mode,
        "species": species,
        "chroms": list(chroms),
        "train_chroms": list(train_chroms) if train_chroms else None,
        "n_elements_in": len(v071_data["el_lines"]),
        "n_actions": len(actions),
        "module_summaries": mod_summaries,
        "elapsed_s": round(time.time() - t0, 2),
    }
    atomic_write_json(summary, os.path.join(out_dir, "layer_summary.json"))
    if wd is not None:
        daytime_resource_guard(wd, f"layer_done_{species}")
    return summary


def main():
    ap = argparse.ArgumentParser(description="TEjoiner-ERV Second-Pass Layer Pilot v0")
    ap.add_argument("--species", choices=("human", "mouse"), default="human")
    ap.add_argument("--in-dir", default=None)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--chroms", default=None, help="Comma-separated chrom list, or 'ALL' (default: dev chroms)")
    ap.add_argument("--train-chroms", default=None, help="Optional comma-separated train chroms (e.g. h39_dev)")
    ap.add_argument("--second-pass-layer-v0", action="store_true", default=False,
                    help="Enable second-pass layer v0 (default OFF = byte-identical copy)")
    ap.add_argument("--modules", default="e3,f1,tandem,r2", help="Comma-separated active modules when layer is ON")
    ap.add_argument("--f1-mode", choices=("correct_flag", "flag_only"), default="correct_flag")
    ap.add_argument("--no-align-evidence", action="store_true", default=False)
    ap.add_argument("--no-watchdog", action="store_true", default=False)
    args = ap.parse_args()

    paths = resolve_species_paths(args.species)
    if args.chroms is None:
        chroms = paths["default_chroms"]
    elif args.chroms == "ALL":
        chroms = None
    else:
        chroms = args.chroms.split(",")
    train_chroms = args.train_chroms.split(",") if args.train_chroms else None
    modules = [m.strip() for m in args.modules.split(",") if m.strip()]
    wd = None if args.no_watchdog else make_daytime_watchdog()

    res = run_second_pass_layer(
        in_dir=args.in_dir,
        out_dir=args.out_dir,
        chroms=chroms,
        second_pass_layer_v0=args.second_pass_layer_v0,
        modules=modules,
        species=args.species,
        train_chroms=train_chroms,
        f1_mode=args.f1_mode,
        no_align_evidence=args.no_align_evidence,
        wd=wd,
    )
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
