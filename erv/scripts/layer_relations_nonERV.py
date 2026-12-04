#!/usr/bin/env python3
"""
joinTEr v0.8 Pure Annotation Layer: Non-ERV Nesting Relations.

Reads ONLY frozen v0.8 outputs (`out_v08/*`), RepeatMasker `.out`
(or UCSC `rmsk.txt.gz`), and the engine's existing fragment/seam/peel
sources (reusing `scripts/scoring.py::compute_peeled_insertions` and
`scripts/seq_utils.py::check_non_erv_tsd` directly — never reimplementing
peeling and never editing any join, tier, or partition).

Outputs to a NEW directory (default `out_v08_relations_layer/`):
  - `relations_nonERV.tsv`  (4-column schema identical to `out_v08/relations.tsv`)
  - `relations_all.tsv`     (exact original `out_v08/relations.tsv` + new rows)
  - `manifest.tsv`          (input & output file paths, sizes, line counts, SHA-256)
  - `outputs.sha256`        (verified with `sha256sum -c`)
  - `summary.json`          (counts, strand shares, audit comparison, runtime, RAM)
"""

import argparse
import bisect
import collections
import gzip
import hashlib
import json
import os
import pickle
import resource
import subprocess
import sys
import time
import pandas as pd

V05_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT_DIR = os.environ.get("JOINTER_DATA_ROOT", V05_DIR)
SCRIPTS_DIR = os.path.join(V05_DIR, "scripts")

if SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, SCRIPTS_DIR)

import scoring as engine_scoring
import watchdog as wd_mod
from seq_utils import IndexedFasta, _is_low_complexity_kmer, check_non_erv_tsd

ERV_CLASSES = {"LTR/ERV1", "LTR/ERVK", "LTR/ERVL", "LTR/ERVL-MaLR"}
INTERSPERSED_CLASSES = {"LINE", "SINE", "DNA", "LTR", "Retroposon", "RC"}
MM39_CHROMS = ["chr1", "chr2", "chr3"]
HELDOUT_12_CHROMS = {
    "chr2", "chr4", "chr6", "chr8", "chr10", "chr12",
    "chr14", "chr16", "chr18", "chr20", "chr22", "chrX",
}
MM39_ALLOWED_CHROMS = set(MM39_CHROMS)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def has_exact_own_tsd(chrom_seq, start_1b, end_1b, fam_top):
    """Exact own TSD check using an in-memory chromosome string (1-based inclusive)."""
    clen = len(chrom_seq)
    if clen == 0 or start_1b <= 25 or end_1b >= clen - 25 or end_1b < start_1b:
        return False
    if fam_top in ("SINE", "LINE", "Retroposon"):
        ls = chrom_seq[start_1b - 19: start_1b + 3]
        rs = chrom_seq[end_1b - 4: end_1b + 18]
        k = 7
    else:
        ls = chrom_seq[start_1b - 7: start_1b + 1]
        rs = chrom_seq[end_1b - 2: end_1b + 6]
        k = 4
    if len(ls) < k or len(rs) < k:
        return False
    seen = set()
    for i in range(len(ls) - k + 1):
        km = ls[i:i + k]
        if not _is_low_complexity_kmer(km):
            seen.add(km)
    if not seen:
        return False
    for j in range(len(rs) - k + 1):
        if rs[j:j + k] in seen:
            return True
    return False

MIN_MEM_AVAIL_GIB = 10.0
PAUSE_TEMP_C = 85.0
RESUME_TEMP_C = 75.0
STOP_TEMP_C = 90.0


def guard_resources(step_label):
    """Enforce MemAvailable >= 10 GiB, pause at >= 85 C, stop safely at >= 90 C."""
    mem_gib, swap_gib = wd_mod.read_mem_swap_gib()
    if mem_gib < MIN_MEM_AVAIL_GIB:
        raise RuntimeError(
            f"[guard:{step_label}] MemAvailable={mem_gib:.2f} GiB < {MIN_MEM_AVAIL_GIB:.1f} GiB; stopping safely."
        )
    temp_c = wd_mod.read_cpu_temp_c()
    if temp_c is None:
        return mem_gib, None
    if temp_c >= STOP_TEMP_C:
        raise RuntimeError(
            f"[guard:{step_label}] CPU temp={temp_c:.1f} C >= {STOP_TEMP_C:.0f} C; stopping safely."
        )
    if temp_c >= PAUSE_TEMP_C:
        print(f"[guard:{step_label}] CPU temp={temp_c:.1f} C >= {PAUSE_TEMP_C:.0f} C; pausing until <= {RESUME_TEMP_C:.0f} C...", flush=True)
        waited = 0
        while True:
            time.sleep(10)
            waited += 10
            temp_c = wd_mod.read_cpu_temp_c()
            if temp_c is None or temp_c <= RESUME_TEMP_C:
                print(f"[guard:{step_label}] Resuming after {waited}s (temp={temp_c}).", flush=True)
                break
            if temp_c >= STOP_TEMP_C:
                raise RuntimeError(
                    f"[guard:{step_label}] CPU temp={temp_c:.1f} C >= {STOP_TEMP_C:.0f} C during cooldown; stopping safely."
                )
    return mem_gib, temp_c


def child_class_bucket(cls_full, species="human"):
    """Map RepeatMasker class/family into summary buckets."""
    if species == "human":
        if cls_full == "SINE/Alu":
            return "Alu"
        if cls_full == "LINE/L1":
            return "L1"
        if cls_full == "Retroposon/SVA":
            return "SVA"
        return "other"
    # Mouse: standard buckets (B1/B2/B4/Alu SINEs, L1, other)
    if cls_full in ("SINE/Alu", "SINE/B2", "SINE/B4", "SINE/ID"):
        return "SINE_B"
    if cls_full == "LINE/L1":
        return "L1"
    if cls_full.startswith("LTR/"):
        return "nonERV_LTR"
    return "other"


def load_v08_tables(in_dir, allowed_chroms=None):
    """Load frozen v0.8 elements, membership, and original relations."""
    el_path = os.path.join(in_dir, "elements.tsv")
    mem_path = os.path.join(in_dir, "membership.tsv")
    rel_path = os.path.join(in_dir, "relations.tsv")

    df_el = pd.read_csv(
        el_path, sep="\t",
        usecols=["element_id", "chrom", "start", "end", "strand", "structure", "families", "n_fragments", "tier"],
        low_memory=False,
    )
    if allowed_chroms is not None:
        cset = set(allowed_chroms)
        df_el = df_el[df_el["chrom"].isin(cset)].copy()

    el_info = {}
    chrom_order = []
    seen_ch = set()
    for r in df_el.itertuples(index=False):
        ch = str(r.chrom)
        if ch not in seen_ch:
            seen_ch.add(ch)
            chrom_order.append(ch)
        el_info[str(r.element_id)] = {
            "chrom": ch,
            "start": int(r.start),
            "end": int(r.end),
            "strand": str(r.strand),
            "structure": str(r.structure),
            "families": str(r.families),
            "n_fragments": int(r.n_fragments),
            "tier": str(r.tier),
        }

    df_mem = pd.read_csv(mem_path, sep="\t", usecols=["element_id", "fragment_key", "order_in_element"], low_memory=False)
    if allowed_chroms is not None:
        df_mem = df_mem[df_mem["element_id"].isin(el_info)].copy()

    df_rel = pd.read_csv(rel_path, sep="\t", low_memory=False)
    nested_erv_by_host = collections.defaultdict(list)
    for r in df_rel[df_rel["relation"] == "nested_in"].itertuples(index=False):
        ca = str(r.element_id_a)
        cb = str(r.element_id_b)
        if ca in el_info and cb in el_info:
            ia = el_info[ca]
            # Tuple format expected by scoring.compute_peeled_insertions: (es, ee, ediv, esup, eid)
            nested_erv_by_host[cb].append((ia["start"], ia["end"], 0.0, "complete", ca))
    for cb in nested_erv_by_host:
        nested_erv_by_host[cb].sort(key=lambda x: (x[0], x[1]))

    return el_info, chrom_order, df_mem, df_rel, nested_erv_by_host


def load_evidence_seams(ev_path, allowed_chroms=None):
    """Load joined seams logged by the frozen core engine (`evidence.tsv`)."""
    ev_joined = {}
    if not ev_path or not os.path.exists(ev_path):
        return ev_joined
    df_ev = pd.read_csv(
        ev_path, sep="\t",
        usecols=["chrom", "fragment_a", "fragment_b", "decision", "I_nonerv", "I_erv", "m", "g_raw", "g_coll", "peel_sources"],
        low_memory=False,
    )
    if allowed_chroms is not None:
        df_ev = df_ev[df_ev["chrom"].isin(set(allowed_chroms))]
    for r in df_ev[df_ev["decision"] == "joined"].itertuples(index=False):
        rec = {
            "I_nonerv": int(r.I_nonerv),
            "I_erv": int(r.I_erv),
            "m": int(r.m),
            "g_raw": int(r.g_raw),
            "g_coll": int(r.g_coll),
            "peel_sources": "" if pd.isna(r.peel_sources) else str(r.peel_sources),
        }
        fa = str(r.fragment_a)
        fb = str(r.fragment_b)
        ev_joined[(fa, fb)] = rec
        ev_joined[(fb, fa)] = rec
    return ev_joined


def build_host_gaps(el_info, df_mem, erv_fmap, ev_joined):
    """
    Build all consecutive inter-fragment host gaps for multi-fragment v0.8 elements.
    Returns:
      gaps_by_chr: dict[chrom] -> list of gap dicts
      host_frags_by_eid: dict[eid] -> sorted list of (start, end, fkey, rm_row)
    """
    by_el = collections.defaultdict(list)
    for r in df_mem.itertuples(index=False):
        eid = str(r.element_id)
        fk = str(r.fragment_key)
        f = erv_fmap[fk]
        by_el[eid].append((
            int(f["start"]),
            int(f["end"]),
            float(f["div"]),
            int(f["cons_start"]),
            int(f["cons_end"]),
            str(f["frame_model"]),
            str(f["part"]),
            str(f["strand"]),
            fk,
            int(f["rm_row"]),
        ))

    gaps_by_chr = collections.defaultdict(list)
    host_frags_by_eid = {}
    for eid, flist in by_el.items():
        flist.sort(key=lambda x: (x[0], x[1], x[9]))
        host_frags_by_eid[eid] = [(x[0], x[1], x[8], x[9]) for x in flist]
        if len(flist) < 2:
            continue
        info = el_info[eid]
        ch = info["chrom"]
        hst = info["strand"]
        hs, he = info["start"], info["end"]
        for g_idx, (a, b) in enumerate(zip(flist[:-1], flist[1:])):
            gs = a[1] + 1
            ge = b[0] - 1
            if ge < gs:
                continue
            evrec = ev_joined.get((a[8], b[8]))
            if evrec is not None:
                m_val = evrec["m"]
            elif a[5] == b[5] and a[6] == b[6]:
                m_val = (b[3] - a[4] - 1) if hst == "+" else (a[3] - b[4] - 1)
            else:
                m_val = None
            # Transcriptional 5'->3' seam pair label
            fa_key, fb_key = (a[8], b[8]) if hst == "+" else (b[8], a[8])
            gaps_by_chr[ch].append({
                "gap_idx": g_idx,
                "gs": gs,
                "ge": ge,
                "left_start": a[0],
                "left_end": a[1],
                "right_start": b[0],
                "right_end": b[1],
                "eid": eid,
                "host_start": hs,
                "host_end": he,
                "host_span": he - hs + 1,
                "host_strand": hst,
                "max_host_div": max(a[2], b[2]),
                "m": m_val,
                "fa_key": fa_key,
                "fb_key": fb_key,
                "evrec": evrec,
            })
    return gaps_by_chr, host_frags_by_eid


def stream_non_erv_human(rm_out_path, target_chroms, erv_rm_rows):
    """
    Stream RepeatMasker 4.1.8 `.out` for non-ERV rows on target_chroms.
    Returns:
      ne_engine_by_chr: exact 12-tuple list expected by `scoring.compute_peeled_insertions`
      ne_meta_by_chr:   parallel list of (rm_row, is_interspersed) for each entry
    """
    tset = set(target_chroms)
    ne_engine_by_chr = collections.defaultdict(list)
    ne_meta_by_chr = collections.defaultdict(list)
    n_total = 0
    n_interspersed = 0

    with open(rm_out_path, "r") as fh:
        for _ in range(3):
            fh.readline()
        for rm_row, line in enumerate(fh, start=1):
            parts = line.split()
            if len(parts) < 15:
                continue
            n_total += 1
            chrom = parts[4]
            if chrom not in tset:
                continue
            cls = parts[10]
            if cls in ERV_CLASSES or rm_row in erv_rm_rows:
                continue
            fam_top = cls.split("/")[0]
            beg = int(parts[5])
            end = int(parts[6])
            is_mobile = (fam_top in INTERSPERSED_CLASSES)
            is_simple = (fam_top in ("Simple_repeat", "Low_complexity") and (end - beg + 1) <= 1500)
            if not (is_mobile or is_simple):
                continue
            strand = "-" if parts[8] == "C" else "+"
            sw_score = int(parts[0])
            is_star = (len(parts) >= 16 and parts[15] == "*")
            rep_name = parts[9]
            div = float(parts[1])
            if strand == "+":
                rs = int(parts[11])
                re_ = int(parts[12])
                rl = int(parts[13].strip("()"))
            else:
                rl = int(parts[11].strip("()"))
                re_ = int(parts[12])
                rs = int(parts[13])
            cons_len = max(1, re_ + rl)
            cons_cov = min(1.0, max(0.0, (re_ - rs + 1) / cons_len))
            rm_id = int(parts[14])

            # Store paired tuple for sorting, then split so indices match 1:1
            ne_engine_by_chr[chrom].append((
                beg, end, strand, rm_id, div, fam_top, cls, rep_name, cons_cov, rl, is_mobile, is_simple,
                rm_row, sw_score, is_star,
            ))
            if is_mobile:
                n_interspersed += 1

    out_engine = {}
    out_meta = {}
    for ch, lst in ne_engine_by_chr.items():
        lst.sort(key=lambda x: (x[0], x[1], x[12]))
        out_engine[ch] = [x[:12] for x in lst]
        out_meta[ch] = [(x[12], x[10], x[13], x[14]) for x in lst]  # (rm_row, is_interspersed, sw_score, is_star)
    return out_engine, out_meta, {"n_rm_rows_total": n_total, "n_non_erv_interspersed": n_interspersed}


def stream_non_erv_mouse(rmsk_gz_path, target_chroms, erv_rm_rows):
    """
    Stream mm39 UCSC `rmsk.txt.gz` strictly on allowed mouse chr1-3 for non-ERV rows.
    """
    tset = set(target_chroms)
    if not tset <= MM39_ALLOWED_CHROMS:
        raise AssertionError(f"FORBIDDEN mouse chromosomes requested: {sorted(tset - MM39_ALLOWED_CHROMS)}")
    ne_engine_by_chr = collections.defaultdict(list)
    n_total = 0
    n_interspersed = 0

    with gzip.open(rmsk_gz_path, "rt") as fh:
        for rm_row, line in enumerate(fh, start=1):
            p = line.rstrip("\n").split("\t")
            if len(p) < 17:
                continue
            n_total += 1
            chrom = p[5]
            if chrom not in tset:
                continue
            rep_class = p[11]
            rep_fam = p[12]
            cls = f"{rep_class}/{rep_fam}" if rep_fam else rep_class
            if cls in ERV_CLASSES or rm_row in erv_rm_rows:
                continue
            beg = int(p[6]) + 1
            end = int(p[7])
            fam_top = rep_class
            is_mobile = (fam_top in INTERSPERSED_CLASSES)
            is_simple = (fam_top in ("Simple_repeat", "Low_complexity") and (end - beg + 1) <= 1500)
            if not (is_mobile or is_simple):
                continue
            sw_score = int(p[1])
            strand = p[9]
            rep_name = p[10]
            div = int(p[2]) / 10.0
            if strand == "+":
                rs = max(1, int(p[13]))
                re_ = int(p[14])
                rl = max(0, -int(p[15]))
            else:
                rl = max(0, -int(p[13]))
                re_ = int(p[14])
                rs = max(1, int(p[15]))
            if rs > re_:
                rs, re_ = re_, rs
            implied_len = max(1, re_ + rl)
            cons_cov = min(1.0, max(0.0, (re_ - rs + 1) / implied_len))
            rm_id = int(p[16])

            ne_engine_by_chr[chrom].append((
                beg, end, strand, rm_id, div, fam_top, cls, rep_name, cons_cov, rl, is_mobile, is_simple,
                rm_row, sw_score, False,
            ))
            if is_mobile:
                n_interspersed += 1

    out_engine = {}
    out_meta = {}
    for ch, lst in ne_engine_by_chr.items():
        lst.sort(key=lambda x: (x[0], x[1], x[12]))
        out_engine[ch] = [x[:12] for x in lst]
        out_meta[ch] = [(x[12], x[10], x[13], x[14]) for x in lst]
    return out_engine, out_meta, {"n_rm_rows_total": n_total, "n_non_erv_interspersed": n_interspersed}


def annotate_non_erv_relations(
    species,
    in_dir,
    out_dir,
    rm_path,
    erv_pkl_path,
    ev_tsv_path,
    params_path,
    fasta_path,
    chroms=None,
):
    """Run the pure non-ERV nesting annotation layer and verify all contracts."""
    t0 = time.time()
    wd_mod.set_single_thread_blas()

    if species == "mouse":
        if chroms is None:
            chroms = list(MM39_CHROMS)
        if not set(chroms) <= MM39_ALLOWED_CHROMS:
            raise AssertionError(f"FORBIDDEN mouse chroms: {sorted(set(chroms) - MM39_ALLOWED_CHROMS)}")

    guard_resources("init")

    # 0. Record pre-run SHA-256 of frozen v0.8 files
    frozen_core_files = ["elements.tsv", "membership.tsv", "relations.tsv", "alternatives.tsv"]
    pre_sha = {fn: sha256_file(os.path.join(in_dir, fn)) for fn in frozen_core_files}

    # Verify against in_dir/outputs.sha256 if present
    in_manifest_path = os.path.join(in_dir, "outputs.sha256")
    if os.path.exists(in_manifest_path):
        with open(in_manifest_path) as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                exp_sha, fname = line.split(None, 1)
                fname = fname.strip()
                if fname in pre_sha:
                    assert pre_sha[fname] == exp_sha, f"Pre-run frozen mismatch on {in_dir}/{fname}!"

    with open(params_path, "r") as fh:
        params = json.load(fh)
    div_tol = float(params["div_peel_tol"])
    div_comp_tol = float(params.get("div_peel_complete_tol", 10.0))
    min_ov_frac = float(params["non_erv_min_ov_frac"])

    print(f"[{species}] Loading frozen v0.8 tables from {in_dir}...", flush=True)
    el_info, chrom_order, df_mem, df_rel, nested_erv_by_host = load_v08_tables(in_dir, allowed_chroms=chroms)
    target_chroms = chrom_order if chroms is None else [ch for ch in chrom_order if ch in set(chroms)]
    chrom_rank = {ch: idx for idx, ch in enumerate(target_chroms)}

    print(f"[{species}] Loading engine ERV fragment coordinates from {erv_pkl_path}...", flush=True)
    with open(erv_pkl_path, "rb") as fh:
        erv_by_chr = pickle.load(fh)
    erv_fmap = {}
    erv_rm_rows = set()
    for ch, flist in erv_by_chr.items():
        if ch not in chrom_rank:
            continue
        for f in flist:
            erv_fmap[f["fkey"]] = f
            erv_rm_rows.add(int(f["rm_row"]))

    missing_fk = set(df_mem["fragment_key"].astype(str)) - set(erv_fmap)
    assert len(missing_fk) == 0, f"Missing {len(missing_fk)} fragment keys in {erv_pkl_path}"

    print(f"[{species}] Loading engine logged seams from {ev_tsv_path}...", flush=True)
    ev_joined = load_evidence_seams(ev_tsv_path, allowed_chroms=target_chroms)

    gaps_by_chr, host_frags_by_eid = build_host_gaps(el_info, df_mem, erv_fmap, ev_joined)
    n_gaps_total = sum(len(v) for v in gaps_by_chr.values())
    print(f"[{species}] Built {n_gaps_total:,} consecutive host gaps across {len(target_chroms)} chroms.", flush=True)

    print(f"[{species}] Streaming RepeatMasker non-ERV rows from {rm_path}...", flush=True)
    if species == "human":
        ne_engine_by_chr, ne_meta_by_chr, rm_stats = stream_non_erv_human(rm_path, target_chroms, erv_rm_rows)
        id_prefix = "RM418"
    else:
        ne_engine_by_chr, ne_meta_by_chr, rm_stats = stream_non_erv_mouse(rm_path, target_chroms, erv_rm_rows)
        id_prefix = "MM39_RMSK"
    print(f"[{species}] Streamed RM in {time.time() - t0:.1f}s: {rm_stats}", flush=True)

    fasta = IndexedFasta(fasta_path)
    all_records = []
    n_gaps_ev_matched = 0
    n_gaps_peel_called = 0
    n_disambiguated_innermost = 0
    n_excluded_rm_star_redundant = 0

    try:
        for ch in target_chroms:
            guard_resources(f"{species}:{ch}")
            gl = gaps_by_chr.get(ch, [])
            ne_list = ne_engine_by_chr.get(ch, [])
            ne_meta = ne_meta_by_chr.get(ch, [])
            if not gl or not ne_list:
                continue
            ne_starts = [x[0] for x in ne_list]

            clen = fasta.chrom_len(ch)
            chrom_seq = fasta.fetch(ch, 1, clen).upper() if clen > 0 else ""

            # Step A: collect all candidate (child_group -> host_gap) hits on this chromosome
            # Keyed by (rm_id, first_rm_row) after innermost-host disambiguation per rm_row
            cand_by_gap_rmid = []
            row_best_host = {}  # rm_row -> (host_span, gap_len, eid, gap_idx)

            for g in gl:
                gs, ge = g["gs"], g["ge"]
                eid = g["eid"]
                hs, he = g["host_start"], g["host_end"]
                max_hdiv = g["max_host_div"]
                if g["evrec"] is not None:
                    n_gaps_ev_matched += 1

                pe_spans = nested_erv_by_host.get(eid, [])
                pe_starts = [x[0] for x in pe_spans]

                # Reuse frozen engine Wave-0 peel directly!
                peel_res = engine_scoring.compute_peeled_insertions(
                    gs, ge, max_hdiv, ne_starts, ne_list,
                    pe_starts, pe_spans, params,
                    fasta=fasta, chrom=ch, te_tsd_fn=check_non_erv_tsd,
                )
                n_gaps_peel_called += 1
                erv_merged = peel_res["erv_merged"]

                # Collect qualifying non-ERV interspersed TE rows in [gs, ge]
                lo = bisect.bisect_left(ne_starts, gs - 50)
                n_ne = len(ne_list)
                gap_rows = []
                idx = lo
                while idx < n_ne:
                    rec = ne_list[idx]
                    beg, end = rec[0], rec[1]
                    if beg > ge + 50:
                        break
                    rm_row, is_interspersed, sw_score, is_star = ne_meta[idx]
                    if is_interspersed:
                        ov_s = max(beg, gs)
                        ov_e = min(end, ge)
                        if ov_e >= ov_s:
                            ov_frac = (ov_e - ov_s + 1) / max(1, end - beg + 1)
                            # Strict host containment & between the two flanking host member fragments
                            if (
                                ov_frac >= min_ov_frac
                                and beg >= hs and end <= he
                                and beg > g["left_start"] and end < g["right_end"]
                            ):
                                in_erv = False
                                for es, ee in erv_merged:
                                    if beg >= es - 10 and end <= ee + 10:
                                        in_erv = True
                                        break
                                if not in_erv:
                                    gap_rows.append((rec, rm_row, sw_score, is_star))
                    idx += 1

                if not gap_rows:
                    continue

                # Exclude RepeatMasker `*`-flagged secondary annotations whose actual row bases
                # are >= 50% covered by a higher-SW non-ERV row in the same host gap (e.g. fake
                # SVA Alu-like domain annotations sitting directly on top of an Alu element).
                rows_by_rmid = collections.defaultdict(list)
                for i_r, (rec, rm_row, sw_a, is_star) in enumerate(gap_rows):
                    if is_star and len(gap_rows) > 1:
                        beg_a, end_a = rec[0], rec[1]
                        len_a = max(1, end_a - beg_a + 1)
                        is_redundant = False
                        for j_r, (rec_b, _, sw_b, _) in enumerate(gap_rows):
                            if i_r == j_r or sw_b <= sw_a or rec_b[3] == rec[3]:
                                continue
                            ov = min(end_a, rec_b[1]) - max(beg_a, rec_b[0]) + 1
                            if ov > 0 and (ov / len_a) >= 0.50:
                                is_redundant = True
                                break
                        if is_redundant:
                            n_excluded_rm_star_redundant += 1
                            continue
                    rows_by_rmid[rec[3]].append((rec, rm_row))

                if not rows_by_rmid:
                    continue

                host_rank = (g["host_span"], ge - gs + 1, eid, g["gap_idx"])
                for rm_id, rlist in rows_by_rmid.items():
                    for _, rm_row in rlist:
                        prev = row_best_host.get(rm_row)
                        if prev is None or host_rank < prev:
                            row_best_host[rm_row] = host_rank
                    cand_by_gap_rmid.append((g, peel_res, rm_id, rlist, host_rank))

            # Step B: emit only rows owned by their innermost v0.8 host gap
            for g, peel_res, rm_id, rlist, host_rank in cand_by_gap_rmid:
                kept = [(rec, rm_row) for rec, rm_row in rlist if row_best_host.get(rm_row) == host_rank]
                if not kept:
                    n_disambiguated_innermost += 1
                    continue
                if len(kept) < len(rlist):
                    n_disambiguated_innermost += 1

                kept.sort(key=lambda x: (x[0][0], x[0][1], x[1]))
                first_rm_row = min(rm_row for _, rm_row in kept)
                child_id = f"{id_prefix}:{ch}:{first_rm_row}"
                cbeg = min(rec[0] for rec, _ in kept)
                cend = max(rec[1] for rec, _ in kept)
                n_rows = len(kept)

                # Primary class/family from longest fragment; length-weighted divergence & strand
                longest_rec = max(kept, key=lambda x: (x[0][1] - x[0][0] + 1, -x[1]))[0]
                fam_top = longest_rec[5]
                cls_full = longest_rec[6]
                rep_name = longest_rec[7]

                tot_bp = 0
                w_div = 0.0
                strand_bp = {"+": 0, "-": 0}
                for rec, _ in kept:
                    blen = max(1, rec[1] - rec[0] + 1)
                    tot_bp += blen
                    w_div += rec[4] * blen
                    strand_bp[rec[2]] = strand_bp.get(rec[2], 0) + blen
                child_div = round(w_div / max(1, tot_bp), 1)
                child_strand = "+" if strand_bp["+"] >= strand_bp["-"] else "-"

                # Exact own TSD check (7 bp for SINE/LINE/Retroposon, 4 bp for DNA/other)
                own_tsd = bool(chrom_seq) and has_exact_own_tsd(chrom_seq, cbeg, cend, fam_top)

                # Determine Wave-0 peel trigger (mirrors `scoring.compute_peeled_insertions` lines 231-241)
                max_hdiv = g["max_host_div"]
                trig_age_div = False
                trig_age_comp = False
                trig_young_sine = False
                trig_tsd_rescue = False
                for rec, _ in kept:
                    r_beg, r_end, _, _, r_div, r_ft, _, _, r_cov, r_rl, _, _ = rec
                    is_comp = (r_cov >= 0.70 or (r_ft == "LINE" and r_rl <= 150))
                    if r_div <= max_hdiv + div_tol:
                        trig_age_div = True
                    elif is_comp and r_div <= max_hdiv + div_comp_tol:
                        trig_age_comp = True
                    elif r_ft in ("SINE", "Retroposon") and r_div <= 16.0:
                        trig_young_sine = True
                    elif check_non_erv_tsd(fasta, ch, r_beg, r_end, r_ft):
                        trig_tsd_rescue = True

                is_wave0 = (trig_age_div or trig_age_comp or trig_young_sine or trig_tsd_rescue)
                peel_wave = "wave0_peel" if is_wave0 else "spanned"

                reasons = []
                m_val = g["m"]
                if m_val is not None and abs(m_val) <= 50:
                    reasons.append(f"continuous_host_cons(m={m_val})")
                if trig_age_div:
                    reasons.append("age_div")
                if trig_age_comp:
                    reasons.append("age_complete")
                if trig_young_sine:
                    reasons.append("age_young_sine")
                if trig_tsd_rescue:
                    reasons.append("tsd_rescue")
                if not is_wave0:
                    reasons.append("spanned_gap")
                if own_tsd:
                    reasons.append("own_tsd")
                evrec = g["evrec"]
                if evrec is not None and evrec["I_nonerv"] > 0:
                    reasons.append(f"ev_I_nonerv={evrec['I_nonerv']}")
                elif peel_res["I_nonerv"] > 0:
                    reasons.append(f"peel_I_nonerv={peel_res['I_nonerv']}")

                evidence_str = (
                    f"class={cls_full};family={rep_name};"
                    f"coords={ch}:{cbeg}-{cend}({child_strand});"
                    f"rm_id={rm_id};n_rows={n_rows};"
                    f"peel={peel_wave};reason={','.join(reasons)};"
                    f"div={child_div:.1f};own_tsd={own_tsd};"
                    f"seam={g['fa_key']}->{g['fb_key']}"
                )

                all_records.append({
                    "chrom": ch,
                    "chrom_rank": chrom_rank[ch],
                    "child_start": cbeg,
                    "child_end": cend,
                    "child_strand": child_strand,
                    "host_strand": g["host_strand"],
                    "element_id_a": child_id,
                    "relation": "nested_in",
                    "element_id_b": g["eid"],
                    "evidence": evidence_str,
                    "cls_full": cls_full,
                    "fam_top": fam_top,
                    "rep_name": rep_name,
                    "bucket": child_class_bucket(cls_full, species=species),
                    "peel_wave": peel_wave,
                    "own_tsd": own_tsd,
                    "child_div": child_div,
                    "max_host_div": max_hdiv,
                    "m": m_val,
                    "rm_id": rm_id,
                    "rm_rows": [rm_row for _, rm_row in kept],
                    "gap_gs": g["gs"],
                    "gap_ge": g["ge"],
                    "left_start": g["left_start"],
                    "right_end": g["right_end"],
                })
    finally:
        fasta.close()

    # Deterministic sort
    all_records.sort(key=lambda r: (r["chrom_rank"], r["child_start"], r["child_end"], r["element_id_a"], r["element_id_b"]))

    # =========================================================================
    # EXHAUSTIVE GEOMETRY & MEMBERSHIP VERIFICATION CHECKS
    # =========================================================================
    seen_child_ids = set()
    n_geom_ok = 0
    for r in all_records:
        cid = r["element_id_a"]
        hid = r["element_id_b"]
        assert cid not in seen_child_ids, f"Duplicate child ID: {cid}"
        seen_child_ids.add(cid)
        assert cid not in el_info, f"Child ID collides with v0.8 element ID: {cid}"
        assert r["relation"] == "nested_in", f"Bad relation: {r['relation']}"
        assert hid in el_info, f"Host element missing: {hid}"
        hi = el_info[hid]
        assert hi["n_fragments"] >= 2, f"Host {hid} has <2 fragments"
        assert r["chrom"] == hi["chrom"], f"Chrom mismatch: {r['chrom']} vs {hi['chrom']}"
        assert hi["start"] <= r["child_start"] <= r["child_end"] <= hi["end"], (
            f"Child {cid} [{r['child_start']},{r['child_end']}] outside host {hid} [{hi['start']},{hi['end']}]"
        )
        # Verify child lies strictly between two consecutive host member fragments & is not a host member
        hfrags = host_frags_by_eid[hid]
        host_rm_rows = {fr[3] for fr in hfrags}
        for cr in r["rm_rows"]:
            assert cr not in host_rm_rows, f"Child rm_row {cr} is a member of host {hid}!"
            assert cr not in erv_rm_rows, f"Child rm_row {cr} is in ERV universe!"
        bracketed = False
        for fa, fb in zip(hfrags[:-1], hfrags[1:]):
            gs, ge = fa[1] + 1, fb[0] - 1
            if ge >= gs and fa[0] < r["child_start"] and r["child_end"] < fb[1]:
                ov_s = max(r["child_start"], gs)
                ov_e = min(r["child_end"], ge)
                if ov_e >= ov_s and (ov_e - ov_s + 1) / max(1, r["child_end"] - r["child_start"] + 1) >= min_ov_frac:
                    bracketed = True
                    break
        assert bracketed, f"Child {cid} not bracketed by two host member fragments of {hid}!"
        n_geom_ok += 1

    print(f"[{species}] Geometry & membership checks PASS: {n_geom_ok:,}/{len(all_records):,} rows verified.", flush=True)

    # =========================================================================
    # WRITE OUTPUTS TO NEW FOLDER (NEVER MODIFY in_dir!)
    # =========================================================================
    os.makedirs(out_dir, exist_ok=True)
    rel_nonerv_path = os.path.join(out_dir, "relations_nonERV.tsv")
    rel_all_path = os.path.join(out_dir, "relations_all.tsv")

    with open(rel_nonerv_path, "w") as fh:
        fh.write("element_id_a\trelation\telement_id_b\tevidence\n")
        for r in all_records:
            fh.write(f"{r['element_id_a']}\t{r['relation']}\t{r['element_id_b']}\t{r['evidence']}\n")

    orig_rel_path = os.path.join(in_dir, "relations.tsv")
    with open(orig_rel_path, "rb") as src, open(rel_all_path, "wb") as dst:
        orig_bytes = src.read()
        if not orig_bytes.endswith(b"\n"):
            orig_bytes += b"\n"
        dst.write(orig_bytes)
        with open(rel_nonerv_path, "rb") as nsrc:
            nsrc.readline()  # skip header
            while True:
                chunk = nsrc.read(1 << 20)
                if not chunk:
                    break
                dst.write(chunk)

    # Verify prefix byte-identity of relations_all.tsv vs out_v08/relations.tsv
    n_orig_bytes = os.path.getsize(orig_rel_path)
    with open(rel_all_path, "rb") as fh:
        prefix_bytes = fh.read(n_orig_bytes)
    import hashlib
    prefix_sha = hashlib.sha256(prefix_bytes).hexdigest()
    assert prefix_sha == pre_sha["relations.tsv"], (
        f"relations_all.tsv prefix SHA mismatch: {prefix_sha} != {pre_sha['relations.tsv']}"
    )

    # Verify post-run frozen byte-identity of out_v08/*
    post_sha = {fn: sha256_file(os.path.join(in_dir, fn)) for fn in frozen_core_files}
    for fn in frozen_core_files:
        assert post_sha[fn] == pre_sha[fn], f"Frozen file {in_dir}/{fn} changed during run!"

    # =========================================================================
    # SUMMARY STATISTICS (GW + 12 held-out chroms + strand + peel + audit diff)
    # =========================================================================
    def summarize_subset(recs):
        by_bucket = collections.Counter()
        by_cls_top = collections.Counter()
        by_peel = collections.Counter()
        by_peel_bucket = collections.defaultdict(collections.Counter)
        strand_rel = collections.Counter()
        strand_by_bucket = collections.defaultdict(collections.Counter)
        tsd_total = 0
        tsd_by_bucket = collections.defaultdict(lambda: [0, 0])
        cont_cons = 0
        # Also track audit-comparable filter: strict inside [gs-1, ge+1] & div <= max_host_div + 5.0
        audit_strict_div5 = collections.Counter()
        for r in recs:
            b = r["bucket"]
            by_bucket[b] += 1
            by_cls_top[r["cls_full"]] += 1
            by_peel[r["peel_wave"]] += 1
            by_peel_bucket[b][r["peel_wave"]] += 1
            srel = "same" if r["child_strand"] == r["host_strand"] else "opposite"
            strand_rel[srel] += 1
            strand_by_bucket[b][srel] += 1
            if r["own_tsd"]:
                tsd_total += 1
                tsd_by_bucket[b][0] += 1
            tsd_by_bucket[b][1] += 1
            if r["m"] is not None and abs(r["m"]) <= 50:
                cont_cons += 1
            if r["child_div"] <= r["max_host_div"] + 5.0:
                audit_strict_div5[b] += 1

        n = len(recs)
        n_same = strand_rel["same"]
        n_opp = strand_rel["opposite"]
        return {
            "n_total": n,
            "by_class_bucket": dict(sorted(by_bucket.items())),
            "top_rm_classes": dict(by_cls_top.most_common(15)),
            "by_peel_wave": dict(by_peel),
            "by_bucket_peel_wave": {k: dict(v) for k, v in sorted(by_peel_bucket.items())},
            "strand_relative_to_host": {
                "same": n_same,
                "opposite": n_opp,
                "same_pct": round(100.0 * n_same / max(1, n), 2),
                "opposite_pct": round(100.0 * n_opp / max(1, n), 2),
                "by_bucket": {
                    k: {
                        "same": v["same"],
                        "opposite": v["opposite"],
                        "same_pct": round(100.0 * v["same"] / max(1, v["same"] + v["opposite"]), 2),
                        "opposite_pct": round(100.0 * v["opposite"] / max(1, v["same"] + v["opposite"]), 2),
                    }
                    for k, v in sorted(strand_by_bucket.items())
                },
            },
            "own_tsd": {
                "n_true": tsd_total,
                "pct": round(100.0 * tsd_total / max(1, n), 2),
                "by_bucket": {
                    k: {"n_true": v[0], "n_total": v[1], "pct": round(100.0 * v[0] / max(1, v[1]), 2)}
                    for k, v in sorted(tsd_by_bucket.items())
                },
            },
            "n_continuous_host_cons_m50": cont_cons,
            "pct_continuous_host_cons_m50": round(100.0 * cont_cons / max(1, n), 2),
            "by_bucket_div_le_host_plus_5": dict(sorted(audit_strict_div5.items())),
        }

    elapsed_s = round(time.time() - t0, 2)
    peak_rss_mib = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0, 1)

    orig_nested_erv_gw = int((df_rel["relation"] == "nested_in").sum())
    orig_nested_erv_ho = 0
    if species == "human":
        for r in df_rel[df_rel["relation"] == "nested_in"].itertuples(index=False):
            hi = el_info.get(str(r.element_id_b))
            if hi and hi["chrom"] in HELDOUT_12_CHROMS:
                orig_nested_erv_ho += 1

    summary = {
        "species": species,
        "in_dir": in_dir,
        "out_dir": out_dir,
        "n_chroms_processed": len(target_chroms),
        "n_host_gaps_total": n_gaps_total,
        "n_host_gaps_matched_evidence_tsv": n_gaps_ev_matched,
        "n_host_gaps_peel_called": n_gaps_peel_called,
        "n_disambiguated_innermost_host": n_disambiguated_innermost,
        "n_excluded_rm_star_redundant": n_excluded_rm_star_redundant,
        "rm_stats": rm_stats,
        "orig_relations_rows": int(len(df_rel)),
        "orig_nested_in_erv_gw": orig_nested_erv_gw,
        "new_relations_nonERV_rows": len(all_records),
        "relations_all_rows": int(len(df_rel)) + len(all_records),
        "genome_wide": summarize_subset(all_records),
        "checks": {
            "frozen_v08_byte_identical": True,
            "frozen_v08_sha256": post_sha,
            "relations_all_prefix_byte_identical_to_orig": True,
            "relations_all_prefix_sha256": prefix_sha,
            "geometry_and_membership_all_pass": (n_geom_ok == len(all_records)),
            "n_geometry_checked": n_geom_ok,
        },
        "elapsed_s": elapsed_s,
        "peak_rss_mib": peak_rss_mib,
    }

    if species == "human":
        ho_recs = [r for r in all_records if r["chrom"] in HELDOUT_12_CHROMS]
        summary["orig_nested_in_erv_heldout_12chr"] = orig_nested_erv_ho
        summary["heldout_12chr"] = summarize_subset(ho_recs)
        ho_b = summary["heldout_12chr"]["by_class_bucket"]
        summary["audit_comparison_heldout_12chr"] = {
            "audit_alu": 33441,
            "layer_alu": ho_b.get("Alu", 0),
            "delta_alu": ho_b.get("Alu", 0) - 33441,
            "audit_l1": 6041,
            "layer_l1": ho_b.get("L1", 0),
            "delta_l1": ho_b.get("L1", 0) - 6041,
            "layer_alu_wave0": summary["heldout_12chr"]["by_bucket_peel_wave"].get("Alu", {}).get("wave0_peel", 0),
            "layer_l1_wave0": summary["heldout_12chr"]["by_bucket_peel_wave"].get("L1", {}).get("wave0_peel", 0),
            "layer_alu_div_le_host_plus_5": summary["heldout_12chr"]["by_bucket_div_le_host_plus_5"].get("Alu", 0),
            "layer_l1_div_le_host_plus_5": summary["heldout_12chr"]["by_bucket_div_le_host_plus_5"].get("L1", 0),
        }

    summary_path = os.path.join(out_dir, "summary.json")
    with open(summary_path, "w") as fh:
        json.dump(summary, fh, indent=2)

    # Write manifest.tsv (inputs + outputs)
    def count_lines(path):
        if path.endswith((".pkl", ".fa")):
            return -1
        if path.endswith(".gz"):
            return -1
        with open(path, "rb") as fh:
            return sum(buf.count(b"\n") for buf in iter(lambda: fh.read(1 << 20), b""))

    manifest_rows = []
    input_specs = [
        ("v08_elements", os.path.join(in_dir, "elements.tsv")),
        ("v08_membership", os.path.join(in_dir, "membership.tsv")),
        ("v08_relations", os.path.join(in_dir, "relations.tsv")),
        ("v08_alternatives", os.path.join(in_dir, "alternatives.tsv")),
        ("rm_annotations", rm_path),
        ("engine_erv_fragments", erv_pkl_path),
        ("engine_evidence_seams", ev_tsv_path),
        ("frozen_params", params_path),
        ("reference_fasta_fai", fasta_path + ".fai"),
    ]
    for role, p in input_specs:
        if p and os.path.exists(p):
            manifest_rows.append({
                "kind": "input",
                "role": role,
                "path": os.path.abspath(p),
                "bytes": os.path.getsize(p),
                "lines": count_lines(p),
                "sha256": sha256_file(p),
            })

    output_specs = [
        ("relations_nonERV", rel_nonerv_path),
        ("relations_all", rel_all_path),
        ("summary_json", summary_path),
    ]
    sha_lines = []
    for role, p in output_specs:
        dg = sha256_file(p)
        manifest_rows.append({
            "kind": "output",
            "role": role,
            "path": os.path.abspath(p),
            "bytes": os.path.getsize(p),
            "lines": count_lines(p),
            "sha256": dg,
        })
        sha_lines.append(f"{dg}  {os.path.basename(p)}\n")

    manifest_path = os.path.join(out_dir, "manifest.tsv")
    pd.DataFrame(manifest_rows).to_csv(manifest_path, sep="\t", index=False)
    sha_lines.append(f"{sha256_file(manifest_path)}  manifest.tsv\n")

    out_sha_path = os.path.join(out_dir, "outputs.sha256")
    with open(out_sha_path, "w") as fh:
        fh.writelines(sha_lines)
    chk = subprocess.run(["sha256sum", "-c", "outputs.sha256"], cwd=out_dir, capture_output=True, text=True)
    if chk.returncode != 0:
        raise RuntimeError(f"sha256sum -c FAILED in {out_dir}:\n{chk.stdout}\n{chk.stderr}")

    print(
        f"[{species}] DONE in {elapsed_s:.1f}s (peak RSS {peak_rss_mib:.1f} MiB): "
        f"{len(all_records):,} non-ERV nested_in rows -> {out_dir}",
        flush=True,
    )
    return summary


def default_paths_for_species(species):
    if species == "human":
        return {
            "in_dir": os.path.join(V05_DIR, "out_v08"),
            "out_dir": os.path.join(V05_DIR, "out_v08_relations_layer"),
            "rm_path": os.path.join(ROOT_DIR, "data/GRCh38.primary_assembly.genome.fa.out"),
            "erv_pkl": os.path.join(V05_DIR, "work/erv_fragments.pkl"),
            "ev_tsv": os.path.join(V05_DIR, "out_v071/evidence.tsv"),
            "params": os.path.join(V05_DIR, "config/v071_params.json"),
            "fasta": os.path.join(ROOT_DIR, "data/GRCh38.primary_assembly.genome.fa"),
        }
    elif species == "mouse":
        return {
            "in_dir": os.path.join(V05_DIR, "out_v08_mouse_chr1_3"),
            "out_dir": os.path.join(V05_DIR, "out_v08_relations_layer_mouse_chr1_3"),
            "rm_path": os.path.join(V05_DIR, "data/mouse/rmsk.txt.gz"),
            "erv_pkl": os.path.join(V05_DIR, "data/mouse/mouse_all_erv.pkl"),
            "ev_tsv": os.path.join(V05_DIR, "out_v071_mouse/evidence.tsv"),
            "params": os.path.join(V05_DIR, "config/v071_params.json"),
            "fasta": os.path.join(V05_DIR, "data/mouse/mm39_all.fa"),
        }
    raise ValueError(f"Unknown species: {species}")


def main():
    ap = argparse.ArgumentParser(description="joinTEr v0.8 pure annotation layer: non-ERV nesting relations.")
    ap.add_argument("--species", choices=["human", "mouse", "both"], default="human")
    ap.add_argument("--in-dir", default=None, help="Frozen v0.8 input directory")
    ap.add_argument("--out-dir", default=None, help="Output directory (must not equal --in-dir)")
    ap.add_argument("--rm-path", default=None, help="RepeatMasker .out or UCSC rmsk.txt.gz path")
    ap.add_argument("--erv-pkl", default=None, help="Prepared erv_fragments.pkl path")
    ap.add_argument("--ev-tsv", default=None, help="Core v0.7.1 evidence.tsv path")
    ap.add_argument("--params", default=None, help="v0.7.1 parameters JSON path")
    ap.add_argument("--fasta", default=None, help="Reference genome FASTA path")
    ap.add_argument("--chroms", default=None, help="Comma-separated chromosome list (optional subset)")
    args = ap.parse_args()

    species_list = ["human", "mouse"] if args.species == "both" else [args.species]
    chroms_arg = [c.strip() for c in args.chroms.split(",") if c.strip()] if args.chroms else None

    for sp in species_list:
        cfg = default_paths_for_species(sp)
        single = len(species_list) == 1
        in_dir = args.in_dir if (args.in_dir and single) else cfg["in_dir"]
        out_dir = args.out_dir if (args.out_dir and single) else cfg["out_dir"]
        assert os.path.abspath(out_dir) != os.path.abspath(in_dir), "out_dir must NOT equal in_dir!"
        annotate_non_erv_relations(
            species=sp,
            in_dir=in_dir,
            out_dir=out_dir,
            rm_path=args.rm_path if (args.rm_path and single) else cfg["rm_path"],
            erv_pkl_path=args.erv_pkl if (args.erv_pkl and single) else cfg["erv_pkl"],
            ev_tsv_path=args.ev_tsv if (args.ev_tsv and single) else cfg["ev_tsv"],
            params_path=args.params if (args.params and single) else cfg["params"],
            fasta_path=args.fasta if (args.fasta and single) else cfg["fasta"],
            chroms=chroms_arg,
        )


if __name__ == "__main__":
    main()
