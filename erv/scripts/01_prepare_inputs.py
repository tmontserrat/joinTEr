#!/usr/bin/env python3
"""
Stage 0 (Agent Neon): Prepare read-only inputs, verify fragment universe,
compute SHA-256 manifest, and build compact local work indices.
"""

import collections
import gzip
import hashlib
import os
import pickle
import sys
import time
import pandas as pd

NEON_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.environ.get("JOINTER_DATA_ROOT", NEON_DIR)
WORK_DIR = os.path.join(NEON_DIR, "work")
OUT_DIR = os.path.join(NEON_DIR, "out")

ERV_CLASSES = {"LTR/ERV1", "LTR/ERVK", "LTR/ERVL", "LTR/ERVL-MaLR"}
MOBILE_TE_PREFIXES = (
    "SINE/", "LINE/", "Retroposon/", "DNA/", "DNA", "RC/",
    "LTR/Gypsy", "LTR/DIRS", "LTR/Caulimovirus", "LTR/Ngaro", "LTR/Pao", "LTR/ERV", "LTR"
)

INPUTS = [
    ("rm_out", "RepeatMasker 4.1.8 Dfam 3.9 genome .out (all repeats for peeling)",
     "line_domain_pilot/results/GRCh38.primary_assembly.genome.fa.out"),
    ("genome_fa", "GRCh38 primary assembly FASTA (TSD and LTR identity checks)",
     "data/GRCh38.primary_assembly.genome.fa"),
    ("genome_fai", "GRCh38 primary assembly FASTA index",
     "data/GRCh38.primary_assembly.genome.fa.fai"),
    ("v11_fragments", "v1.1 ERV fragment universe with stable keys (rm_row, piece)",
     "herv_annotation_update/results/p3_ids/fragments.tsv.gz"),
    ("v11_frag_table", "v1.1 fragment table v1.6 (scores, frame lengths, relabel bits)",
     "herv_annotation_update/results/p1_fragment_table/fragment_table_v1.6.tsv.gz"),
    ("v11_align_ev", "v1.1 .align confirmation evidence per fragment (local proxy for missing .align)",
     "herv_annotation_update/results/p3_evidence/fragment_align_evidence_v1.1.tsv.gz"),
    ("dfam39_models", "Dfam 3.9 ERV HMM model lengths and classes",
     "herv_annotation_update/resources/dfam39/hmm_models.tsv"),
    ("partner_list", "Internal-to-LTR partner compatibility list",
     "herv_annotation_update/results/p2_partners/partner_list_final.tsv"),
    ("internal_pair_maps", "Pairwise consensus coordinate maps among internal ERV models",
     "herv_annotation_update/results/p2_chaining/internal_pair_maps.tsv"),
    ("ltr_pair_maps", "Pairwise consensus coordinate maps among LTR ERV models",
     "herv_annotation_update/results/p2_chaining/ltr_pair_maps.tsv"),
    ("class_f_defects", "Class-F demonstrated consensus defects (structural geometry only)",
     "herv_rm_complement/results/part3/consensus_defects/defects.tsv"),
    ("x4_recurrent", "X4 recurrent-gap clusters (structural geometry only)",
     "herv_rm_complement/results/x4/all/score/recurrent_segments.tsv"),
    ("x2_calls", "X2 LTRharvest and LTR_FINDER structural calls",
     "herv_rm_complement/results/x2/score/x2_calls_scored.tsv.gz"),
    ("x1_gap_labels", "X1 nhmmer rescan gap labels",
     "herv_rm_complement/results/x1/all/x1D_gap_labels.tsv.gz"),
    ("gap_units", "Gap unit coordinates linking rm_row pairs to X1 gap_ids",
     "herv_rm_complement/results/gaps/gap_units.tsv.gz"),
]


def sha256_file(path, chunk_size=8 * 1024 * 1024):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            buf = fh.read(chunk_size)
            if not buf:
                break
            h.update(buf)
    return h.hexdigest()


def infer_part(model_name):
    if not isinstance(model_name, str) or not model_name:
        return "LTR"
    if (model_name.endswith("-int") or model_name.endswith("_I")
            or model_name.endswith("-I") or model_name.endswith("-I_MM")
            or "-int" in model_name):
        return "internal"
    return "LTR"


def build_manifest():
    rows = []
    for input_id, notes, rel_path in INPUTS:
        full_path = os.path.join(ROOT, rel_path)
        if not os.path.exists(full_path):
            raise FileNotFoundError(f"Missing required input: {full_path}")
        size = os.path.getsize(full_path)
        digest = sha256_file(full_path)
        rows.append({
            "input_id": input_id,
            "path": full_path,
            "rel_path": rel_path,
            "size_bytes": size,
            "sha256": digest,
            "notes": notes,
        })
        print(f"  [sha256] {input_id}: {digest[:16]}... ({size / 1e6:.1f} MB)", flush=True)
    os.makedirs(OUT_DIR, exist_ok=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT_DIR, "manifest.tsv"), sep="\t", index=False)
    return {r["input_id"]: r["path"] for r in rows}


def load_chrom_order(fai_path):
    chrom_len = {}
    chrom_order = []
    with open(fai_path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            chrom_order.append(parts[0])
            chrom_len[parts[0]] = int(parts[1])
    return chrom_order, chrom_len


def build_evidence_index(paths, chrom_order, chrom_len):
    # 1. Model metadata
    hm = pd.read_csv(paths["dfam39_models"], sep="\t")
    model_meta = {}
    for row in hm.itertuples(index=False):
        model_meta[row.out_name] = {
            "cons_len": int(row.hmm_len),
            "rm_class": str(row.class_) if hasattr(row, "class_") else str(getattr(row, "_4")),
            "part": infer_part(row.out_name),
        }
    # Fix pandas column name 'class' (reserved keyword -> itertuples uses _4)
    model_meta = {}
    for _, r in hm.iterrows():
        m = str(r["out_name"])
        model_meta[m] = {
            "cons_len": int(r["hmm_len"]),
            "rm_class": str(r["class"]),
            "part": infer_part(m),
        }

    # 2. Pair maps (symmetrized, grouped by (a_model, b_model))
    def load_pair_map(path):
        df = pd.read_csv(path, sep="\t")
        pm = collections.defaultdict(list)
        for _, r in df.iterrows():
            a, b = str(r["a_model"]), str(r["b_model"])
            bits = float(r["bits"])
            af, at, bf, bt = int(r["a_from"]), int(r["a_to"]), int(r["b_from"]), int(r["b_to"])
            pm[(a, b)].append((bits, af, at, bf, bt))
        # Ensure symmetry by adding reverse blocks when missing
        for (a, b), blocks in list(pm.items()):
            if (b, a) not in pm:
                pm[(b, a)] = [(bits, bf, bt, af, at) for (bits, af, at, bf, bt) in blocks]
        # Sort blocks by bits descending
        for k in pm:
            pm[k].sort(key=lambda x: -x[0])
        return dict(pm)

    internal_pair_maps = load_pair_map(paths["internal_pair_maps"])
    ltr_pair_maps = load_pair_map(paths["ltr_pair_maps"])

    # Build sibling neighbor lookup (bits >= 50) & high-bitscore hubs (>= 200 bits) for 2-hop projection
    int_siblings = collections.defaultdict(set)
    int_hubs = collections.defaultdict(list)
    for (a, b), blocks in internal_pair_maps.items():
        if blocks and blocks[0][0] >= 50.0:
            int_siblings[a].add(b)
            int_siblings[b].add(a)
        if blocks and blocks[0][0] >= 200.0:
            int_hubs[a].append((blocks[0][0], b))
    for a in int_hubs:
        int_hubs[a].sort(reverse=True)
        int_hubs[a] = [b for _, b in int_hubs[a][:8]]

    ltr_siblings = collections.defaultdict(set)
    for (a, b), blocks in ltr_pair_maps.items():
        if blocks and blocks[0][0] >= 30.0:
            ltr_siblings[a].add(b)
            ltr_siblings[b].add(a)

    # 3. Partner map (internal, ltr) -> info
    pl = pd.read_csv(paths["partner_list"], sep="\t")
    partner_map = {}
    int_to_ltrs = collections.defaultdict(set)
    ltr_to_ints = collections.defaultdict(set)
    for _, r in pl.iterrows():
        im, lm = str(r["internal"]), str(r["ltr"])
        tier = int(r["tier"])
        doc = bool(r["documented"])
        dfam = bool(r["dfam_described"])
        partner_map[(im, lm)] = {"tier": tier, "documented": doc, "dfam": dfam}
        if tier <= 2 or doc:
            int_to_ltrs[im].add(lm)
            ltr_to_ints[lm].add(im)

    # Also build sibling-partner links (internal models sharing a Tier-1/2 LTR partner)
    for lm, ims in ltr_to_ints.items():
        for a in ims:
            for b in ims:
                if a != b:
                    int_siblings[a].add(b)

    # 4. Class-F defects (STRICTLY structural fields only; ignore any catalogue/seen columns)
    df_def = pd.read_csv(paths["class_f_defects"], sep="\t")
    defects_by_model = collections.defaultdict(list)
    all_defects = []
    for _, r in df_def.iterrows():
        rec = {
            "defect_id": str(r["defect_id"]),
            "geometry": str(r["f_geometry"]),
            "frame_model": str(r["f_frame_model"]),
            "p": int(r["f_p"]),
            "q": int(r["f_q"]),
            "n_independent": int(r["n_independent_max"]),
            "rm_independent": bool(r["rm_independent"]),
            "rm_class": str(r["rm_class"]),
            "families": [x.strip() for x in str(r["families"]).split(";") if x.strip()],
        }
        all_defects.append(rec)
        defects_by_model[rec["frame_model"]].append(rec)
        for fam in rec["families"]:
            if fam != rec["frame_model"]:
                defects_by_model[fam].append(rec)

    # 5. X4 recurrent-gap clusters (structural geometry only)
    df_x4 = pd.read_csv(paths["x4_recurrent"], sep="\t")
    x4_by_pair = collections.defaultdict(list)
    for _, r in df_x4.iterrows():
        if not bool(r["recurrent"]):
            continue
        rec = {
            "cluster": str(r["cluster"]),
            "model_up": str(r["model_up"]),
            "model_dn": str(r["model_dn"]),
            "n_elements_distinct": int(r["n_elements_distinct"]),
            "anchor_up": float(r["anchor_up_median"]),
            "anchor_dn": float(r["anchor_dn_median"]),
            "gap_len": float(r["gap_len_median"]),
            "parts": str(r["parts"]),
        }
        x4_by_pair[(rec["model_up"], rec["model_dn"])].append(rec)

    # 6. X1 nhmmer gap labels linked to (rm_row_up, rm_row_dn)
    df_gu = pd.read_csv(
        paths["gap_units"], sep="\t",
        usecols=["gap_id", "rm_row_up", "rm_row_dn", "length"],
        low_memory=False
    )
    df_x1 = pd.read_csv(
        paths["x1_gap_labels"], sep="\t",
        usecols=["gap_id", "sense_bp_own_or_partner", "labelled", "best_model", "best_family"],
        low_memory=False
    )
    df_gx = df_gu.merge(df_x1, on="gap_id", how="inner")
    x1_by_pair = {}
    for _, r in df_gx.iterrows():
        key = (int(r["rm_row_up"]), int(r["rm_row_dn"]))
        bp_own = int(r["sense_bp_own_or_partner"])
        if key not in x1_by_pair or bp_own > x1_by_pair[key]["sense_bp_own_or_partner"]:
            x1_by_pair[key] = {
                "gap_id": str(r["gap_id"]),
                "gap_len": int(r["length"]),
                "sense_bp_own_or_partner": bp_own,
                "labelled": bool(r["labelled"]),
                "best_model": str(r["best_model"]) if pd.notna(r["best_model"]) else "",
                "best_family": str(r["best_family"]) if pd.notna(r["best_family"]) else "",
            }

    # 7. X2 structural calls indexed by chrom (convert 0-based start -> 1-based inclusive!)
    df_x2 = pd.read_csv(
        paths["x2_calls"], sep="\t",
        usecols=[
            "x2_id", "caller", "setting", "chrom", "start", "end",
            "ltr5_start", "ltr5_end", "ltr3_start", "ltr3_end",
            "similarity", "strand", "tsd5_exact", "tsd_label", "finder_agrees_with_primary"
        ],
        low_memory=False
    )
    x2_by_chrom = collections.defaultdict(list)
    for _, r in df_x2.iterrows():
        # Keep primary LTRharvest (similar70/similar85) and LTR_FINDER (M0.70)
        setting = str(r["setting"])
        if setting not in ("similar70", "similar85", "M0.70"):
            continue
        x2_by_chrom[str(r["chrom"])].append({
            "x2_id": str(r["x2_id"]),
            "caller": str(r["caller"]),
            "setting": setting,
            "start": int(r["start"]) + 1,
            "end": int(r["end"]),
            "ltr5_start": int(r["ltr5_start"]) + 1,
            "ltr5_end": int(r["ltr5_end"]),
            "ltr3_start": int(r["ltr3_start"]) + 1,
            "ltr3_end": int(r["ltr3_end"]),
            "similarity": float(r["similarity"]) if pd.notna(r["similarity"]) else 0.0,
            "strand": str(r["strand"]) if pd.notna(r["strand"]) else ".",
            "tsd5_exact": bool(r["tsd5_exact"]) if pd.notna(r["tsd5_exact"]) else False,
            "tsd_label": str(r["tsd_label"]) if pd.notna(r["tsd_label"]) else "",
            "finder_agrees": bool(r["finder_agrees_with_primary"]) if pd.notna(r["finder_agrees_with_primary"]) else False,
        })
    for c in x2_by_chrom:
        x2_by_chrom[c].sort(key=lambda x: (x["start"], x["end"]))

    return {
        "chrom_order": chrom_order,
        "chrom_len": chrom_len,
        "model_meta": model_meta,
        "internal_pair_maps": internal_pair_maps,
        "ltr_pair_maps": ltr_pair_maps,
        "int_siblings": {k: sorted(v) for k, v in int_siblings.items()},
        "int_hubs": dict(int_hubs),
        "ltr_siblings": {k: sorted(v) for k, v in ltr_siblings.items()},
        "partner_map": partner_map,
        "int_to_ltrs": {k: sorted(v) for k, v in int_to_ltrs.items()},
        "ltr_to_ints": {k: sorted(v) for k, v in ltr_to_ints.items()},
        "defects_by_model": dict(defects_by_model),
        "all_defects": all_defects,
        "x4_by_pair": dict(x4_by_pair),
        "x1_by_pair": x1_by_pair,
        "x2_by_chrom": dict(x2_by_chrom),
    }


def build_erv_fragments(paths, model_meta):
    print("  Loading v1.1 fragments + fragment_table_v1.6 + align_evidence...", flush=True)
    f11 = pd.read_csv(
        paths["v11_fragments"], sep="\t",
        usecols=[
            "rm_row", "piece", "element_hv_id", "chrom", "start", "end", "strand",
            "rm_name", "rm_class", "rm_id", "div", "rep_start", "rep_end", "rep_left",
            "part", "frame_model", "frame_cons_start", "frame_cons_end",
            "subfamily", "ambiguous_model", "unexplained_frame",
            "competition_relabel", "relabel_host_bits", "relabel_own_bits",
            "relabel_orig_frame_model", "relabel_orig_part", "relabel_orig_strand"
        ],
        low_memory=False
    )
    ft = pd.read_csv(
        paths["v11_frag_table"], sep="\t",
        usecols=["rm_row", "piece", "sw_score", "del", "ins", "frame_model_len", "frame_status"],
        low_memory=False
    )
    ae = pd.read_csv(
        paths["v11_align_ev"], sep="\t",
        usecols=["rm_row", "piece", "align_donor_model", "align_donor_status",
                 "align_donor_eq_frame", "align_compatible_models", "align_frame_in_sources"],
        low_memory=False
    )
    df = f11.merge(ft, on=["rm_row", "piece"], how="left").merge(ae, on=["rm_row", "piece"], how="left")
    assert len(df) == len(f11), f"Row count mismatch after merge: {len(df)} vs {len(f11)}"

    erv_by_chrom = collections.defaultdict(list)
    erv_rm_rows = set()
    n_non_erv = 0
    n_fallback_frame = 0

    for r in df.itertuples(index=False):
        rm_row = int(r.rm_row)
        piece = int(r.piece)
        erv_rm_rows.add(rm_row)
        fkey = f"rm:{rm_row}.{piece}"
        rm_class = str(r.rm_class)
        is_non_erv = rm_class not in ERV_CLASSES
        if is_non_erv:
            n_non_erv += 1

        # Determine working frame model and consensus coords
        fmodel = str(r.frame_model) if pd.notna(r.frame_model) and str(r.frame_model) != "" else ""
        frame_fallback = False
        if not fmodel:
            # Fallback to align_donor_model, then subfamily, then rm_name
            cand = ""
            if pd.notna(r.align_donor_model) and str(r.align_donor_model) in model_meta:
                cand = str(r.align_donor_model)
            elif pd.notna(r.subfamily) and str(r.subfamily) in model_meta:
                cand = str(r.subfamily)
            elif str(r.rm_name) in model_meta:
                cand = str(r.rm_name)
            else:
                cand = str(r.rm_name)
            fmodel = cand
            frame_fallback = True
            n_fallback_frame += 1

        if pd.notna(r.frame_model_len) and float(r.frame_model_len) > 0:
            flen = int(float(r.frame_model_len))
        elif fmodel in model_meta:
            flen = model_meta[fmodel]["cons_len"]
        else:
            flen = int(r.rep_end) + int(r.rep_left)

        if pd.notna(r.frame_cons_start) and pd.notna(r.frame_cons_end):
            cs = int(float(r.frame_cons_start))
            ce = int(float(r.frame_cons_end))
        else:
            cs = int(r.rep_start)
            ce = int(r.rep_end)

        part = str(r.part) if pd.notna(r.part) and str(r.part) in ("LTR", "internal") else infer_part(fmodel)
        # Effective ERV class (for competition-relabelled non-ERV rows, infer from host frame_model)
        eff_class = rm_class
        if is_non_erv and fmodel in model_meta:
            eff_class = model_meta[fmodel]["rm_class"]

        compat_models = []
        if pd.notna(r.align_compatible_models) and str(r.align_compatible_models):
            compat_models = [x.strip() for x in str(r.align_compatible_models).split(",") if x.strip()]

        rec = {
            "fkey": fkey,
            "rm_row": rm_row,
            "piece": piece,
            "chrom": str(r.chrom),
            "start": int(r.start) + 1,  # 1-based inclusive!
            "end": int(r.end),          # 1-based inclusive!
            "strand": str(r.strand),
            "rm_name": str(r.rm_name),
            "rm_class": rm_class,
            "eff_class": eff_class,
            "is_non_erv": is_non_erv,
            "rm_id": int(r.rm_id),
            "div": float(r.div),
            "sw_score": int(r.sw_score) if pd.notna(r.sw_score) else 0,
            "part": part,
            "frame_model": fmodel,
            "frame_model_len": flen,
            "cons_start": cs,
            "cons_end": ce,
            "subfamily": str(r.subfamily) if pd.notna(r.subfamily) else fmodel,
            "ambiguous_model": bool(r.ambiguous_model) if pd.notna(r.ambiguous_model) else False,
            "unexplained_frame": bool(r.unexplained_frame) if pd.notna(r.unexplained_frame) else False,
            "frame_fallback": frame_fallback,
            "competition_relabel": bool(r.competition_relabel) if pd.notna(r.competition_relabel) else False,
            "relabel_host_bits": float(r.relabel_host_bits) if pd.notna(r.relabel_host_bits) else 0.0,
            "relabel_own_bits": float(r.relabel_own_bits) if pd.notna(r.relabel_own_bits) else 0.0,
            "align_donor_model": str(r.align_donor_model) if pd.notna(r.align_donor_model) else "",
            "align_donor_eq_frame": (bool(r.align_donor_eq_frame) if pd.notna(r.align_donor_eq_frame) else None),
            "align_compatible_models": compat_models,
            "v11_element_id": str(r.element_hv_id) if pd.notna(r.element_hv_id) else "",
        }
        erv_by_chrom[rec["chrom"]].append(rec)

    for c in erv_by_chrom:
        erv_by_chrom[c].sort(key=lambda x: (x["start"], x["end"], x["rm_row"]))

    print(f"  Built ERV universe: {len(df)} fragments ({len(df) - n_non_erv} ERV-class, {n_non_erv} competition non-ERV, {n_fallback_frame} frame fallbacks)", flush=True)
    return dict(erv_by_chrom), erv_rm_rows


def build_non_erv_insertions(out_path, erv_rm_rows):
    """
    Parse all non-ERV rows from RepeatMasker .out (excluding the 700,897 ERV-universe rows).
    Store compact tuples per chromosome for Wave-0 peeling:
      (start, end, strand, rm_id, div, fam_top, fam_full, rep_name, cons_cov, rep_left, is_mobile, is_polya)
    All coordinates are 1-based inclusive (native .out coordinates).
    """
    print("  Parsing non-ERV RepeatMasker .out rows for Wave-0 peeling...", flush=True)
    non_erv_by_chrom = collections.defaultdict(list)
    n_total = 0
    n_erv_out = 0
    n_kept = 0

    with open(out_path, "r") as fh:
        for _ in range(3):
            fh.readline()
        for rm_row, line in enumerate(fh, start=1):
            parts = line.split()
            if len(parts) < 15:
                continue
            n_total += 1
            cls = parts[10]
            if cls in ERV_CLASSES:
                n_erv_out += 1
            if rm_row in erv_rm_rows:
                continue

            fam_top = cls.split("/")[0]
            rep_name = parts[9]
            is_mobile = (
                fam_top in ("SINE", "LINE", "Retroposon", "DNA", "RC")
                or cls.startswith("LTR/")
            )
            beg = int(parts[5])
            end = int(parts[6])
            is_simple = (
                fam_top in ("Simple_repeat", "Low_complexity")
                and (end - beg + 1) <= 1500
            )
            if not (is_mobile or is_simple):
                continue

            chrom = parts[4]
            strand = "-" if parts[8] == "C" else "+"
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

            non_erv_by_chrom[chrom].append(
                (beg, end, strand, rm_id, div, fam_top, cls, rep_name, cons_cov, rl, is_mobile, is_simple)
            )
            n_kept += 1

    # Verify exact ERV-class count in .out matches v1.1 universe
    assert n_erv_out == 700834, f"Unexpected ERV-class row count in .out: {n_erv_out}"
    for c in non_erv_by_chrom:
        non_erv_by_chrom[c].sort(key=lambda x: (x[0], x[1]))

    print(f"  Parsed {n_total} .out rows ({n_erv_out} ERV-class, {n_kept} non-ERV mobile/polyA rows kept for peeling)", flush=True)
    return dict(non_erv_by_chrom)


def main():
    t0 = time.time()
    os.makedirs(WORK_DIR, exist_ok=True)
    os.makedirs(OUT_DIR, exist_ok=True)

    print("[Stage 0] Building manifest with SHA-256 checksums...", flush=True)
    paths = build_manifest()

    print("[Stage 0] Building knowledge & evidence indices...", flush=True)
    chrom_order, chrom_len = load_chrom_order(paths["genome_fai"])
    ev_index = build_evidence_index(paths, chrom_order, chrom_len)
    with open(os.path.join(WORK_DIR, "evidence_index.pkl"), "wb") as fh:
        pickle.dump(ev_index, fh, protocol=pickle.HIGHEST_PROTOCOL)

    print("[Stage 0] Building ERV fragment universe...", flush=True)
    erv_by_chrom, erv_rm_rows = build_erv_fragments(paths, ev_index["model_meta"])
    with open(os.path.join(WORK_DIR, "erv_fragments.pkl"), "wb") as fh:
        pickle.dump(erv_by_chrom, fh, protocol=pickle.HIGHEST_PROTOCOL)

    print("[Stage 0] Building non-ERV insertion index...", flush=True)
    non_erv_by_chrom = build_non_erv_insertions(paths["rm_out"], erv_rm_rows)
    with open(os.path.join(WORK_DIR, "non_erv_insertions.pkl"), "wb") as fh:
        pickle.dump(non_erv_by_chrom, fh, protocol=pickle.HIGHEST_PROTOCOL)

    dt = time.time() - t0
    print(f"[Stage 0] Done in {dt:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
