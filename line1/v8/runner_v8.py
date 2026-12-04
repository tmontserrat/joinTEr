"""Clean, frozen, CLI-switch-gated LINEpedia v8 runner and output emitter."""
from argparse import ArgumentParser
import csv
from dataclasses import asdict
import json
from pathlib import Path
from time import perf_counter
import sys

V8_DIR = Path(__file__).resolve().parent
FROZEN = V8_DIR.parent
for p in (V8_DIR, FROZEN / "v7", FROZEN / "v6", FROZEN / "v5", FROZEN / "v4", FROZEN):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import reconstruct as v3
from engine import Aligner
from engine_v6 import SUITE as V6_SUITE, IdentityPolicy, JunctionPolicy
from engine_v7 import CONFIGS, GeometryPolicy, NativePolicy, NativeTips
from engine_v8 import Reconstructor
from projector import AlignmentPolicy, CommonProjector
from rules_v8 import TwinPrimingPolicy, UnknownFrameInvPolicy, V8Switches
from run_shard import emit_calls
from v5_engine import Annotations, GapPolicy, Repeat, SUITE as V5_SUITE, V4_SUITE
from calibrate_v5 import thresholds
from failure_funnel import read_tsv, write_tsv


def load_v7_fold_policies(fold):
    p = json.loads((FROZEN / "v6/calibration.json").read_text())
    q = json.loads((FROZEN / "v7/v7_calibration.json").read_text())[fold]
    return (
        AlignmentPolicy(**p["evaluation_folds"][fold]["alignment_policy"]),
        GapPolicy(**p["evaluation_folds"][fold]["gap_policy"]),
        IdentityPolicy(**p["v6_evaluation_folds"][fold]["identity"]),
        JunctionPolicy(**p["v6_evaluation_folds"][fold]["junction"]),
        NativePolicy(**q["native"]),
        GeometryPolicy(**q["geometry"]),
    )


def apply_v8_tier_guards(folder, v8_ids, unk_inv_ids, unk_alts):
    """Protect v7 T1 strictly (all v8 rescues <= T3) and force Switch 6 (unk_inv) to T4 with split alt."""
    el_path = folder / "elements.tsv"
    rows = list(read_tsv(el_path))
    t1_down = t4_forced = 0
    for r in rows:
        eid = r["id"]
        if eid in unk_inv_ids:
            if r["tier"] != "T4":
                r["tier"] = "T4"
                t4_forced += 1
        elif eid in v8_ids and r["tier"] == "T1":
            r["tier"] = "T3"
            t1_down += 1
    if t1_down or t4_forced:
        write_tsv(el_path, rows)

    if unk_alts:
        alt_path = folder / "alternatives.tsv"
        existing = list(read_tsv(alt_path))
        present = {r["id"] for r in existing}
        added = False
        for eid, alt_row in unk_alts.items():
            if eid not in present:
                existing.append(alt_row)
                added = True
        if added:
            write_tsv(alt_path, existing)
    return t1_down, t4_forced


def emit_v8_outputs(engine, calls, parents, folder):
    """Emit standard LINEpedia TSVs plus v8_evidence.tsv and enforce T1/T4 tier guards."""
    fs = engine.fragments
    chrom = engine.chrom
    counts, audit = emit_calls(engine, calls, parents, folder)

    v8_rows = []
    v8_ids = set()
    unk_ids = set()
    unk_alts = {}
    for c in calls:
        key = (c.members, c.edges, c.strand)
        rule = engine.v8_paths.get(key)
        if not rule:
            continue
        eid = f"LP1:{chrom}:{fs[c.members[0]].row}"
        v8_ids.add(eid)
        v8_rows.append(dict(
            id=eid, chrom=chrom, rule=rule, strand=c.strand,
            n_fragments=len(c.members),
            rows=",".join(str(fs[m].row) for m in c.members),
            score=round(c.score, 4),
        ))
        if key in engine.unk_inv_paths:
            unk_ids.add(eid)
            alt_groups, margin = engine.alternative(c)
            unk_alts[eid] = dict(
                id=eid, chrom=chrom, margin=round(margin, 4),
                members=",".join(str(fs[m].row) for m in c.members),
                alternative_members=";".join(",".join(map(str, g)) for g in alt_groups),
            )
    if v8_rows:
        write_tsv(folder / "v8_evidence.tsv", v8_rows)
    t1_down, t4_forced = apply_v8_tier_guards(folder, v8_ids, unk_ids, unk_alts)
    assert sum(len(c.members) for c in calls) == len(fs)
    return counts, audit, len(v8_ids), len(unk_ids), t1_down, t4_forced


def read_non_l1_annotations(path):
    if not path.is_file():
        return Annotations()
    with path.open() as handle:
        return Annotations(
            Repeat(int(a), int(b), kind, source)
            for a, b, kind, source in (line.rstrip("\n").split("\t") for line in handle)
        )


def read_native_tips(path):
    if path is None or not path.is_file():
        return {}
    return {
        int(r["row"]): NativeTips(
            int(r["source_c_start"]), int(r["source_c_end"]),
            frozenset(r["source_models"].split(",")), r["exact_source"] == "1",
        )
        for r in read_tsv(path)
    }


def read_flagged_rows(line_tsv_path):
    return {
        int(r["rm_row"]) for r in read_tsv(line_tsv_path)
        if r["overlap_flag"] == "*" and int(r["length"]) <= 250
    }


def switches_from_args(args):
    return V8Switches(
        tsd_mismatch_inversion=args.enable_tsd_mismatch_inversion,
        twin_priming_geometry=args.enable_twin_priming_geometry,
        utr3_tip_rescue=args.enable_3prime_utr_tip_rescue,
        tsd_colinear_rescue=args.enable_tsd_colinear_rescue,
        near3_inversion=args.enable_near3_inversion,
        anchored_unknown_frame_inversion=args.enable_anchored_unknown_frame_inversion,
    )


def add_v8_switch_args(parser):
    parser.add_argument("--enable-tsd-mismatch-inversion", action="store_true")
    parser.add_argument("--enable-twin-priming-geometry", action="store_true")
    parser.add_argument("--enable-3prime-utr-tip-rescue", action="store_true")
    parser.add_argument("--enable-tsd-colinear-rescue", action="store_true")
    parser.add_argument("--enable-near3-inversion", action="store_true")
    parser.add_argument("--enable-anchored-unknown-frame-inversion", action="store_true")
