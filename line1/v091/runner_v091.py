#!/usr/bin/env python3
"""Clean CLI runner for LINEpedia v0.9.1 (supports dev14, smoke, exam9, and genome-wide)."""
import sys
sys.dont_write_bytecode = True

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import os
from pathlib import Path
import shutil
from time import perf_counter

SRC_DIR = Path(__file__).resolve().parent
V8_BASE = SRC_DIR.parent
PILOT = Path(os.environ.get("JOINTER_LINE1_PILOT", os.environ.get("JOINTER_DATA_ROOT", str(V8_BASE.parent))))

for p in (str(SRC_DIR), str(V8_BASE / "v8"), str(V8_BASE / "v7"),
          str(V8_BASE / "v6/blind_benchmark"), str(V8_BASE / "v6"),
          str(V8_BASE / "v5"), str(V8_BASE / "v4"), str(V8_BASE)):
    if p not in sys.path:
        sys.path.insert(0, p)

import reconstruct as v3
from settings import DEV, FOLD_OF
from calibrate_v5 import thresholds
from engine import Aligner
from engine_v6 import SUITE as V6_SUITE
from engine_v7 import CONFIGS
from engine_v091 import ReconstructorV091
from genome_priors import DEFAULT_PRIORS, GenomePriors
from projector import CommonProjector
from rules_v8 import TwinPrimingPolicy, UnknownFrameInvPolicy, V8Switches
from rules_v09 import V09Switches
from rules_v091 import V091Switches, V091_FULL_SWITCHES, V09_FULL_SWITCHES
from runner_v8 import (
    emit_v8_outputs, load_v7_fold_policies, read_flagged_rows,
    read_native_tips, read_non_l1_annotations,
)
from runner_v09 import V8_POLICY, V8_DEV_CAL, staged_paths
from v5_engine import SUITE as V5_SUITE, V4_SUITE
from v09_guard import check_and_log, recommended_workers

EXAM9 = ("chrX", "chr2", "chr4", "chr6", "chr8", "chr10", "chr12", "chr14", "chr16")
ALL23 = tuple(DEV) + EXAM9


def estimate_scope_priors(chroms, source="scope"):
    """Estimate GenomePriors from all unlabeled RepeatMasker L1 fragments in chroms."""
    all_frags = []
    for ch in chroms:
        sbase = staged_paths(ch)[0]
        v3.HERE = sbase
        fs, _ = v3.read_set(ch)
        all_frags.extend(fs)
    return GenomePriors.from_fragments(all_frags, source=source)


def run_chrom_job(job):
    chrom, out_dir, v09_dict, v091_dict, priors_dict, use_fold_cal, overwrite = job
    dest = Path(out_dir) / chrom
    if (dest / "DONE").is_file() and not overwrite:
        return json.loads((dest / "run.json").read_text())
    dest.parent.mkdir(parents=True, exist_ok=True)
    pending = dest.with_name(dest.name + ".running")
    if pending.exists():
        shutil.rmtree(pending)
    if dest.exists() and overwrite:
        shutil.rmtree(dest)
    pending.mkdir(parents=True, exist_ok=True)

    t0 = perf_counter()
    sbase, nonl1_path, native_path, cache_path, fold, is_dev = staged_paths(chrom)
    prefs, boundary = thresholds()
    bp = boundary[fold]
    ap, gp, ip, jp, np_pol, geom = load_v7_fold_policies(fold)

    if use_fold_cal and is_dev and V8_DEV_CAL is not None:
        cal = V8_DEV_CAL["folds"][fold]
        tp_pol = TwinPrimingPolicy(**cal["twin_priming"])
        uk_pol = UnknownFrameInvPolicy(**cal["unk_inv"])
    else:
        tp_pol = TwinPrimingPolicy(**V8_POLICY["twin_priming"])
        uk_pol = UnknownFrameInvPolicy(**V8_POLICY["unk_inv"])

    v8_sw = V8Switches(**V8_POLICY["default_switches"])
    v09_sw = V09Switches(**v09_dict)
    v091_sw = V091Switches(**v091_dict)
    priors = GenomePriors(**priors_dict) if priors_dict else None

    v3.HERE = sbase
    fs, sines = v3.read_set(chrom)
    assert all(not f.rm_id for f in fs), "RM ID firewall violation!"
    flags = read_flagged_rows(sbase / "input" / f"{chrom}.line.tsv")
    annot = read_non_l1_annotations(nonl1_path)
    tips = read_native_tips(native_path)

    genome = v3.IndexedFasta(v3.FASTA)
    old = Aligner(True)
    if cache_path is not None and cache_path.is_file():
        projector = CommonProjector()
        projector.load(cache_path)
    else:
        projector = CommonProjector(Aligner(False))

    engine = ReconstructorV091(
        chrom, fs, sines, genome, prefs, V4_SUITE["v4"], bp, old, flags,
        options=V5_SUITE["v5"], projector=projector, align_policy=ap, gap_policy=gp,
        annotations=annot, v6=V6_SUITE["both"], identity_policy=ip, junction_policy=jp,
        switches=CONFIGS["v7"], native=tips, native_policy=np_pol, geometry_policy=geom,
        v8_switches=v8_sw, twin_policy=tp_pol, unk_inv_policy=uk_pol,
        v09_switches=v09_sw, v091_switches=v091_sw, priors=priors,
    )
    t_solve = perf_counter()
    calls, parents = engine.solve()
    recon_s = perf_counter() - t_solve
    engine.verify_structural_invariants(calls, parents)

    counts, audit, n_v8, n_unk, t1_down, t4_forced = emit_v8_outputs(engine, calls, parents, pending)
    # Emit v09_evidence.tsv (covering both v0.9 & v0.9.1 rules) and protect T1 identically to v0.9
    if engine.v09_paths:
        v09_rows = []
        v09_ids = set()
        for c in calls:
            key = (c.members, c.edges, c.strand)
            rl = engine.v09_paths.get(key)
            if rl:
                eid = f"LP1:{chrom}:{fs[c.members[0]].row}"
                v09_ids.add(eid)
                v09_rows.append(dict(
                    id=eid, chrom=chrom, rule=rl, strand=c.strand,
                    n_fragments=len(c.members),
                    rows=",".join(str(fs[m].row) for m in c.members),
                    score=round(c.score, 4),
                ))
        if v09_rows:
            with (pending / "v09_evidence.tsv").open("w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(v09_rows[0].keys()), delimiter="\t", lineterminator="\n")
                w.writeheader()
                w.writerows(v09_rows)
            el_path = pending / "elements.tsv"
            with el_path.open() as f:
                el_rows = list(csv.DictReader(f, delimiter="\t"))
            changed = False
            for r in el_rows:
                if r["id"] in v09_ids and r["tier"] == "T1":
                    r["tier"] = "T3"
                    changed = True
            if changed:
                with el_path.open("w", newline="") as f:
                    w = csv.DictWriter(f, fieldnames=list(el_rows[0].keys()), delimiter="\t", lineterminator="\n")
                    w.writeheader()
                    w.writerows(el_rows)

    summary = dict(
        chrom=chrom, fold=fold, n_rows=len(fs), n_elements=len(calls),
        v8_rescued=n_v8, unk_inv_rescued=n_unk, v09_rescued=len(engine.v09_paths),
        v091_rescued=len(engine.v091_paths),
        v09_switches=v09_dict, v091_switches=v091_dict,
        priors=engine.priors.to_dict(),
        reconstruction_seconds=round(recon_s, 3), elapsed_seconds=round(perf_counter() - t0, 3),
    )
    (pending / "run.json").write_text(json.dumps(summary, indent=2) + "\n")
    (pending / "DONE").touch()
    pending.rename(dest)
    return summary


def main():
    p = ArgumentParser()
    p.add_argument("--scope", choices=("dev14", "smoke", "exam9", "all23"), default="dev14")
    p.add_argument("--chroms", nargs="+", default=None)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--use-fold-cal", action="store_true")
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--v09-switches-json", type=str, default=None,
                   help="JSON override for v0.9 switches (default: all v0.9 switches ON)")
    p.add_argument("--v091-switches-json", type=str, default=None,
                   help="JSON override for v0.9.1 switches (default: all v0.9.1 switches ON; pass '{}' for exact v0.9)")
    p.add_argument("--priors-mode", choices=("per_chrom", "per_scope", "default"), default="per_scope")
    a = p.parse_args()

    if a.chroms:
        chroms = tuple(a.chroms)
    elif a.scope == "dev14":
        chroms = DEV
    elif a.scope == "smoke":
        chroms = ("chr21", "chr22")
    elif a.scope == "exam9":
        chroms = EXAM9
    else:
        chroms = ALL23

    v09_dict = (
        json.loads(a.v09_switches_json)
        if a.v09_switches_json is not None
        else vars(V09_FULL_SWITCHES).copy()
    )
    v091_dict = (
        json.loads(a.v091_switches_json)
        if a.v091_switches_json is not None
        else vars(V091_FULL_SWITCHES).copy()
    )
    priors_dict = None
    if v091_dict.get("genome_learned_priors", False):
        if a.priors_mode == "per_scope":
            priors_dict = estimate_scope_priors(chroms, source=f"scope:{a.scope}").to_dict()
        elif a.priors_mode == "default":
            priors_dict = DEFAULT_PRIORS.to_dict()

    check_and_log(f"run_{a.scope}_{a.out.name}", stage="runner")
    w = min(a.workers, recommended_workers(2), len(chroms))
    jobs = [(c, str(a.out), v09_dict, v091_dict, priors_dict, a.use_fold_cal, a.overwrite) for c in chroms]
    t0 = perf_counter()
    if w == 1:
        res = [run_chrom_job(j) for j in jobs]
    else:
        with ProcessPoolExecutor(max_workers=w) as pool:
            res = list(pool.map(run_chrom_job, jobs))
    tot_el = sum(r["n_elements"] for r in res)
    tot_v09 = sum(r["v09_rescued"] for r in res)
    tot_v091 = sum(r["v091_rescued"] for r in res)
    print(
        f"Done {len(res)} chroms -> {a.out} in {perf_counter()-t0:.1f}s | "
        f"elems={tot_el:,} v09_paths={tot_v09:,} v091_paths={tot_v091:,}",
        flush=True,
    )


if __name__ == "__main__":
    main()
