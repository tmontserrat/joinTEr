#!/usr/bin/env python3
"""Clean CLI runner for LINEpedia v0.9 (supports both dev14 and held-out exam chroms)."""
import sys
sys.dont_write_bytecode = True

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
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
from engine_v09 import ReconstructorV09
from projector import CommonProjector
from rules_v8 import TwinPrimingPolicy, UnknownFrameInvPolicy, V8Switches
from rules_v09 import V09Switches
from runner_v8 import (
    emit_v8_outputs, load_v7_fold_policies, read_flagged_rows,
    read_native_tips, read_non_l1_annotations,
)
from v5_engine import SUITE as V5_SUITE, V4_SUITE
from v09_guard import check_and_log, recommended_workers

V8_POLICY = json.loads((V8_BASE / "v8/v8_policy.json").read_text())
_DEV_CAL_PATH = PILOT / "v8/dev_validation/results/v8_dev_calibration.json"
V8_DEV_CAL = json.loads(_DEV_CAL_PATH.read_text()) if _DEV_CAL_PATH.is_file() else None
SCOPE = json.loads((V8_BASE / "SCOPE.json").read_text())
HELD_OUT_FOLD = {**SCOPE["chrX_blind"]["fold"], **SCOPE["post_v6_reuse"]["fold"]}


def staged_paths(chrom):
    if chrom in FOLD_OF:
        return (
            PILOT / "v4",
            PILOT / f"v5/non_l1/{chrom}.tsv",
            PILOT / f"v7/input/{chrom}.native.tsv",
            PILOT / f"v6/projection_cache/development/{chrom}.json.gz",
            FOLD_OF[chrom],
            True,
        )
    assert chrom in HELD_OUT_FOLD, f"Unknown chrom {chrom}"
    if chrom == "chrX":
        sbase = PILOT / "v7/final_evaluation/chrX_blind/staged/rm418"
        npath = PILOT / "v7/final_evaluation/chrX_blind/native/chrX.native.tsv"
    else:
        sbase = PILOT / "v6/blind_benchmark/staged/rm418"
        npath = PILOT / f"v7/final_evaluation/post_v6_reuse/native/{chrom}.native.tsv"
    return sbase, sbase / f"non_l1/{chrom}.tsv", npath, None, HELD_OUT_FOLD[chrom], False


def run_chrom_job(job):
    chrom, out_dir, v09_dict, use_fold_cal, overwrite = job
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

    engine = ReconstructorV09(
        chrom, fs, sines, genome, prefs, V4_SUITE["v4"], bp, old, flags,
        options=V5_SUITE["v5"], projector=projector, align_policy=ap, gap_policy=gp,
        annotations=annot, v6=V6_SUITE["both"], identity_policy=ip, junction_policy=jp,
        switches=CONFIGS["v7"], native=tips, native_policy=np_pol, geometry_policy=geom,
        v8_switches=v8_sw, twin_policy=tp_pol, unk_inv_policy=uk_pol,
        v09_switches=v09_sw,
    )
    t_solve = perf_counter()
    calls, parents = engine.solve()
    recon_s = perf_counter() - t_solve
    engine.verify_structural_invariants(calls, parents)

    counts, audit, n_v8, n_unk, t1_down, t4_forced = emit_v8_outputs(engine, calls, parents, pending)
    # Emit v09_evidence.tsv if any v09 rule fired
    if engine.v09_paths:
        import csv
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
            # Protect T1 strictly for v09 rules unless explicitly T1-verified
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
        v09_switches=v09_dict,
        reconstruction_seconds=round(recon_s, 3), elapsed_seconds=round(perf_counter() - t0, 3),
    )
    (pending / "run.json").write_text(json.dumps(summary, indent=2) + "\n")
    (pending / "DONE").touch()
    pending.rename(dest)
    return summary


def main():
    p = ArgumentParser()
    p.add_argument("--scope", choices=("dev14", "smoke", "exam9"), default="dev14")
    p.add_argument("--chroms", nargs="+", default=None)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--use-fold-cal", action="store_true", help="Match v8 dev_validation fold calibration (for invariance check)")
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--switches-json", type=str, default="{}")
    a = p.parse_args()

    if a.chroms:
        chroms = tuple(a.chroms)
    elif a.scope == "dev14":
        chroms = DEV
    elif a.scope == "smoke":
        chroms = ("chr21", "chr22")
    else:
        chroms = ("chrX", "chr2", "chr4", "chr6", "chr8", "chr10", "chr12", "chr14", "chr16")

    v09_dict = json.loads(a.switches_json)
    check_and_log(f"run_{a.scope}_{a.out.name}", stage="runner")
    w = min(a.workers, recommended_workers(4), len(chroms))
    jobs = [(c, str(a.out), v09_dict, a.use_fold_cal, a.overwrite) for c in chroms]
    t0 = perf_counter()
    if w == 1:
        res = [run_chrom_job(j) for j in jobs]
    else:
        with ProcessPoolExecutor(max_workers=w) as pool:
            res = list(pool.map(run_chrom_job, jobs))
    tot_el = sum(r["n_elements"] for r in res)
    tot_v09 = sum(r["v09_rescued"] for r in res)
    print(f"Done {len(res)} chroms -> {a.out} in {perf_counter()-t0:.1f}s | elems={tot_el:,} v09_paths={tot_v09:,}", flush=True)


if __name__ == "__main__":
    main()
