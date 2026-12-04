#!/usr/bin/env python3
"""Frozen LINEpedia v8 reconstruction entry point for out-of-sample chromosomes."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
import shutil
from time import perf_counter, sleep
import sys

V8_DIR = Path(__file__).resolve().parent
FROZEN = V8_DIR.parent
V8_ROOT = FROZEN.parent
PILOT = V8_ROOT.parent
V7_FINAL = PILOT / "v7/final_evaluation"
V6_BLIND = PILOT / "v6/blind_benchmark"

for p in (V8_DIR, FROZEN / "v7", FROZEN / "v6/blind_benchmark", FROZEN / "v6",
          FROZEN / "v5", FROZEN / "v4", FROZEN):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import reconstruct as v3
from calibrate_v5 import thresholds
from engine import Aligner
from engine_v6 import SUITE as V6_SUITE
from engine_v7 import CONFIGS
from engine_v8 import Reconstructor
from projector import CommonProjector
from rules_v8 import TwinPrimingPolicy, UnknownFrameInvPolicy, V8Switches
from runner_v8 import (
    add_v8_switch_args, emit_v8_outputs, load_v7_fold_policies,
    read_flagged_rows, read_native_tips, read_non_l1_annotations, switches_from_args,
)
from v5_engine import SUITE as V5_SUITE, V4_SUITE
import blind_common as bc
from reconstruct_once import release_library

SCOPE = json.loads((FROZEN / "SCOPE.json").read_text())
POLICY = json.loads((V8_DIR / "v8_policy.json").read_text())

HELD_OUT_FOLD = {
    **SCOPE["chrX_blind"]["fold"],
    **SCOPE["post_v6_reuse"]["fold"],
}


def watchdog_wait(threads=4):
    for _ in range(60):
        load1 = os.getloadavg()[0]
        avail_gib = 0.0
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemAvailable:"):
                    avail_gib = int(line.split()[1]) / (1024 * 1024)
                    break
        if load1 + threads <= 12.0 and avail_gib >= 8.0:
            return
        sleep(2.0)


def staged_base(chrom, release):
    """Read-only path to archived staged inputs (RM IDs strictly stripped by v3.read_set)."""
    if chrom == "chrX":
        return V7_FINAL / "chrX_blind/staged" / release
    return V6_BLIND / "staged" / release


def native_path_for(chrom, release, disable_native):
    if disable_native or release != "rm418":
        return None
    if chrom == "chrX":
        return V7_FINAL / "chrX_blind/native/chrX.native.tsv"
    return V7_FINAL / "post_v6_reuse/native" / f"{chrom}.native.tsv"


def run_one(job):
    chrom, release, disable_native, switches, out_dir = job
    assert chrom in HELD_OUT_FOLD, f"Unexpected chromosome: {chrom}"
    dest = Path(out_dir) / chrom
    if (dest / "DONE").is_file():
        return json.loads((dest / "run.json").read_text())
    dest.parent.mkdir(parents=True, exist_ok=True)
    pending = dest.with_name(dest.name + ".running")
    if pending.exists():
        shutil.rmtree(pending)
    pending.mkdir(parents=True, exist_ok=True)

    t0 = perf_counter()
    fold = HELD_OUT_FOLD[chrom]
    prefs, boundary = thresholds()
    bp = boundary[fold]
    ap, gp, ip, jp, np_pol, geom = load_v7_fold_policies(fold)
    tp_pol = TwinPrimingPolicy(**POLICY["twin_priming"])
    uk_pol = UnknownFrameInvPolicy(**POLICY["unk_inv"])

    sbase = staged_base(chrom, release)
    v3.HERE = sbase
    fs, sines = v3.read_set(chrom)
    assert all(not f.rm_id for f in fs), "RM ID firewall violation!"
    flags = read_flagged_rows(sbase / "input" / f"{chrom}.line.tsv")
    annot = read_non_l1_annotations(sbase / "non_l1" / f"{chrom}.tsv")
    npath = native_path_for(chrom, release, disable_native)
    tips = read_native_tips(npath)

    genome = v3.IndexedFasta(v3.FASTA)
    # Match frozen v7 release library routing for RM 4.2.6 vs RM 4.1.8
    if release == "rm418":
        old = Aligner(True)
        projector = CommonProjector(Aligner(False))
    else:
        bc.HERE = V7_FINAL / "chrX_blind"
        lib = release_library()
        old = lib
        projector = CommonProjector(lib)

    engine = Reconstructor(
        chrom, fs, sines, genome, prefs, V4_SUITE["v4"], bp, old, flags,
        options=V5_SUITE["v5"], projector=projector, align_policy=ap, gap_policy=gp,
        annotations=annot, v6=V6_SUITE["both"], identity_policy=ip, junction_policy=jp,
        switches=CONFIGS["v7"], native=tips, native_policy=np_pol, geometry_policy=geom,
        v8_switches=switches, twin_policy=tp_pol, unk_inv_policy=uk_pol,
    )
    t_solve = perf_counter()
    calls, parents = engine.solve()
    recon_s = perf_counter() - t_solve
    counts, audit, n_v8, n_unk, t1_down, t4_forced = emit_v8_outputs(engine, calls, parents, pending)
    if release == "rm426" or disable_native:
        assert not tips and counts.get("selected_native_seams", 0) == 0

    summary = dict(
        chrom=chrom, release=release, disable_native=disable_native, policy_fold=fold,
        switches=dict(
            tsd_mismatch_inversion=switches.tsd_mismatch_inversion,
            twin_priming_geometry=switches.twin_priming_geometry,
            utr3_tip_rescue=switches.utr3_tip_rescue,
            tsd_colinear_rescue=switches.tsd_colinear_rescue,
            near3_inversion=switches.near3_inversion,
            anchored_unknown_frame_inversion=switches.anchored_unknown_frame_inversion,
        ),
        rows=len(fs), elements=len(calls), native_rows_available=len(tips),
        v8_rescued=n_v8, unk_inv_rescued=n_unk, t1_downgraded=t1_down, t4_forced=t4_forced,
        reconstruction_seconds=round(recon_s, 3), elapsed_seconds=round(perf_counter() - t0, 3),
        counts=counts, features=dict(engine.feature_counts), audit=audit,
    )
    (pending / "run.json").write_text(json.dumps(summary, indent=2) + "\n")
    (pending / "DONE").touch()
    pending.rename(dest)
    print(f"  [v8 {release}{' SW' if disable_native else ''}] {chrom}: {len(fs):,} rows -> "
          f"{len(calls):,} elems | v8={n_v8} (unk={n_unk}) | {recon_s:.1f}s", flush=True)
    return summary


def main():
    p = ArgumentParser(description="Frozen LINEpedia v8 reconstruction runner.")
    p.add_argument("--chroms", nargs="+", required=True, choices=tuple(HELD_OUT_FOLD))
    p.add_argument("--release", choices=("rm418", "rm426"), default="rm418")
    p.add_argument("--no-native", action="store_true", help="Disable .align.gz native tips (pure SW control)")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--default-v8", action="store_true", help="Enable all frozen default v8 switches from v8_policy.json")
    add_v8_switch_args(p)
    a = p.parse_args()

    if a.default_v8:
        switches = V8Switches(**POLICY["default_switches"])
    else:
        switches = switches_from_args(a)

    workers = min(a.workers, 5, len(a.chroms))
    watchdog_wait(workers)
    jobs = [(c, a.release, a.no_native, switches, str(a.out)) for c in a.chroms]
    t0 = perf_counter()
    if workers == 1:
        results = [run_one(j) for j in jobs]
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            results = list(pool.map(run_one, jobs))
    print(f"Completed {len(results)} chroms ({a.release}, no_native={a.no_native}) in {perf_counter()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
