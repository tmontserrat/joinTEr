from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
import csv
import json
from pathlib import Path
from resource import getrusage, RUSAGE_SELF
import sys
from time import perf_counter

from verify import OUT, PILOT, safe_path

import os

FROZEN = Path(__file__).resolve().parents[1]
ROOT = Path(os.environ.get("JOINTER_DATA_ROOT", str(FROZEN.parent)))
CHROMS = tuple(f"chr{i}" for i in (*range(1, 23), "X", "Y"))
sys.path.insert(0, str(FROZEN / "v8"))
import run_frozen_v8 as frozen
from settings import FOLD_OF

v3 = frozen.v3
FOLDS = {**FOLD_OF, **frozen.HELD_OUT_FOLD, "chrY": frozen.HELD_OUT_FOLD["chrX"]}
PRIORS = OUT / "priors/wg.json"
STAGE = OUT / "staged"
Y = "chrY"
Y_ALIGN = ROOT / "RM_align_2_1/alias_census_v2/chrY/unmodified/GRCh38.primary_assembly.genome.fa.align.gz"
RM = ROOT / "line_domain_pilot/results"

def write_json(path, value):
    tmp = path.with_suffix(".pending")
    tmp.write_text(json.dumps(value, indent=2) + "\n")
    tmp.replace(path)

def routes(chrom):
    if chrom == Y:
        return STAGE, STAGE / "non_l1/chrY.tsv", STAGE / "chrY.native.tsv"
    if chrom in FOLD_OF:
        return (PILOT / "v4", PILOT / f"v5/non_l1/{chrom}.tsv",
                PILOT / f"v7/input/{chrom}.native.tsv")
    staged = frozen.staged_base(chrom, "rm418")
    return staged, staged / f"non_l1/{chrom}.tsv", frozen.native_path_for(chrom, "rm418", False)

def stage_y():
    # Reproduce the RM 4.1.8 staging columns and source row numbering for chrY.
    import align_source as adapter
    (STAGE / "input").mkdir(exist_ok=True)
    (STAGE / "non_l1").mkdir(exist_ok=True)
    records = []
    with ExitStack() as stack:
        def open_file(path, mode):
            return stack.enter_context(safe_path(path).open(mode))

        line_out = open_file(STAGE / "input/chrY.line.tsv", "w")
        src = open_file(RM / "line_rows_submodel.tsv", "r")
        line_out.write(src.readline())
        line_out.writelines(line for line in src if line.split("\t", 2)[1] == Y)

        sines = csv.writer(open_file(STAGE / "input/chrY.sine.tsv", "w"),
                           delimiter="\t", lineterminator="\n")
        other = csv.writer(open_file(STAGE / "non_l1/chrY.tsv", "w"),
                           delimiter="\t", lineterminator="\n")
        row_number = 0
        for line_number, line in enumerate(open_file(RM / "GRCh38.primary_assembly.genome.fa.out", "r"), 1):
            if not line.strip() or line.lstrip().startswith(("SW", "score")):
                continue
            row_number += 1
            fields = line.split(None, 15)
            if fields[4] != Y:
                continue
            kind = fields[10]
            start, end = int(fields[5]) - 1, int(fields[6])
            reverse = fields[8] == "C"
            strand = "-" if reverse else "+"
            records.append(adapter.OutRow(row_number, start + 1, end, strand, fields[9], kind))
            if kind != "LINE/L1" and 0 < end - start <= 15000:
                other.writerow((start, end, kind, f"OUT:{Y}:{line_number}"))
            if kind.startswith("SINE/"):
                left = int(fields[11 if reverse else 13].strip("()"))
                cs, ce = int(fields[13 if reverse else 11]), int(fields[12])
                sines.writerow((start, end, Y, cs - 1, ce, ce + left, fields[14], fields[1]))

    adapter.align_path = lambda chrom: safe_path(Y_ALIGN)
    adapter.read_input = v3.read_set
    v3.HERE = STAGE
    evidence, stats = adapter.scan(Y, records, set(), frozen.Aligner(False).components)
    assert stats["eligible_L1"] == stats["L1_with_source"], stats
    with (STAGE / "chrY.native.tsv").open("w") as handle:
        writer = csv.DictWriter(handle, ("row", "source_c_start", "source_c_end", "source_models", "exact_source"),
                                delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(row for row in evidence if row["source_frame_available"])
    write_json(STAGE / "chrY.native.json", stats)
    print("chrY staged", stats, flush=True)

def learn_priors():
    # Bind the inherited unsupervised learner to the authorized staged inputs.
    original = v3.read_fragments
    scanned = {}
    def fragments(chrom):
        v3.HERE = safe_path(routes(chrom)[0])
        count = eligible = 0
        for frag in original(chrom):
            count += 1
            eligible += frag.length >= 1000 and frag.wear3 <= 35 and frag.div <= 12
            yield frag
        scanned[chrom] = dict(fragments=count, eligible_seeds=eligible)
    v3.DEV = CHROMS
    v3.read_fragments = fragments
    try:
        result = v3.calibrate(v3.IndexedFasta(safe_path(v3.FASTA)))
    finally:
        v3.read_fragments = original
    assert tuple(scanned) == CHROMS and all(row["fragments"] > 0 for row in scanned.values())
    write_json(PRIORS, {"scope": "wg", "assembly": "GRCh38", "chromosomes": list(CHROMS),
                       "release": "rm418", "inputs": scanned, **result})
    print("Whole-genome TSD prior learned from", sum(x["eligible_seeds"] for x in scanned.values()), "seeds", flush=True)

def reconstruct(chrom):
    begin = perf_counter()
    dest = OUT / "chromosomes" / chrom
    if (dest / "DONE").is_file():
        return
    pending = dest.with_suffix(".running")
    pending.mkdir()
    fold = FOLDS[chrom]
    _, boundary = frozen.thresholds()
    prior = json.loads(PRIORS.read_text())
    preference = {int(length): value for length, value in prior["preference"].items()}
    ap, gp, ip, jp, np, geom = frozen.load_v7_fold_policies(fold)
    switches = frozen.V8Switches(**frozen.POLICY["default_switches"])
    base, annot, native = map(safe_path, routes(chrom))
    v3.HERE = base
    fragments, sines = v3.read_set(chrom)
    assert len(fragments) == prior["inputs"][chrom]["fragments"]
    assert all(not f.rm_id for f in fragments)
    assert annot.is_file() and native.is_file()
    tips = frozen.read_native_tips(native)
    projector = frozen.CommonProjector(frozen.Aligner(False))
    cache = safe_path(PILOT / f"v6/projection_cache/development/{chrom}.json.gz")
    if cache.is_file():
        projector.load(cache)
    cache_in = len(projector.cache)
    engine = frozen.Reconstructor(
        chrom, fragments, sines, v3.IndexedFasta(safe_path(v3.FASTA)), preference,
        frozen.V4_SUITE["v4"], boundary[fold], frozen.Aligner(True),
        frozen.read_flagged_rows(base / "input" / f"{chrom}.line.tsv"),
        options=frozen.V5_SUITE["v5"], projector=projector, align_policy=ap, gap_policy=gp,
        annotations=frozen.read_non_l1_annotations(annot), v6=frozen.V6_SUITE["both"],
        identity_policy=ip, junction_policy=jp, switches=frozen.CONFIGS["v7"],
        native=tips, native_policy=np, geometry_policy=geom, v8_switches=switches,
        twin_policy=frozen.TwinPrimingPolicy(**frozen.POLICY["twin_priming"]),
        unk_inv_policy=frozen.UnknownFrameInvPolicy(**frozen.POLICY["unk_inv"]),
    )
    start = perf_counter()
    calls, parents = engine.solve()
    seconds = perf_counter() - start
    counts, audit, rescued, unknown, moved_t1, moved_t4 = frozen.emit_v8_outputs(engine, calls, parents, pending)
    counts["T1"] = counts.get("T1", 0) - moved_t1
    # Recount tiers from the guarded final TSV, including forced T4 calls.
    with (pending / "elements.tsv").open() as handle:
        from collections import Counter
        tiers = Counter(row["tier"] for row in csv.DictReader(handle, delimiter="\t"))
    counts.update({tier: tiers[tier] for tier in ("T1", "T2", "T3", "T4")})
    write_json(pending / "run.json", dict(
        chrom=chrom, policy_fold=fold, switches=frozen.POLICY["default_switches"],
        rows=len(fragments), elements=len(calls), counts=counts, audit=audit,
        native_rows_available=len(tips), cache_entries=cache_in,
        new_sw_cache_entries=len(projector.cache)-cache_in, v8_rescued=rescued,
        unk_inv_rescued=unknown, t1_downgraded=moved_t1, t4_forced=moved_t4,
        reconstruction_seconds=round(seconds, 3), elapsed_seconds=round(perf_counter()-begin, 3),
        peak_worker_rss_kib=getrusage(RUSAGE_SELF).ru_maxrss,
    ))
    (pending / "DONE").touch()
    pending.rename(dest)
    print(f"{chrom}: {len(fragments):,} fragments -> {len(calls):,} elements ({seconds:.1f}s)", flush=True)

def main():
    start = perf_counter()
    if not PRIORS.is_file():
        stage_y()
        learn_priors()
    priors_done = perf_counter()
    with ProcessPoolExecutor(max_workers=4) as pool:
        for _ in pool.map(reconstruct, CHROMS):
            pass
    write_json(OUT / "logs/stages.json", {
        "stage_and_priors_seconds": round(priors_done-start, 3),
        "reconstruction_elapsed_seconds": round(perf_counter()-priors_done, 3),
    })

if __name__ == "__main__":
    main()
