#!/usr/bin/env python3
"""Comparators and simulated fragmentations for the LINE-1 pilot."""

import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass, replace
import gzip
import json
from pathlib import Path
import random

from reconstruct import (
    DEV, HOLDOUT, FASTA, HERE, ROOT, IndexedFasta, Reconstructor,
    read_fragments, reverse_complement, union_length, structure,
)

LINE_BASE = ROOT / "line_domain_pilot/resources/l1base"
RESOURCES = ROOT / "codex_tasks/L_abstract_checks/part2_L1/resources"
PRIMATES = ROOT / "poc_reconstruction/primates_ucsc/data"


@dataclass(frozen=True, slots=True)
class Element:
    key: str
    start: int
    end: int
    strand: str
    members: tuple
    kind: str = ""
    boundary_start: int | None = None
    boundary_end: int | None = None


@dataclass(frozen=True, slots=True)
class Target:
    key: str
    start: int
    end: int
    strand: str
    tolerance: int
    category: str


def overlap(start, end, other_start, other_end):
    return max(0, min(end, other_end) - max(start, other_start))


def baseline(fragments, mode):
    groups = defaultdict(list)
    for f in fragments:
        key = str(f.row) if mode == "row" else f.rm_id
        if mode == "id_strand":
            key += f.strand
        groups[key].append(f)
    elements = []
    for key, members in groups.items():
        strands = {f.strand for f in members}
        terminal = min(members, key=lambda f: (f.wear3, -f.c_end, -f.length))
        elements.append(Element(key, min(f.start for f in members), max(f.end for f in members),
                                terminal.strand, tuple(members),
                                structure(members, terminal.strand, len(strands) > 1)))
    return elements


def predictions(path, chrom, fragments):
    by_row = {f.row: f for f in fragments}
    members = defaultdict(list)
    with (path / "membership.tsv").open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["chrom"] == chrom:
                members[row["id"]].append(by_row[int(row["rm_row"])])
    with (path / "elements.tsv").open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["chrom"] != chrom:
                continue
            yield Element(row["id"], int(row["start"]), int(row["end"]), row["strand"],
                          tuple(members[row["id"]]), row["structure"],
                          int(row["end_start"]) if row["end_start"] else None,
                          int(row["end_end"]) if row["end_end"] else None)


class WindowIndex:
    def __init__(self, records):
        self.records = sorted(records, key=lambda record: record.start)
        self.starts = [record.start for record in self.records]
        self.max_span = max((r.end - r.start for r in self.records), default=0)

    def intersect(self, start, end):
        lo = bisect_left(self.starts, start - self.max_span)
        hi = bisect_left(self.starts, end)
        return [record for record in self.records[lo:hi] if record.end > start]


def catalogue_targets(chrom):
    paths = {
        "L1Base_FLI_CDS": LINE_BASE / "hsflil1_8438.bed",
        "L1Base_ORF2_CDS": LINE_BASE / "hsorf2l1_8438.bed",
        "L1Base_FLnI_CDS": RESOURCES / "hsflnil1_8438_rm.bed",
        "L1Farm_full": RESOURCES / "L1Farm_FLL1_BC_HG38.bed",
    }
    for kind, path in paths.items():
        with path.open() as handle:
            for line in handle:
                fields = line.split()
                if not fields or fields[0] != chrom:
                    continue
                start, end = map(int, fields[6:8] if kind.startswith("L1Base") else fields[1:3])
                yield Target(f"{fields[3]}:{start}", start, end, fields[5], 100, kind)


def read_outgroup_net(species, chromosomes):
    """Collect single human-side gaps with a small or empty orthologous interval."""
    path = PRIMATES / "nets" / f"hg38.{species}.syn.net.gz"
    result = defaultdict(list)
    with gzip.open(path, "rt") as handle:
        chrom = ""
        parent_fill = ""
        for line in handle:
            if line.startswith("net "):
                chrom = line.split()[1]
            elif chrom in chromosomes:
                if line.startswith(" fill "):
                    parent_fill = line
                if not line.startswith("  gap ") or not parent_fill:
                    continue
                word, start, length, query_chrom, strand, query_start, query_len, *tags = line.split()
                start, length, query_len = int(start), int(length), int(query_len)
                flank_start, flank_len = map(int, parent_fill.split()[1:3])
                if (160 <= length <= 8000 and query_len <= 8 and " tN 0 qN 0 " in line
                        and start - flank_start >= 100
                        and flank_start + flank_len - start - length >= 100
                        and " type top " in parent_fill):
                    result[chrom].append((start, start + length))
    return {chrom: sorted(records) for chrom, records in result.items()}


def read_segdups(chromosomes):
    result = defaultdict(list)
    with gzip.open(PRIMATES / "segdups/genomicSuperDups.txt.gz", "rt") as handle:
        for line in handle:
            _, chrom, start, end, *_ = line.split("\t")
            if chrom in chromosomes:
                result[chrom].append((int(start), int(end)))
    return result


def outgroup_targets(chrom, fragments, chimp, gorilla, segdup):
    index = WindowIndex(fragments)
    others = gorilla.get(chrom, [])
    duplicated = segdup.get(chrom, [])
    for start, end in chimp.get(chrom, []):
        nearby = others[bisect_left(others, (start - 25,)):bisect_left(others, (start + 26,))]
        if not any(abs(other_end - end) <= 25 for _, other_end in nearby):
            continue
        if any(overlap(start - 100, end + 100, s, e) for s, e in duplicated):
            continue
        interval = index.intersect(start, end)
        members = [f for f in interval if overlap(start, end, f.start, f.end) >= 0.8 * f.length]
        covered = union_length((max(start, f.start), min(end, f.end)) for f in members)
        if covered < 0.70 * (end - start):
            continue
        if any(f not in members and overlap(start, end, f.start, f.end) >= 50 for f in interval):
            continue
        target = Target(f"{chrom}:{start}-{end}", start, end, ".", 50, "outgroup_empty")
        yield target, tuple(f.row for f in members)


def assess(target, elements, target_rows):
    if target.strand != ".":
        elements = [e for e in elements if e.strand == target.strand]
    if not elements:
        return "absent", "", "", "", "", "", ""
    target_width = target.end - target.start
    row_set = set(target_rows)

    def member_overlap(element):
        return union_length((max(f.start, target.start), min(f.end, target.end))
                            for f in element.members)

    def ranking(element):
        count = sum(f.row in row_set for f in element.members)
        covered = member_overlap(element)
        boundary_difference = abs(element.start - target.start) + abs(element.end - target.end)
        contains_cds = (target.category.endswith("_CDS") and element.start <= target.start + 10
                        and element.end >= target.end - 10)
        return contains_cds, count, covered, -boundary_difference

    best = max(elements, key=ranking)
    left = best.start - target.start
    right = best.end - target.end
    proof_left = "" if best.boundary_start is None else best.boundary_start - target.start
    proof_right = "" if best.boundary_end is None else best.boundary_end - target.end
    if target.category.endswith("_CDS"):
        shape = "covered" if best.start <= target.start + 10 and best.end >= target.end - 10 else "partial"
    elif row_set:
        owned = {f.row for f in best.members}
        shape = "split" if not row_set <= owned else (
            "extended" if left < -target.tolerance or right > target.tolerance else
            "boundary_mismatch" if max(abs(left), abs(right)) > target.tolerance else "exact")
    elif max(abs(left), abs(right)) <= target.tolerance and member_overlap(best) >= 0.70 * target_width:
        shape = "exact"
    elif best.start < target.start - target.tolerance or best.end > target.end + target.tolerance:
        shape = "extended" if member_overlap(best) >= 0.80 * target_width else "partial"
    else:
        shape = "partial"
    return shape, best.key, left, right, best.kind, proof_left, proof_right


def audit_natural(paths, out, chromosomes):
    chimp = read_outgroup_net("panTro6", chromosomes)
    gorilla = read_outgroup_net("gorGor6", chromosomes)
    segdup = read_segdups(chromosomes)
    summary = Counter()
    with (out / "natural.tsv").open("w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow("chrom target category start end target_rows method status element delta_start delta_end structure proof_delta_start proof_delta_end".split())
        for chrom in chromosomes:
            fragments = list(read_fragments(chrom))
            targets = [(target, ()) for target in catalogue_targets(chrom)]
            targets.extend(outgroup_targets(chrom, fragments, chimp, gorilla, segdup))
            methods = {name: WindowIndex(baseline(fragments, name)) for name in ("row", "id", "id_strand")}
            for name, path in paths.items():
                methods[name] = WindowIndex(predictions(path, chrom, fragments))
            for target, rows in targets:
                category = target.category + ("_multi" if len(rows) > 1 else "")
                for name, method in methods.items():
                    result = assess(target, method.intersect(target.start, target.end), rows)
                    summary[(category, name, result[0])] += 1
                    writer.writerow((chrom, target.key, category, target.start, target.end,
                                     ",".join(map(str, rows)), name, *result))
            print(f"Natural {chrom}: {len(targets)} comparison targets", flush=True)
    rows = [{"set": category, "method": method, "status": status, "n": n}
            for (category, method, status), n in sorted(summary.items())]
    (out / "natural.json").write_text(json.dumps(rows, indent=2) + "\n")


class SequenceWindow:
    def __init__(self, sequence):
        self.sequence = sequence

    def fetch(self, chrom, start, end):
        return self.sequence[start:end] if 0 <= start < end <= len(self.sequence) else ""


def relocate(f, row, start, end, source_left, source_right, inverted=False):
    scale = (f.c_end - f.c_start) / f.length
    return replace(f, row=row, start=start, end=end, strand="-" if inverted else "+",
                   rm_id=str(row), c_start=f.c_start + round(source_left * scale),
                   c_end=f.c_start + round(source_right * scale),
                   five=f.five and source_left <= 50,
                   wear3=f.wear3 + round((f.length - source_right) * scale))


def source_body(fasta, chrom, f, proof):
    """Return a real sequence and row offsets in the element's orientation."""
    low, high = proof.start - 100, proof.end + 100
    sequence = fasta.fetch(chrom, low, high)
    if f.strand == "+":
        return sequence, f.start - low, f.end - low
    return reverse_complement(sequence), high - f.end, high - f.start


def mirror_case(sequence, fragments, sines):
    n = len(sequence)
    reverse = [replace(f, start=n-f.end, end=n-f.start,
                       strand="-" if f.strand == "+" else "+") for f in fragments]
    mirrored_sines = [(n-end, n-start, ident) for start, end, ident in sines]
    return reverse_complement(sequence), sorted(reverse, key=lambda f: f.start), sorted(mirrored_sines)


def make_case(kind, source, child, rng, divergent=False):
    fragment, body, left, right = source
    extra, extra_body, extra_l, extra_r = child
    gap_start = min(fragment.length - 160, max(160, int(fragment.length * rng.uniform(.35, .72))))
    split = left + gap_start
    mask_width = rng.randint(10, 90)
    sines = []
    if kind in {"fragmented", "frame_unresolved"}:
        cut = min(gap_start + mask_width, fragment.length - 90)
        rows = [relocate(fragment, 1, left, split, 0, gap_start),
                relocate(fragment, 2, left + cut, right, cut, fragment.length)]
        if divergent:
            rows[1] = replace(rows[1], div=rows[1].div + rng.uniform(2, 8))
        if kind == "frame_unresolved":
            rows[0] = replace(rows[0], frame="unknown",
                              c_start=rows[0].c_start + 300, c_end=rows[0].c_end + 300)
        same = ((1, 2),)
    elif kind in {"inverted", "inversion_flank_decoy"}:
        body = body[:left] + reverse_complement(body[left:split]) + body[split:]
        cut = min(gap_start + (rng.randint(5, 62) if divergent else 0), fragment.length - 90)
        rows = [relocate(fragment, 1, left, split, 0, gap_start, inverted=True),
                relocate(fragment, 2, left + cut, right, cut, fragment.length)]
        if kind == "inversion_flank_decoy":
            patch = extra_body[extra_l - 42:extra_l + 8]
            body = body[:left - 42] + patch + body[left + 8:]
            same = ((1,), (2,))
        else:
            same = ((1, 2),)
    elif kind in {"nested_L1", "nested_SINE"}:
        if kind == "nested_L1":
            insert = extra_body[72:-72]
            child_left = split + extra_l - 72
            child_end = split + extra_r - 72
            middle = [relocate(extra, 3, child_left, child_end, 0, extra.length)]
            same = ((1, 2), (3,))
        else:
            insert = extra_body[105:405]
            sines = [(split, split + len(insert), "sim_sine")]
            middle = []
            same = ((1, 2),)
        body = body[:split] + insert + body[split:]
        rows = [relocate(fragment, 1, left, split, 0, gap_start), *middle,
                relocate(fragment, 2, split + len(insert), right + len(insert), gap_start, fragment.length)]
    else:
        if kind == "independent_opposite":
            body, a_parts, _ = mirror_case(body, [relocate(fragment, 1, left, right, 0, fragment.length)], [])
            first = a_parts[0]
        else:
            first = relocate(fragment, 1, left, right, 0, fragment.length)
        # Retain a complete insertion and its private flanks on each side.
        offset = len(body) - 70
        body = body[:-70] + extra_body[70:]
        second = relocate(extra, 2, offset + extra_l - 70, offset + extra_r - 70, 0, extra.length)
        rows = [first, replace(second, model=first.model, submodels=first.submodels, frame=first.frame)]
        same = ((1,), (2,))
    if rng.random() < .5:
        body, rows, sines = mirror_case(body, rows, sines)
    return SequenceWindow(body), rows, sines, same


def audit_synthetic(calibration, iterations, out, chromosomes):
    rng = random.Random(21412)
    fasta = IndexedFasta(FASTA)
    tallies = Counter()
    aligner = None
    if 3 in iterations:
        from realign import SeamAligner
        aligner = SeamAligner(ROOT / "line_domain_pilot/resources")
    for chrom in chromosomes:
        candidates = [f for f in read_fragments(chrom)
                      if f.length >= 850 and f.wear3 <= 35 and f.div <= 12 and f.frame not in {"unknown", "unsplit"}]
        rng.shuffle(candidates)
        sources = []
        for f in candidates:
            engine = Reconstructor(chrom, [], [], fasta, calibration, 1)
            proof = engine.endpoints(f.start, f.end, f.strand)
            if proof:
                sources.append((f, *source_body(fasta, chrom, f, proof)))
                if len(sources) == 80:
                    break
        for index, source in enumerate(sources):
            child = sources[(index + 3) % len(sources)]
            for scenario in ("fragmented", "frame_unresolved", "inverted", "nested_L1", "nested_SINE",
                             "independent_tandem", "independent_opposite", "inversion_flank_decoy"):
                artificial, fragments, sines, expected = make_case(scenario, source, child, rng, index % 2 == 0)
                expected = {frozenset(group) for group in expected}
                for iteration in iterations:
                    engine = Reconstructor(chrom, fragments, sines, artificial, calibration, iteration, aligner if iteration >= 3 else None)
                    calls, parents = engine.solve()
                    actual = {frozenset(fragments[i].row for i in call.members) for call in calls}
                    is_ok = actual == expected
                    if scenario == "nested_L1":
                        is_ok = is_ok and len(parents) == 1
                    tallies[(chrom, scenario, iteration, "correct" if is_ok else "error")] += 1
        print(f"Synthetic {chrom}: {len(sources)} source copies", flush=True)
    with (out / "synthetic.tsv").open("w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow("chrom scenario iteration status n".split())
        writer.writerows((*key, n) for key, n in sorted(tallies.items()))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--split", choices=("dev", "holdout"), required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--calibration", type=Path)
    parser.add_argument("--run", action="append", default=[])
    parser.add_argument("--synthetic-only", action="store_true")
    parser.add_argument("--natural-only", action="store_true")
    args = parser.parse_args()
    paths = {name: Path(path) for name, path in (entry.split("=", 1) for entry in args.run)}
    iterations = [int(name.removeprefix("v")) for name in paths]
    args.out.mkdir(parents=True, exist_ok=True)
    chromosomes = DEV if args.split == "dev" else HOLDOUT
    if not args.natural_only:
        calibration = json.loads(args.calibration.read_text())
        preference = {int(k): v for k, v in calibration["preference"].items()}
        audit_synthetic(preference, iterations, args.out, chromosomes)
    if not args.synthetic_only:
        audit_natural(paths, args.out, chromosomes)


if __name__ == "__main__":
    main()
