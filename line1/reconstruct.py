#!/usr/bin/env python3
"""An insertion-level LINE-1 pilot on existing RepeatMasker fragments."""

import argparse
from bisect import bisect_left
from collections import Counter
import csv
from dataclasses import dataclass
from functools import lru_cache
import json
from math import log1p
import os
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("JOINTER_DATA_ROOT", str(HERE.parent)))
FASTA = Path(os.environ.get("JOINTER_FASTA", str(ROOT / "data/GRCh38.primary_assembly.genome.fa")))
DEV = ("chr21", "chr22")
HOLDOUT = ("chr19", "chr20")
BASES = frozenset("ACGT")
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
TAIL = re.compile(r"A{7,}")
TSD_LENGTHS = range(8, 31)
UNRESOLVED = {"ambiguous", "unassignable_len", "unassignable_span"}
MAX_DISTANCE = 15_000
MAX_MEMBERS = 12
INVERSION_END_BONUS = 2.0


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


class IndexedFasta:
    def __init__(self, path):
        self.fd = os.open(path, os.O_RDONLY)
        with open(f"{path}.fai") as index:
            self.index = {}
            for line in index:
                name, length, offset, bases, width, *_ = line.split()
                self.index[name] = (int(length), int(offset), int(bases), int(width))

    @lru_cache(maxsize=8192)
    def fetch(self, chrom, start, end):
        length, offset, bases, width = self.index[chrom]
        if not 0 <= start < end <= length:
            return ""
        left = offset + start // bases * width + start % bases
        right = offset + ((end - 1) // bases * width) + (end - 1) % bases + 1
        return os.pread(self.fd, right - left, left).decode("ascii").replace("\n", "").upper()


@dataclass(frozen=True, slots=True)
class Fragment:
    row: int
    start: int
    end: int
    strand: str
    model: str
    submodels: frozenset
    c_start: int
    c_end: int
    wear3: int
    age: str
    div: float
    five: bool
    rm_id: str
    frame: str
    repeat_score: int

    @property
    def length(self):
        return self.end - self.start


@dataclass(frozen=True, slots=True)
class Ends:
    start: int
    end: int
    tsd: str
    tail: int


@dataclass(frozen=True, slots=True)
class Edge:
    first: int
    last: int
    kind: str
    score: float
    raw_gap: int
    removed: int
    consensus_gap: int
    skips: tuple
    sine_ids: tuple
    support: str = ""
    projection: tuple | None = None


@dataclass(frozen=True, slots=True)
class PathCall:
    members: tuple
    edges: tuple
    strand: str
    score: float
    ends: Ends | None = None


def read_fragments(chrom):
    with (HERE / "input" / f"{chrom}.line.tsv").open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["rep_class"] != "LINE/L1" or row["age_group"] == "HAL1":
                continue
            status = row["submodel_status"]
            correction = float(row["corr"] or 0)
            result_frame = row["frame"] if status not in UNRESOLVED else "unknown"
            yield Fragment(
                int(row["rm_row"]), int(row["start"]), int(row["end"]), row["strand"],
                row["base_name"], frozenset(filter(None, row["submodel"].split("|"))),
                int(float(row["fe_start"]) - correction) - 1, int(float(row["fe_end"]) - correction),
                int(row["rep_left"]), row["age_group"], float(row["div"]),
                row["reaches_5end"].lower() == "true", "", result_frame,
                int(row["sw_score"]),
            )


def read_sines(chrom):
    path = HERE / "input" / f"{chrom}.sine.tsv"
    spans = set()
    with path.open() as handle:
        for line in handle:
            cols = line.split()
            start, end, _, c_start, c_end, length = cols[:6]
            divergence = cols[-1]  # ignores any RM identifier column (7-col or 8-col input)
            start, end, c_start, c_end, length = map(int, (start, end, c_start, c_end, length))
            if (c_start <= 15 and length - c_end <= 20 and end - start >= 75
                    and float(divergence) <= 20):
                spans.add((start, end, f"sine:{start}-{end}"))
    yield from sorted(spans)


def read_set(chrom):
    fragments = sorted(read_fragments(chrom), key=lambda f: (f.start, f.end, f.row))
    return fragments, sorted(read_sines(chrom))


def match_ends(genome, chrom, start, end, strand, preference, shift5=0):
    """Scan both candidate breakpoints and retain a non-low-complexity direct repeat."""
    if end - start < 150:
        return None
    if strand == "+":
        five = genome.fetch(chrom, start + shift5 - 37, start + shift5 + 7)
        three = genome.fetch(chrom, end - 18, end + 79)
    else:
        five = reverse_complement(genome.fetch(chrom, end - shift5 - 7, end - shift5 + 37))
        three = reverse_complement(genome.fetch(chrom, start - 79, start + 18))
    if len(five) != 44 or len(three) != 97:
        return None
    best = None
    for tail in TAIL.finditer(three):
        if not 2 <= tail.start() <= 48 or tail.end() >= 75:
            continue
        for three_end in range(tail.end() - min(4, len(tail[0]) - 7), tail.end() + 1):
            for five_end in range(31, 44):
                for length in TSD_LENGTHS:
                    motif = five[five_end - length:five_end]
                    if motif != three[three_end:three_end + length] or set(motif) - BASES:
                        continue
                    counts = Counter(motif)
                    if len(counts) < 3 or max(counts.values()) > 0.70 * length:
                        continue
                    delta5, delta3 = five_end - 37, three_end - 18
                    rank = (preference.get(length, 0) + 0.30 * length
                            - 0.05 * abs(delta5) - 0.035 * abs(delta3))
                    if best is None or rank > best[0]:
                        result = (Ends(start + delta5 + shift5, end + delta3, motif, len(tail[0]))
                                  if strand == "+" else
                                  Ends(start - delta3, end - delta5 - shift5, motif, len(tail[0])))
                        best = rank, result
    return None if best is None else best[1]


def calibrate(genome):
    actual, shifted = Counter(), Counter()
    for chrom in DEV:
        for fragment in read_fragments(chrom):
            if fragment.length < 1_000 or fragment.wear3 > 35 or fragment.div > 12:
                continue
            for offset in (0, -140, -80, 80, 140):
                proof = match_ends(genome, chrom, fragment.start, fragment.end, fragment.strand, {}, offset)
                if proof:
                    (actual if offset == 0 else shifted)[len(proof.tsd)] += 1
    scores = {}
    for length in TSD_LENGTHS:
        nearby = range(length - 2, length + 3)
        observed = sum(actual[n] for n in nearby)
        control = sum(shifted[n] for n in nearby) / 4
        scores[length] = min(1.5, 0.30 * log1p(max(0, observed - control) / (2 + control)))
    return {"preference": scores, "unshifted": dict(actual), "shifted_four_offsets": dict(shifted)}


def model_support(a, b):
    if "unknown" in (a.frame, b.frame):
        return ""
    if "unsplit" in (a.frame, b.frame):
        return "same_model" if a.frame == b.frame and a.model == b.model else ""
    if a.model == b.model:
        return "same_model"
    return "shared_submodel" if a.submodels & b.submodels else ""


def union_length(intervals):
    covered = 0
    right = -1
    for start, end in sorted(intervals):
        covered += max(0, end - max(start, right))
        right = max(right, end)
    return covered


class Reconstructor:
    def __init__(self, chrom, fragments, sines, genome, calibration, iteration, aligner=None):
        self.chrom = chrom
        self.fragments = fragments
        self.sines = sines
        self.sine_starts = [interval[0] for interval in sines]
        self.genome = genome
        self.preference = calibration
        self.iteration = iteration
        self.aligner = aligner
        self.anchors = {}
        self.inversion_proofs = {}
        self.audit = Counter()
        self.edges = [tuple() for _ in fragments]
        self.paths = [tuple() for _ in fragments]

    def endpoints(self, start, end, strand):
        return match_ends(self.genome, self.chrom, start, end, strand, self.preference)

    def find_anchors(self):
        for i, fragment in enumerate(self.fragments):
            if (fragment.wear3 <= 45 and fragment.length >= 150 and fragment.div <= 20
                    and fragment.frame != "unknown"):
                proof = self.endpoints(fragment.start, fragment.end, fragment.strand)
                if proof:
                    self.anchors[i] = proof

    def peeled(self, a, b, skips):
        lower = bisect_left(self.sine_starts, a.end)
        upper = bisect_left(self.sine_starts, b.start)
        # An interval carrying its own ends must still be strictly inside the gap.
        sines = [(s, e, ident) for s, e, ident in self.sines[lower:upper] if e <= b.start]
        pieces = [(s, e) for s, e, _ in sines]
        pieces.extend((self.anchors[i].start, self.anchors[i].end) for i in skips)
        return union_length(pieces), tuple(ident for _, _, ident in sines)

    def realign(self, upstream, downstream, gap):
        if (self.aligner is None or upstream.model != downstream.model
                or sum(f.frame == "unknown" for f in (upstream, downstream)) != 1
                or "unsplit" in (upstream.frame, downstream.frame)
                or min(upstream.length, downstream.length) < 180 or gap > 160
                or abs(upstream.div - downstream.div) > 7):
            return None
        from_end = upstream.frame == "unknown"
        fragment = upstream if from_end else downstream
        anchor = downstream.c_start if from_end else upstream.c_end
        if (fragment.strand == "+") == from_end:
            start, end = fragment.end - 90, fragment.end
        else:
            start, end = fragment.start, fragment.start + 90
        query = self.genome.fetch(self.chrom, start, end)
        if fragment.strand == "-":
            query = reverse_complement(query)
        result = self.aligner.project(fragment.model, query, anchor, from_end)
        if result is None:
            self.audit["realignment_no_unique_match"] += 1
            return None
        coordinate, model, matches = result
        offset = coordinate - (fragment.c_end if from_end else fragment.c_start)
        consensus_gap = downstream.c_start - upstream.c_end + (-offset if from_end else offset)
        if abs(gap - consensus_gap) > 85:
            self.audit["realignment_discontinuous"] += 1
            return None
        return fragment.row, offset, model, matches

    def make_edge(self, i, j, skips):
        a, b = self.fragments[i], self.fragments[j]
        raw_gap = b.start - a.end
        support = model_support(a, b)
        if raw_gap < -35 or (not support and (self.aligner is None or a.strand != b.strand)):
            self.audit["incompatible_or_overlap"] += 1
            return None
        removed, sines = self.peeled(a, b, skips)
        gap = raw_gap - removed
        age_difference = abs(a.div - b.div)
        projection = None
        if a.strand == b.strand:
            upstream, downstream = (a, b) if a.strand == "+" else (b, a)
            offsets = {}
            if not support:
                projection = self.realign(upstream, downstream, gap)
                if projection is None:
                    self.audit["incompatible_or_overlap"] += 1
                    return None
                support = "local_consensus_realign"
                offsets[projection[0]] = projection[1]
            start_up = upstream.c_start + offsets.get(upstream.row, 0)
            end_up = upstream.c_end + offsets.get(upstream.row, 0)
            start_down = downstream.c_start + offsets.get(downstream.row, 0)
            end_down = downstream.c_end + offsets.get(downstream.row, 0)
            consensus_gap = start_down - end_up
            if (upstream.wear3 <= 35 or start_down <= start_up + 15
                    or end_down <= end_up + 15 or consensus_gap < -55
                    or gap > 500 or consensus_gap > 800 or age_difference > 13):
                self.audit["colinear_geometry"] += 1
                return None
            # A deficit in genomic length can reflect deletion of ancestral L1 sequence.
            residual = gap - consensus_gap
            if skips and abs(residual) > 70:
                self.audit["nested_discontinuous"] += 1
                return None
            penalty = (1.1 if residual > 0 else 0.72) * log1p(abs(residual) / 18)
            penalty += 0.55 * log1p(max(gap, 0) / 38) + age_difference / 4
            penalty += 0.35 * bool(removed) + 0.7 * (support == "local_consensus_realign")
            score = 4.1 - penalty
            kind = "colinear"
        elif self.iteration >= 2 and (a.strand, b.strand) == ("-", "+") and not skips:
            consensus_gap = min(abs(a.c_end - b.c_start), abs(b.c_end - a.c_start))
            if (gap > 125 or consensus_gap > 425 or age_difference > 8
                    or min(a.length, b.length) < 75):
                self.audit["inversion_geometry"] += 1
                return None
            score = 1.6 - 0.55 * log1p(consensus_gap / 15) - age_difference / 5 - max(gap, 0) / 100
            kind = "inversion"
        else:
            self.audit["orientation"] += 1
            return None
        return Edge(i, j, kind, score, raw_gap, removed, consensus_gap, skips, sines, support, projection)

    def generate(self):
        for i, a in enumerate(self.fragments):
            if i in self.anchors:
                continue
            skips = []
            edges = []
            for j in range(i + 1, min(i + MAX_MEMBERS + 1, len(self.fragments))):
                b = self.fragments[j]
                if b.start - a.end > MAX_DISTANCE:
                    break
                if j not in self.anchors and all(
                    a.end <= self.anchors[k].start and self.anchors[k].end <= b.start for k in skips
                ):
                    edge = self.make_edge(i, j, tuple(skips))
                    if edge is not None:
                        edges.append(edge)
                if j not in self.anchors or b.start < a.end:
                    break
                skips.append(j)
            self.edges[i] = tuple(edges)

    def evaluate_path(self, members, edges, score, inverted):
        first, last = members[0], members[-1]
        a, b = self.fragments[first], self.fragments[last]
        if not inverted:
            if score > 0:
                yield PathCall(members, edges, a.strand, score)
            return
        junction = next(edge for edge in edges if edge.kind == "inversion")
        left, right = self.fragments[junction.first], self.fragments[junction.last]
        for strand, terminal, flipped, direct in (("+", b, left, right), ("-", a, right, left)):
            if (terminal.wear3 > 45 or flipped.c_start >= direct.c_start
                    or abs(flipped.c_end - direct.c_start) > 425):
                self.audit["inversion_no_direct_3end"] += 1
                continue
            key = first, last, strand
            if key not in self.inversion_proofs:
                self.inversion_proofs[key] = self.endpoints(a.start, b.end, strand)
            proof = self.inversion_proofs[key]
            if proof and score + INVERSION_END_BONUS > 0:
                yield PathCall(members, edges, strand, score + INVERSION_END_BONUS, proof)
            else:
                self.audit["inversion_no_outer_support"] += 1

    def build_paths(self):
        for i in range(len(self.fragments)):
            candidates = []
            stack = [((i,), (), 0., False)]
            while stack:
                members, edges, score, inverted = stack.pop()
                if len(members) >= MAX_MEMBERS:
                    continue
                for edge in self.edges[members[-1]]:
                    if edge.kind == "inversion" and inverted:
                        continue
                    if edge.projection and edges and edges[-1].projection:
                        row, offset, _, _ = edge.projection
                        previous_row, previous_offset, _, _ = edges[-1].projection
                        if row == previous_row and abs(offset - previous_offset) > 12:
                            continue
                    new_members = (*members, edge.last)
                    new_edges = (*edges, edge)
                    new_score = score + edge.score
                    is_inverted = inverted or edge.kind == "inversion"
                    candidates.extend(self.evaluate_path(new_members, new_edges, new_score, is_inverted))
                    stack.append((new_members, new_edges, new_score, is_inverted))
            self.paths[i] = tuple(candidates)

    def solve_interval(self, start, end):
        """Maximise summed seam scores, including a split at any index."""
        values = [0.] * (end - start + 2)
        choices = [None] * (end - start + 1)
        for i in range(end, start - 1, -1):
            k = i - start
            values[k] = values[k + 1]
            for candidate in self.paths[i]:
                j = candidate.members[-1]
                if j > end:
                    continue
                value = candidate.score + values[j - start + 1]
                if value > values[k]:
                    values[k] = value
                    choices[k] = candidate
        return values[0], choices

    def solve(self):
        if not self.fragments:
            return [], {}
        self.find_anchors()
        self.generate()
        self.build_paths()
        _, choices = self.solve_interval(0, len(self.fragments) - 1)
        selected, parents = [], {}
        i = 0
        while i < len(self.fragments):
            call = choices[i]
            if call is None:
                fragment = self.fragments[i]
                selected.append(PathCall((i,), (), fragment.strand, 0, self.anchors.get(i)))
                i += 1
                continue
            selected.append(call)
            for edge in call.edges:
                for j in edge.skips:
                    child = self.fragments[j]
                    selected.append(PathCall((j,), (), child.strand, 0, self.anchors[j]))
                    parents[j] = i
            i = call.members[-1] + 1
        return sorted(selected, key=lambda call: call.members[0]), parents

    def alternative(self, call):
        if len(call.members) == 1:
            return None, 0.
        start, end = call.members[0], call.members[-1]
        options = self.paths[start]
        self.paths[start] = tuple(option for option in options if option != call)
        score, choices = self.solve_interval(start, end)
        self.paths[start] = options
        partition = []
        i = start
        while i <= end:
            option = choices[i - start]
            if option is None:
                partition.append((self.fragments[i].row,))
                i += 1
            else:
                partition.append(tuple(self.fragments[j].row for j in option.members))
                partition.extend((self.fragments[j].row,) for edge in option.edges for j in edge.skips)
                i = option.members[-1] + 1
        return partition, call.score - score


def structure(members, strand, inverted):
    direct = [member for member in members if member.strand == strand]
    if inverted:
        return "inverted_5prime"
    end3 = (direct[-1] if strand == "+" else direct[0]).wear3 <= 45
    end5 = (direct[0] if strand == "+" else direct[-1]).five
    if end3 and end5:
        return "full_consensus_span"
    return "3prime_anchored" if end3 else "partial"


def make_writers(out):
    schemas = {
        "elements": "id chrom start end strand structure tier n_fragments rm_ids score margin end_start end_end tsd tail_length age_group",
        "membership": "id chrom rm_row rm_id start end fragment_strand role model c_start c_end frame",
        "evidence": "chrom left_row right_row type decision score raw_gap peeled_bp consensus_gap model_support realign_row realign_offset realign_model realign_matches_of_90",
        "alternatives": "id chrom margin members alternative_members",
        "relations": "chrom parent_id child_id child_type",
    }
    writers = {}
    for name, columns in schemas.items():
        handle = (out / f"{name}.tsv").open("w")
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns.split())
        writers[name] = (handle, writer)
    return writers


def write_calls(engine, calls, parents, writers):
    emit = {key: writer.writerow for key, (_, writer) in writers.items()}
    fs = engine.fragments
    selected_edges = set()
    counts = Counter()
    chrom = engine.chrom
    for call in calls:
        members = [fs[i] for i in call.members]
        a, b = members[0], members[-1]
        identifier = f"LP1:{chrom}:{a.row}"
        inverted = any(edge.kind == "inversion" for edge in call.edges)
        kind = structure(members, call.strand, inverted)
        alternative, margin = engine.alternative(call)
        proof = call.ends
        if proof is None and len(members) > 1:
            terminal = b if call.strand == "+" else a
            if terminal.wear3 <= 45:
                proof = engine.endpoints(a.start, b.end, call.strand)
        tier = "T4" if alternative and margin <= 0.6 else ("T1" if proof else "T3")
        counts[kind] += 1
        counts[tier] += 1
        counts["joins"] += len(call.edges)
        counts["cross_id_joins"] += sum(fs[e.first].rm_id != fs[e.last].rm_id for e in call.edges)
        counts["nested_L1"] += int(call.members[0] in parents)
        counts["peeled_SINE_seams"] += sum(bool(edge.sine_ids) for edge in call.edges)
        counts["realigned_seams"] += sum(edge.support == "local_consensus_realign" for edge in call.edges)
        start, end = min(f.start for f in members), max(f.end for f in members)
        rm_ids = sorted({f.rm_id for f in members if f.rm_id}, key=int)
        age = max(members, key=lambda f: (f.length, f.repeat_score)).age
        ends = (proof.start, proof.end, proof.tsd, proof.tail) if proof else ("", "", "", "")
        emit["elements"]((identifier, chrom, start, end, call.strand, kind, tier,
                          len(members), ",".join(rm_ids), round(call.score, 4),
                          round(margin, 4) if alternative else "", *ends, age))
        corrections = {edge.projection[0]: edge.projection[1] for edge in call.edges if edge.projection}
        for fragment in members:
            shift = corrections.get(fragment.row, 0)
            frame = "local_consensus_realign" if fragment.row in corrections else fragment.frame
            emit["membership"]((identifier, chrom, fragment.row, fragment.rm_id, fragment.start,
                                fragment.end, fragment.strand,
                                "direct" if fragment.strand == call.strand else "inverted_5prime",
                                fragment.model, fragment.c_start + shift, fragment.c_end + shift, frame))
        if alternative is not None and margin <= 1.5:
            emit["alternatives"]((identifier, chrom, round(margin, 4), ",".join(str(f.row) for f in members),
                                  ";".join(",".join(map(str, group)) for group in alternative)))
        if call.members[0] in parents:
            parent = fs[parents[call.members[0]]]
            emit["relations"]((chrom, f"LP1:{chrom}:{parent.row}", identifier, "LINE/L1"))
        for edge in call.edges:
            selected_edges.add(edge)
            for sine in edge.sine_ids:
                emit["relations"]((chrom, identifier, f"RM:{chrom}:{sine}", "SINE"))
    for edges in engine.edges:
        for edge in edges:
            emit["evidence"]((chrom, fs[edge.first].row, fs[edge.last].row, edge.kind,
                              "join" if edge in selected_edges else "split", round(edge.score, 4),
                              edge.raw_gap, edge.removed, edge.consensus_gap, edge.support,
                              *(edge.projection or ("", "", "", ""))))
    return dict(counts), dict(engine.audit)


def reconstruction(args):
    args.out.mkdir(parents=True, exist_ok=True)
    calibration = json.loads(args.calibration.read_text())
    preference = {int(k): v for k, v in calibration["preference"].items()}
    aligner = None
    if args.iteration >= 3:
        from realign import SeamAligner
        aligner = SeamAligner(ROOT / "line_domain_pilot/resources")
    fasta = IndexedFasta(FASTA)
    writers = make_writers(args.out)
    summary = {"iteration": args.iteration, "chromosomes": {}}
    for chrom in DEV if args.split == "dev" else HOLDOUT:
        fragments, sines = read_set(chrom)
        engine = Reconstructor(chrom, fragments, sines, fasta, preference, args.iteration, aligner)
        calls, parents = engine.solve()
        counts, audit = write_calls(engine, calls, parents, writers)
        summary["chromosomes"][chrom] = {"rows": len(fragments), "elements": len(calls),
                                         "counts": counts, "audit": audit}
        assert sum(len(call.members) for call in calls) == len(fragments)
        print(f"{chrom}: {len(fragments):,} fragments, {len(calls):,} elements", flush=True)
        del calls, parents, engine, fragments, sines
        fasta.fetch.cache_clear()
    for handle, _ in writers.values():
        handle.close()
    (args.out / "run.json").write_text(json.dumps(summary, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser()
    commands = parser.add_subparsers(required=True)
    learn = commands.add_parser("calibrate")
    learn.add_argument("--out", type=Path, required=True)
    run = commands.add_parser("run")
    run.add_argument("--split", choices=("dev", "holdout"), required=True)
    run.add_argument("--iteration", type=int, choices=(1, 2, 3), required=True)
    run.add_argument("--calibration", type=Path, required=True)
    run.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if hasattr(args, "iteration"):
        reconstruction(args)
    else:
        values = calibrate(IndexedFasta(FASTA))
        args.out.write_text(json.dumps(values, indent=2) + "\n")


if __name__ == "__main__":
    main()
