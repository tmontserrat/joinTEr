"""Trace disagreements with the RepeatMasker ID baseline using the frozen pilot."""

from collections import Counter, defaultdict
import csv
import json
from math import log1p

from benchmark import WindowIndex
from realign import SeamAligner, identity, seed_diagonals
from reconstruct import (
    FASTA, HERE, HOLDOUT, MAX_DISTANCE, MAX_MEMBERS, ROOT,
    IndexedFasta, Reconstructor, model_support, read_set, union_length,
)

OUT = HERE / "results/failure_funnel"
FROZEN = HERE / "results/holdout_v3"
RAW = ROOT / "line_domain_pilot/results/GRCh38.primary_assembly.genome.fa.out"


def read_tsv(path):
    with path.open() as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_tsv(path, rows):
    with path.open("w") as handle:
        if rows:
            writer = csv.DictWriter(handle, list(rows[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


class TracedAligner(SeamAligner):
    last_failure = ""
    trace = False

    def project(self, model, query, known_boundary, from_end):
        result = super().project(model, query, known_boundary, from_end)
        if self.trace and result is None:
            self.last_failure = self.explain_failure(model, query, known_boundary)
        return result

    def explain_failure(self, model, query, known_boundary):
        if len(query) != 90 or "N" in query:
            return "query_length_or_N"
        if not self.models.get(model):
            return "no_Dfam_alias"
        tested_window = saw_seed = saw_qualifying_match = False
        for offset, sequence, _ in self.models[model]:
            left = max(0, known_boundary - offset - 310)
            right = min(len(sequence), known_boundary - offset + 310)
            if right - left < 90:
                continue
            tested_window = True
            for start in seed_diagonals(query[:45], sequence, left, right - 83):
                saw_seed = True
                score_a = identity(query[:45], sequence[start:start + 45])
                if score_a < 32:
                    continue
                for shift in range(-5, 6):
                    middle = start + 45 + shift
                    end = middle + 45
                    if end > right:
                        continue
                    score_b = identity(query[45:], sequence[middle:end])
                    saw_qualifying_match |= score_b >= 32 and score_a + score_b >= 69
        if saw_qualifying_match:
            return "ambiguous_placement_after_score_filter"
        if saw_seed:
            return "below_identity_threshold"
        if tested_window:
            return "no_informative_seed"
        return "no_90nt_consensus_window"


class TracedReconstructor(Reconstructor):
    def __init__(self, *args, watch):
        super().__init__(*args)
        self.watch = watch
        self.attempts = {}

    def make_edge(self, i, j, skips):
        key = i, j
        if key not in self.watch:
            return super().make_edge(i, j, skips)
        before = self.audit.copy()
        self.aligner.last_failure = ""
        self.aligner.trace = True
        try:
            edge = super().make_edge(i, j, skips)
        finally:
            self.aligner.trace = False
        reasons = tuple((self.audit - before).keys())
        self.attempts[key] = (edge, reasons, skips, self.aligner.last_failure)
        return edge


def selected_losses():
    cases = defaultdict(dict)
    for row in read_tsv(HERE / "results/holdout_audit/natural.tsv"):
        if row["method"] in {"id", "v3"}:
            key = row["chrom"], row["category"], row["target"]
            cases[key][row["method"]] = row
    losses, successful_flni, comparison = [], [], Counter()
    for (chrom, category, target), results in cases.items():
        reference, observed = results["id"], results["v3"]
        comparison[(category, reference["status"], observed["status"])] += 1
        criterion = "covered" if category.endswith("_CDS") else "exact"
        if reference["status"] == criterion and observed["status"] != criterion:
            losses.append((reference, observed))
        elif category == "L1Base_FLnI_CDS" and reference["status"] == observed["status"] == "covered":
            successful_flni.append(reference)
    return losses, successful_flni, comparison


def baseline_chain(reference, groups, fragments, fragment_lookup):
    if reference["target_rows"]:
        return tuple(sorted(fragment_lookup[int(row)] for row in reference["target_rows"].split(",")))
    members = sorted(groups[reference["element"]])
    if not reference["category"].endswith("_CDS"):
        return tuple(members)
    start, end = int(reference["start"]), int(reference["end"])
    # Use the shortest contiguous baseline chain needed to span the catalogue interval.
    candidates = []
    for l in range(len(members)):
        if fragments[members[l]].start > start + 10:
            break
        max_end = 0
        for r in range(l, len(members)):
            max_end = max(max_end, fragments[members[r]].end)
            if max_end >= end - 10:
                candidates.append((r - l, l, r))
                break
    _, l, r = min(candidates)
    return tuple(members[l:r + 1])


def prefix_suffix(paths):
    n = len(paths)
    prefix = [0.] * (n + 1)
    suffix = [0.] * (n + 1)
    for i, options in enumerate(paths):
        prefix[i + 1] = max(prefix[i + 1], prefix[i])
        for option in options:
            j = option.members[-1]
            prefix[j + 1] = max(prefix[j + 1], prefix[i] + option.score)
    for i in range(n - 1, -1, -1):
        suffix[i] = max([suffix[i + 1], *(p.score + suffix[p.members[-1] + 1] for p in paths[i])])
    assert abs(prefix[-1] - suffix[0]) < 0.000001
    return prefix, suffix


def colinear_terms(a, b, edge):
    if not edge or edge.kind != "colinear":
        return ("",) * 6
    gap = edge.raw_gap - edge.removed
    residual = gap - edge.consensus_gap
    residual_penalty = (1.1 if residual > 0 else 0.72) * log1p(abs(residual) / 18)
    gap_penalty = 0.55 * log1p(max(gap, 0) / 38)
    divergence_penalty = abs(a.div - b.div) / 4
    peel_penalty = 0.35 * bool(edge.removed)
    frame_penalty = 0.7 * (edge.support == "local_consensus_realign")
    terms = (4.1, -residual_penalty, -gap_penalty, -divergence_penalty, -peel_penalty, -frame_penalty)
    assert abs(sum(terms) - edge.score) < 0.000001
    return tuple(round(x, 6) for x in terms)


def classify(engine, i, j, candidates, prefix, suffix):
    a, b = engine.fragments[i], engine.fragments[j]
    raw_gap = b.start - a.end
    middle = range(i + 1, j)
    protected = [k for k in middle if k in engine.anchors]
    blockers = [k for k in middle if k not in engine.anchors]
    if (i, j) not in engine.attempts:
        if i in engine.anchors or j in engine.anchors:
            return "enumeration", "protected_endpoint", None, None
        if raw_gap > MAX_DISTANCE:
            return "enumeration", "raw_span_limit", None, None
        if j - i > MAX_MEMBERS:
            return "enumeration", "neighbor_limit", None, None
        if blockers:
            return "enumeration", "intervening_unprotected_LINE1", None, None
        if any(engine.fragments[k].start < a.end or engine.anchors[k].start < a.end
               or engine.anchors[k].end > b.start for k in protected):
            return "enumeration", "intervening_protected_LINE1_overlaps", None, None
        raise AssertionError((i, j, "unexplained enumeration gap"))
    edge, reasons, skips, _ = engine.attempts[i, j]
    if edge is None:
        if raw_gap < -35:
            return "enumeration", "genomic_overlap_gt_35", None, None
        if "incompatible_or_overlap" in reasons:
            if "unknown" in (a.frame, b.frame):
                reason = next((r for r in reasons if r != "incompatible_or_overlap"),
                              "unresolved_frame_ineligible_for_rescue")
            else:
                reason = "incompatible_models"
            return "representation", reason, None, None
        if "colinear_geometry" in reasons:
            removed, _ = engine.peeled(a, b, skips)
            u, v = (a, b) if a.strand == "+" else (b, a)
            hard = []
            if u.wear3 <= 35:
                hard.append("upstream_3prime_end")
            if raw_gap - removed > 500:
                hard.append("effective_genomic_gap_gt_500")
            if abs(a.div - b.div) > 13:
                hard.append("divergence_difference_gt_13")
            # Raw coordinates can only explain a geometry rejection if the edge used them.
            if model_support(a, b):
                if v.c_start <= u.c_start + 15 or v.c_end <= u.c_end + 15:
                    hard.append("consensus_nonprogression")
                if v.c_start - u.c_end < -55:
                    hard.append("consensus_overlap_gt_55")
                if v.c_start - u.c_end > 800:
                    hard.append("consensus_gap_gt_800")
            return "enumeration", "+".join(hard) or "projected_colinear_geometry", None, None
        return "enumeration", "+".join(reasons) or "other_geometry_rejection", None, None
    if not candidates:
        if edge.kind == "colinear" and edge.score <= 0:
            return "scoring", "no_positive_admissible_path", edge, None
        return "path_admissibility", "inversion_or_path_gate", edge, None
    forced = max(prefix[option.members[0]] + option.score + suffix[option.members[-1] + 1]
                 for option in candidates)
    delta = suffix[0] - forced
    assert delta >= -0.000001
    return "partition", "tie" if delta < 0.000001 else "competing_partition", edge, max(0, delta)


def index_interruptions(intervals, out):
    """Read the original .out once and keep hits overlapping the target intervals."""
    class HitWindow:
        def __init__(self, start, end, key):
            self.start, self.end, self.key = start, end, key

    by_chrom = {name: WindowIndex([HitWindow(s, e, k) for s, e, k in windows])
                for name, windows in intervals.items()}
    hits = defaultdict(list)
    with RAW.open() as handle:
        for line in handle:
            if not line.strip() or not line.lstrip()[0].isdigit():
                continue
            fields = line.split(None, 12)
            name = fields[4]
            if name not in by_chrom:
                continue
            start, end = int(fields[5]) - 1, int(fields[6])
            for window in by_chrom[name].intersect(start, end):
                lo, hi = max(start, window.start), min(end, window.end)
                if hi > lo:
                    hits[window.key].append((lo, hi, fields[10], fields[9], fields[1],
                                             start >= window.start and end <= window.end))
    for key, hit_list in hits.items():
        for lo, hi, cls, model, divergence, contained in hit_list:
            out.append(dict(seam=key, overlap_start=lo, overlap_end=hi, repeat_class=cls,
                            repeat_model=model, divergence=divergence, wholly_inside=int(contained)))
    return hits


def main():
    losses, successful_flni, transitions = selected_losses()
    calibration = json.loads((HERE / "calibration.json").read_text())["preference"]
    preference = {int(k): v for k, v in calibration.items()}
    genome = IndexedFasta(FASTA)
    aligner = TracedAligner(ROOT / "line_domain_pilot/resources")
    window_rows, seam_rows, interruptions, intervals = [], [], [], defaultdict(list)
    control_rows = []
    archived = defaultdict(dict)
    for row in read_tsv(FROZEN / "membership.tsv"):
        archived[row["chrom"]][int(row["rm_row"])] = row["id"]
    for chrom in HOLDOUT:
        fragments, sines = read_set(chrom)
        fragment_lookup = {f.row: i for i, f in enumerate(fragments)}
        groups = defaultdict(list)
        for i, fragment in enumerate(fragments):
            groups[fragment.rm_id].append(i)
        for reference in successful_flni:
            if reference["chrom"] == chrom:
                chain = baseline_chain(reference, groups, fragments, fragment_lookup)
                control_rows.append(dict(chrom=chrom, target=reference["target"],
                                         baseline_id=reference["element"], required_fragments=len(chain)))
        windows, watch = [], set()
        for reference, observed in losses:
            if reference["chrom"] != chrom:
                continue
            chain = baseline_chain(reference, groups, fragments, fragment_lookup)
            missing = [(i, j) for i, j in zip(chain, chain[1:])
                       if archived[chrom][fragments[i].row] != archived[chrom][fragments[j].row]]
            watch.update(missing)
            windows.append((reference, observed, chain, missing))
        engine = TracedReconstructor(chrom, fragments, sines, genome, preference, 3, aligner, watch=watch)
        calls, _ = engine.solve()
        actual_membership = {fragments[i].row: f"LP1:{chrom}:{fragments[call.members[0]].row}"
                             for call in calls for i in call.members}
        assert actual_membership == archived[chrom], chrom
        prefix, suffix = prefix_suffix(engine.paths)
        options = defaultdict(list)
        for paths in engine.paths:
            for path in paths:
                for edge in path.edges:
                    if (edge.first, edge.last) in watch:
                        options[edge.first, edge.last].append(path)
        for i, j in sorted(watch):
            a, b = fragments[i], fragments[j]
            key = f"{chrom}:{a.row}-{b.row}"
            stage, reason, edge, partition_delta = classify(engine, i, j, options[i, j], prefix, suffix)
            start, end = a.end, b.start
            if end > start:
                intervals[chrom].append((start, end, key))
            skipped = fragments[i + 1:j]
            terms = colinear_terms(a, b, edge)
            inversion_probes = [(strand, proof) for (left, right, strand), proof in engine.inversion_proofs.items()
                                if left <= i < j <= right] if edge and edge.kind == "inversion" else []
            inversion_probes_label = ",".join(
                f"{strand}:{'TSD+polyA' if proof else 'no_TSD+polyA'}" for strand, proof in inversion_probes)
            contained = [f for f in skipped if f.start >= a.end and f.end <= b.start]
            protected = ",".join(str(fragments[k].row) for k in (i, j) if k in engine.anchors)
            seam_rows.append(dict(
                seam=key, chrom=chrom, left_rm_row=a.row, right_rm_row=b.row, strands=a.strand+b.strand,
                stage=stage, reason=reason, left_model=a.model, right_model=b.model,
                left_frame=a.frame, right_frame=b.frame, left_div=a.div, right_div=b.div,
                raw_gap=end-start, edge_type=edge.kind if edge else "",
                peeled_bp=edge.removed if edge else "", consensus_gap=edge.consensus_gap if edge else "",
                seam_score=round(edge.score, 6) if edge else "", score_base=terms[0],
                score_residual=terms[1], score_gap=terms[2], score_divergence=terms[3],
                score_peeling=terms[4], score_realign=terms[5],
                admissible_paths=len(options[i, j]),
                forced_partition_score_loss=round(partition_delta, 6) if partition_delta is not None else "",
                realignment_detail=engine.attempts[i, j][3] if (i, j) in engine.attempts else "",
                inversion_boundary_checks=inversion_probes_label, protected_endpoints=protected,
                intervening_LINE1_rows=",".join(str(f.row) for f in skipped),
                contained_LINE1_rows=",".join(str(f.row) for f in contained),
                unprotected_intervening_LINE1_rows=",".join(str(fragments[k].row)
                                                           for k in range(i+1, j) if k not in engine.anchors)))
        for reference, observed, chain, missing in windows:
            window_rows.append(dict(chrom=chrom, category=reference["category"], target=reference["target"],
                                    start=reference["start"], end=reference["end"],
                                    baseline_id=reference["element"], baseline_status=reference["status"],
                                    pilot_status=observed["status"],
                                    baseline_rows=",".join(str(fragments[i].row) for i in chain),
                                    missing_seams=",".join(f"{chrom}:{fragments[i].row}-{fragments[j].row}"
                                                           for i, j in missing)))
    hits = index_interruptions(intervals, interruptions)
    for row in seam_rows:
        relevant = [hit for hit in hits[row["seam"]] if hit[-1]]
        row["contained_repeat_classes"] = ",".join(sorted({r[2] for r in relevant}))
        row["contained_repeat_bp"] = union_length((hit[0], hit[1]) for hit in relevant)
    write_tsv(OUT / "lost_targets.tsv", window_rows)
    write_tsv(OUT / "missing_seams.tsv", seam_rows)
    write_tsv(OUT / "gap_repeats.tsv", interruptions)
    write_tsv(OUT / "successful_flni_controls.tsv", control_rows)
    write_tsv(OUT / "benchmark_transitions.tsv", [
        dict(category=k[0], baseline_status=k[1], pilot_status=k[2], count=v)
        for k, v in sorted(transitions.items())])
    summary = dict(
        target_records=len(window_rows),
        unique_baseline_ids=len({(r["chrom"], r["baseline_id"]) for r in window_rows}),
        target_records_without_missing_seam=sum(not r["missing_seams"] for r in window_rows),
        distinct_missing_seams=len(seam_rows),
        successful_flni_records=len(control_rows),
        successful_flni_records_requiring_multiple_RM_rows=sum(r["required_fragments"] > 1
                                                                for r in control_rows),
        stage_counts=Counter(row["stage"] for row in seam_rows),
        realignment_failure_counts=Counter(row["realignment_detail"] for row in seam_rows
                                           if row["realignment_detail"]),
        reason_counts=Counter(row["reason"] for row in seam_rows))
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
