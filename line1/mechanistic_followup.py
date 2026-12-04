"""Read-only reconstruction diagnostics for the archived chr19–20 pilot."""

from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
from functools import lru_cache
from itertools import pairwise
import json
from math import log

from failure_funnel import baseline_chain, read_tsv, write_tsv
from realign import SeamAligner, identity, seed_diagonals
from reconstruct import (
    BASES, FASTA, HERE, HOLDOUT, ROOT, TAIL, TSD_LENGTHS, IndexedFasta,
    Reconstructor, match_ends, read_set, reverse_complement,
)

SOURCE = HERE / "results/failure_funnel"
OUT = HERE / "results/mechanistic_followup"
PARTS = {
    "L1P": ("L1HS_5end", "L1P1_orf2", "L1HS_3end"),
    "L1M": ("L1M1_5end", "L1M1_orf2", "L1MA1_3end"),
}
AGES = ("L1HS_PA3", "L1PA4_8", "L1PA9_17", "L1PB", "L1MA", "L1MB", "L1MC", "L1MD", "L1ME")
AGE_RANK = {age: index for index, age in enumerate(AGES)}


def clade(fragment):
    if fragment.model.startswith("L1M"):
        return "L1M"
    if fragment.model.startswith(("L1P", "L1HS")):
        return "L1P"
    return ""


def composites(aligner):
    parts = {name: (offset, sequence) for group in aligner.models.values()
             for offset, sequence, name in group}
    references = {}
    fasta = []
    for name, labels in PARTS.items():
        (a, left), (b, mid), (c, right) = [parts[label] for label in labels]
        assert a <= b <= a + len(left) and b <= c <= b + len(mid)
        first = (b + a + len(left)) // 2
        last = (c + b + len(mid)) // 2
        sequence = left[:first-a] + mid[first-b:last-b] + right[last-c:]
        references[name] = a, sequence
        fasta.append(f">{name} origin={a} seams={first},{last} {'+'.join(labels)}\n{sequence}\n")
    (OUT / "dfam39_composite_frames.fa").write_text("".join(fasta))
    return references


@lru_cache(maxsize=512)
def locate(query, target, use_end):
    if len(query) != 90 or "N" in query:
        return "short_or_N_query", None, None
    hits = {}
    for start in seed_diagonals(query[:45], target, 0, len(target) - 83):
        score_a = identity(query[:45], target[start:start+45])
        if score_a < 32:
            continue
        for shift in range(-5, 6):
            middle = start + 45 + shift
            end = middle + 45
            if end > len(target):
                continue
            score_b = identity(query[45:], target[middle:end])
            if score_b < 32 or score_a + score_b < 69:
                continue
            pos = end if use_end else start
            hit = score_a + score_b - abs(shift) * .35, score_a + score_b
            hits[pos] = max(hits.get(pos, hit), hit)
    if not hits:
        return "no_qualifying_alignment", None, None
    pos, best = max(hits.items(), key=lambda entry: (entry[1], -entry[0]))
    if any(hit[0] > best[0] - 4 for other, hit in hits.items() if abs(other-pos) > 12):
        return "multiple_placements", None, None
    return "unique", pos, best[1]


@dataclass(frozen=True, slots=True)
class Pair:
    chrom: str
    left: int
    right: int
    group: str
    source: str
    control: str = ""


def pair_indices(row, index):
    return index[int(row["left_rm_row"])], index[int(row["right_rm_row"])]


def choose_negatives(pairs, fragments):
    pools = defaultdict(list)
    for i, (a, b) in enumerate(pairwise(fragments)):
        if (a.strand != b.strand or a.rm_id == b.rm_id or not clade(a) or clade(a) != clade(b)
                or "unknown" in (a.frame, b.frame) or "unsplit" in (a.frame, b.frame)
                or not -35 <= b.start-a.end <= 500):
            continue
        u, v = (a, b) if a.strand == "+" else (b, a)
        match = a.strand, clade(a)
        if v.c_start < u.c_start and v.c_start - u.c_end < -55:
            pools["reverse_order", match].append(i)
        if a.age in AGE_RANK and b.age in AGE_RANK and a.age != b.age:
            pools["discordant_age_bin", match].append(i)
    chosen = []
    used = set()
    focal = {(p.left, p.right) for p in pairs}
    for group in ("reverse_order", "discordant_age_bin"):
        for pair in sorted(pairs, key=lambda row: (row.left, row.right, row.group, row.control)):
            a, b = fragments[pair.left], fragments[pair.right]
            if a.strand != b.strand or clade(a) != clade(b) or not clade(a):
                continue
            def distance(i):
                p, q = fragments[i:i+2]
                return (abs(b.start-a.end-(q.start-p.end))/100
                        + abs(log(p.length/a.length)) + abs(log(q.length/b.length))
                        + (abs(p.div-a.div)+abs(q.div-b.div))/5,
                        p.row, q.row)
            possible = [i for i in pools[group, (a.strand, clade(a))]
                        if i not in used and (i, i+1) not in focal]
            if possible:
                i = min(possible, key=distance)
                used.add(i)
                chosen.append(Pair(pair.chrom, i, i+1, group, pair.source, pair.control))
    return chosen


def project(pair, engine, references):
    a, b = engine.fragments[pair.left], engine.fragments[pair.right]
    strand = a.strand
    frame = clade(a)
    distance = b.start-a.end
    skips = [i for i in range(pair.left+1, pair.right)
             if i in engine.anchors and a.end <= engine.anchors[i].start
             and engine.anchors[i].end <= b.start]
    peeled, _ = engine.peeled(a, b, skips)
    left_state = right_state = ""
    left_pos = right_pos = left_matches = right_matches = c_gap = residual = ""
    if strand != b.strand or frame != clade(b) or not frame:
        status = "no_shared_strand_or_frame"
    else:
        u, v = (a, b) if strand == "+" else (b, a)
        genome, chrom = engine.genome, pair.chrom
        def seam_query(f, use_end):
            use_right = (strand == "+") == use_end
            start, end = (f.end-90, f.end) if use_right else (f.start, f.start+90)
            if f.length < 90:
                return ""
            query = genome.fetch(chrom, start, end)
            return query if strand == "+" else reverse_complement(query)
        origin, ref = references[frame]
        left_state, up, left_matches = locate(seam_query(u, True), ref, True)
        right_state, down, right_matches = locate(seam_query(v, False), ref, False)
        left_pos = origin+up if up is not None else ""
        right_pos = origin+down if down is not None else ""
        if up is None or down is None:
            status = "arm_placement_failed"
        else:
            c_gap = down-up
            residual = distance-peeled-c_gap
            status = "pass" if c_gap >= -55 and abs(residual) <= 85 else "inconsistent_gap"
    return dict(group=pair.group, source=pair.source, control_record=pair.control, chrom=pair.chrom,
                left_rm_row=a.row, right_rm_row=b.row, strand=strand, broad_frame=frame,
                left_age=a.age, right_age=b.age, left_div=a.div, right_div=b.div,
                left_length=a.length, right_length=b.length, raw_gap=distance, peeled_bp=peeled,
                upstream_result=left_state, downstream_result=right_state, upstream_end=left_pos,
                downstream_start=right_pos, upstream_matches=left_matches, downstream_matches=right_matches,
                consensus_gap=c_gap, gap_residual=residual, status=status)


def alias_gap(row, left, right, aligner, raw):
    upstream, downstream = (left, right) if left.strand == "+" else (right, left)
    use_end = upstream.frame == "unknown"
    fragment, mate = (upstream, downstream) if use_end else (downstream, upstream)
    anchor = mate.c_start if use_end else mate.c_end
    aliases = aligner.models[fragment.model]
    available_widths = [max(0, min(offset+len(seq), anchor+310)-max(offset, anchor-310))
                        for offset, seq, _ in aliases]
    assert max(available_widths, default=0) < 90
    to_edges = min((min(abs(anchor-offset), abs(anchor-(offset+len(seq))))
                    for offset, seq, _ in aliases), default=None)
    inside = any(offset <= anchor < offset+len(seq) for offset, seq, _ in aliases)
    return dict(seam=row["seam"], model=fragment.model, unresolved_row=fragment.row, resolved_row=mate.row,
                resolved_part=raw[mate.row]["submodel_part"], nominal_anchor=anchor,
                nominal_ORF2_span=int(2109 <= anchor < 5253),
                raw_upstream_consensus_gap=int(raw[downstream.row]["rep_start"])-1-int(raw[upstream.row]["rep_end"]),
                gap_to_nearest_alias_edge=to_edges, within_90bp_of_alias_edge=int(to_edges is not None and to_edges<=90),
                inside_an_eligible_alias=int(inside), max_eligible_v3_window=max(available_widths, default=0),
                aliases=";".join(f"{name}:{offset}-{offset+len(seq)}" for offset, seq, name in aliases))


def oriented_side(genome, chrom, boundary, start, end, strand):
    if strand == "+":
        return genome.fetch(chrom, boundary+start, boundary+end)
    return reverse_complement(genome.fetch(chrom, boundary-end, boundary-start))


def repeats_at(five, three, terminal_positions):
    found = []
    for x in range(31, 44):
        for length in TSD_LENGTHS:
            motif = five[x-length:x]
            counts = Counter(motif)
            if len(motif) != length or set(motif)-BASES or len(counts) < 3 or max(counts.values()) > .7*length:
                continue
            for y in terminal_positions:
                if motif == three[y:y+length]:
                    found.append((x-37, y-18, motif))
    return sorted(found, key=lambda hit: (-len(hit[2]), abs(hit[0])+abs(hit[1]), hit))


def scan_ends(genome, chrom, start, end, strand, extended=False):
    begin, finish = (start, end) if strand == "+" else (end, start)
    five = oriented_side(genome, chrom, begin, -37, 7, strand)
    reach = 2040 if extended else 79
    three = oriented_side(genome, chrom, finish, -18, reach, strand)
    tails = list(TAIL.finditer(three))
    local_tails = [m for m in tails if 2 <= m.start() <= 48 and m.end() < 75]
    local_joint = []
    for tail in local_tails:
        endpoints = range(tail.end()-min(4, len(tail[0])-7), tail.end()+1)
        local_joint.extend(repeats_at(five, three[:97], endpoints))
    exact_local = repeats_at(five, three[:97], range(12, 25))
    local_any = repeats_at(five, three[:97], range(9, 75))
    farther = [m for m in tails if 49 <= m.start() <= 2018]
    distant_joint, controls = [], Counter()
    if extended:
        for tail in farther:
            endpoints = range(tail.end()-min(4, len(tail[0])-7), tail.end()+1)
            for x, y, motif in repeats_at(five, three, endpoints):
                distant_joint.append((tail.start()-18, len(tail[0]), x, y, motif))
            for shift in (-140, -80, 80, 140):
                shifted = oriented_side(genome, chrom, begin, -37+shift, 7+shift, strand)
                controls[str(shift)] += bool(repeats_at(shifted, three, endpoints))
    return dict(
        local_polyA=";".join(f"{m.start()-18}:{len(m[0])}" for m in local_tails),
        all_polyA_in_fetched_local_window=";".join(f"{m.start()-18}:{len(m[0])}" for m in tails if m.end()<=97),
        local_TSD_at_boundary=";".join(f"{x}:{y}:{m}" for x,y,m in exact_local),
        local_TSD_any_permitted_tail_end=";".join(f"{x}:{y}:{m}" for x,y,m in local_any),
        local_joint_matches=";".join(f"{x}:{y}:{m}" for x,y,m in local_joint),
        distal_polyA=";".join(f"{m.start()-18}:{len(m[0])}" for m in farther),
        distal_joint=distant_joint, shifted_distal_counts=dict(controls),
        five_flank=five, three_local_flank=three[:97])


def repeats_from_table():
    matches = defaultdict(list)
    for raw in read_tsv(SOURCE/"gap_repeats.tsv"):
        matches[raw["seam"]].append(raw)
    return matches


def compare_age(child, outer):
    if child.model == outer.model:
        return 0, "same_subfamily"
    if child.age in AGE_RANK and outer.age in AGE_RANK:
        difference = AGE_RANK[child.age]-AGE_RANK[outer.age]
        return (difference > 0)-(difference < 0), "ordered_age_bin"
    if clade(child) and clade(outer) and clade(child) != clade(outer):
        return -1 if clade(child) == "L1P" else 1, "major_clade"
    return None, "unresolved_age_bin"


def age_contrast(child, a, b):
    left, left_basis = compare_age(child,a)
    right, right_basis = compare_age(child,b)
    if left == right == -1:
        label = "younger_than_both"
    elif left == right == 1:
        label = "older_than_both"
    elif left == right == 0:
        label = "same_bin_as_both"
    elif left is None or right is None:
        label = "partially_ordered" if left is not None or right is not None else "unresolved_age_bin"
    else:
        label = "between_or_same_as_one"
    return label, f"{left}:{left_basis};{right}:{right_basis}"


def blocker_details(row, engine, fragments, index, ids, raw, repeats):
    a, b = (fragments[i] for i in pair_indices(row, index))
    middle_rows = [int(token) for token in row["unprotected_intervening_LINE1_rows"].split(",") if token]
    contained_rows = {int(token) for token in row["contained_LINE1_rows"].split(",") if token}
    rows = []
    for key in middle_rows:
        i = index[key]
        f = fragments[i]
        group = ids[f.rm_id]
        left_overlap = max(0,min(a.end,f.end)-max(a.start,f.start))
        right_overlap = max(0,min(b.end,f.end)-max(b.start,f.start))
        length, occupied = f.length, max(0, min(b.start, f.end)-max(a.end,f.start))
        # Individual eligibility drives the frozen peeler; group size describes a possible child.
        eligibility = []
        if f.wear3 > 45:
            eligibility.append("3prime_wear_gt_45")
        if f.length < 150:
            eligibility.append("span_lt_150")
        if f.div > 20:
            eligibility.append("divergence_gt_20")
        if f.frame == "unknown":
            eligibility.append("unresolved_frame")
        signals = scan_ends(engine.genome, row["chrom"], f.start, f.end, f.strand)
        assert not match_ends(engine.genome, row["chrom"], f.start, f.end, f.strand, engine.preference) or eligibility
        if not eligibility:
            eligibility.append("joint_TSD_polyA_not_detected")
        geometry = ("contained" if key in contained_rows else
                    "edge_overlap_le_35" if 0 < max(left_overlap,right_overlap) <= 35 and occupied > 0
                    and f.start >= a.start and f.end <= b.end else "extends_or_larger_overlap")
        contrast, contrast_basis = age_contrast(f,a,b)
        rows.append(dict(
            seam=row["seam"], case_group="contained" if contained_rows else "overlap_or_extending",
            blocking_row=key, row_start=f.start, row_end=f.end, length=length, geometry=geometry,
            bp_in_raw_gap=occupied, left_outer_overlap=left_overlap, right_outer_overlap=right_overlap,
            rm_overlap_flag=raw[key]["overlap_flag"], row_strand=f.strand,
            outer_strands=a.strand+b.strand, model=f.model, age=f.age,
            left_model=a.model, right_model=b.model, left_age=a.age, right_age=b.age,
            age_contrast=contrast, age_contrast_basis=contrast_basis,
            divergence=f.div, left_div=a.div, right_div=b.div,
            rm_id=f.rm_id, rm_id_rows=len(group), rm_id_rows_inside_gap=sum(
                a.end <= member.start and member.end <= b.start for member in group),
            shares_outer_id=int(f.rm_id in (a.rm_id,b.rm_id)), first_row_anchor_blocker=eligibility[0],
            all_row_anchor_blockers=";".join(eligibility), eligible_3prime_wear=f.wear3,
            local_polyA=signals["local_polyA"], local_TSD_near_end=signals["local_TSD_at_boundary"],
            local_joint=signals["local_joint_matches"],
            original_gap_classes=";".join(sorted({hit["repeat_class"] for hit in repeats[row["seam"]]}))))
    group_rows = []
    for identifier in dict.fromkeys(r["rm_id"] for r in rows):
        group = ids[identifier]
        start = min(f.start for f in group)
        end = max(f.end for f in group)
        # The least-worn 3′ fragment sets the orientation for a descriptive group check.
        strand = min(group, key=lambda f: (f.wear3, -f.length, f.row)).strand
        signals = scan_ends(engine.genome, row["chrom"], start, end, strand)
        group_rows.append(dict(
            seam=row["seam"], case_group=rows[0]["case_group"], rm_id=identifier,
            rm_rows=",".join(str(f.row) for f in group), n_rows=len(group),
            span_start=start, span_end=end, span_inside_gap=int(a.end <= start and end <= b.start),
            member_strands="".join(f.strand for f in group), tested_strand=strand,
            local_polyA=signals["local_polyA"], local_TSD_near_end=signals["local_TSD_at_boundary"],
            local_joint=signals["local_joint_matches"]))
    return rows, group_rows


def inversion_details(row, engine, index, repeats):
    a, b = (engine.fragments[i] for i in pair_indices(row,index))
    strand = row["inversion_boundary_checks"].split(":")[0]
    signals = scan_ends(engine.genome, row["chrom"], a.start, b.end, strand, True)
    assert bool(signals["local_joint_matches"]) == bool(match_ends(
        engine.genome, row["chrom"], a.start, b.end, strand, engine.preference))
    result = dict(seam=row["seam"], chrom=row["chrom"], left=a.start, right=b.end, strand=strand,
                  seam_score=row["seam_score"], original_repeat_classes=";".join(sorted(
                      {item["repeat_class"] for item in repeats[row["seam"]]})), **signals)
    result["distal_joint"] = ";".join(":".join(map(str,item)) for item in signals["distal_joint"])
    result["shifted_distal_counts"] = json.dumps(signals["shifted_distal_counts"], sort_keys=True)
    return result, signals["distal_joint"]


def main():
    missing = list(read_tsv(SOURCE/"missing_seams.tsv"))
    controls = [row for row in read_tsv(SOURCE/"successful_flni_controls.tsv")
                if int(row["required_fragments"]) > 1]
    natural = {(r["chrom"],r["target"]):r for r in read_tsv(HERE/"results/holdout_audit/natural.tsv")
               if r["method"] == "id" and r["category"] == "L1Base_FLnI_CDS"}
    memberships = {(r["chrom"],int(r["rm_row"])):r["id"]
                   for r in read_tsv(HERE/"results/holdout_v3/membership.tsv")}
    elements = {r["id"]:(r["structure"],r["tier"])
                for r in read_tsv(HERE/"results/holdout_v3/elements.tsv")}
    loss_rows = list(read_tsv(SOURCE/"lost_targets.tsv"))
    repeats = repeats_from_table()
    aligner = SeamAligner(ROOT/"line_domain_pilot/resources")
    references = composites(aligner)
    genome = IndexedFasta(FASTA)
    preference = {int(k):v for k,v in json.loads((HERE/"calibration.json").read_text())["preference"].items()}
    projections, gaps, blockers, blocker_groups, inversions = [], [], [], [], []
    distal_intervals = defaultdict(list)
    for chrom in HOLDOUT:
        fragments, sines = read_set(chrom)
        index = {f.row:i for i,f in enumerate(fragments)}
        ids = defaultdict(list)
        grouped_indexes = defaultdict(list)
        for i,f in enumerate(fragments):
            ids[f.rm_id].append(f)
            grouped_indexes[f.rm_id].append(i)
        relevant = {int(token) for row in missing if row["chrom"] == chrom
                    for token in (row["left_rm_row"], row["right_rm_row"],
                                  *row["unprotected_intervening_LINE1_rows"].split(",")) if token}
        raw = {int(row["rm_row"]):row for row in read_tsv(HERE/"input"/f"{chrom}.line.tsv")
               if int(row["rm_row"]) in relevant}
        engine = Reconstructor(chrom, fragments, sines, genome, preference, 3, aligner)
        engine.find_anchors()
        pairs = []
        for row in missing:
            if row["chrom"] != chrom:
                continue
            i,j = pair_indices(row,index)
            if row["realignment_detail"] == "no_90nt_consensus_window":
                pairs.append(Pair(chrom,i,j,"missing_window",row["seam"]))
                gaps.append(alias_gap(row,fragments[i],fragments[j],aligner,raw))
            if row["reason"] == "intervening_unprotected_LINE1":
                records, groups = blocker_details(row,engine,fragments,index,ids,raw,repeats)
                blockers.extend(records)
                for group in groups:
                    owners = sorted({memberships[chrom,int(row)] for row in group["rm_rows"].split(",")})
                    group["frozen_elements"] = ";".join(owners)
                    group["frozen_structure_and_tier"] = ";".join("/".join(elements[owner]) for owner in owners)
                blocker_groups.extend(groups)
            if row["reason"] == "inversion_or_path_gate":
                assert any(row["seam"] in target["missing_seams"].split(",")
                           and target["category"] == "outgroup_empty_multi" for target in loss_rows)
                inverse, distal = inversion_details(row,engine,index,repeats)
                inversions.append(inverse)
                for start, size, shift, end, motif in distal:
                    origin = inverse["right"] if inverse["strand"] == "+" else inverse["left"]
                    lo, hi = (origin,origin+end) if inverse["strand"] == "+" else (origin-end,origin)
                    distal_intervals[chrom].append((lo,hi,row["seam"],start,end,motif))
        for control in controls:
            if control["chrom"] != chrom:
                continue
            ref = natural[chrom,control["target"]]
            chain = baseline_chain(ref,grouped_indexes,fragments,index)
            assert len(chain) == int(control["required_fragments"])
            for i,j in pairwise(chain):
                label = f"{chrom}:{fragments[i].row}-{fragments[j].row}"
                pairs.append(Pair(chrom,i,j,"positive_FLnI",label,control["target"]))
        targets = [*pairs,*choose_negatives(pairs,fragments)]
        for pair in targets:
            result = project(pair, engine, references)
            result["same_frozen_element"] = int(memberships[chrom,result["left_rm_row"]] ==
                                                memberships[chrom,result["right_rm_row"]])
            projections.append(result)
    write_tsv(OUT/"common_frame_projection.tsv",projections)
    write_tsv(OUT/"split_model_windows.tsv",gaps)
    write_tsv(OUT/"inversion_boundaries.tsv",inversions)
    write_tsv(OUT/"intervening_LINE1.tsv",blockers)
    write_tsv(OUT/"intervening_LINE1_groups.tsv",blocker_groups)
    if distal_intervals:
        scan_distal_repeats(distal_intervals)
    summary = dict(projection_counts={group:dict(Counter(p["status"] for p in projections if p["group"] == group))
                                      for group in dict.fromkeys(p["group"] for p in projections)},
                   missing_windows=len(gaps), positive_records=len(controls),
                   positive_records_all_pass=sum(all(p["status"] == "pass" for p in projections
                                                     if p["group"] == "positive_FLnI" and p["chrom"] == c["chrom"]
                                                     and p["control_record"] == c["target"]) for c in controls),
                   missing_windows_in_nominal_ORF2=sum(row["nominal_ORF2_span"] for row in gaps),
                   missing_windows_within_90_of_edge=sum(row["within_90bp_of_alias_edge"] for row in gaps),
                   blocker_seam_counts={group:len({r["seam"] for r in blockers if r["case_group"] == group})
                                        for group in ("contained","overlap_or_extending")},
                   distal_matches=sum(len(rows) for rows in distal_intervals.values()))
    assert len(gaps) == 21 and len(controls) == 8 and len(inversions) == 2
    assert summary["blocker_seam_counts"] == {"contained":8,"overlap_or_extending":5}
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2),flush=True)


def scan_distal_repeats(intervals):
    from failure_funnel import RAW
    hits = []
    with RAW.open() as handle:
        for line in handle:
            fields = line.split(None, 12)
            if len(fields) < 11 or not fields[0].isdigit() or fields[4] not in intervals:
                continue
            start,end = int(fields[5])-1,int(fields[6])
            for low,high,seam,tail_start,tail_end,motif in intervals[fields[4]]:
                bp = max(0,min(end,high)-max(start,low))
                if bp:
                    hits.append(dict(seam=seam,tail_start=tail_start,tail_end=tail_end,tsd=motif,
                                     repeat_start=start,repeat_end=end,overlapping_bp=bp,
                                     repeat=fields[9],repeat_class=fields[10]))
    write_tsv(OUT/"distal_repeat_context.tsv",hits)


if __name__ == "__main__":
    main()
