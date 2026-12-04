from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
from itertools import pairwise
import json
from math import isfinite
import shutil
from time import perf_counter

from produce import CHROMS, FOLDS, OUT, PRIORS, frozen, routes, v3, write_json
from verify import safe_path

TABLES = ("elements", "membership", "evidence", "alternatives", "relations")
TIERS = ("T1", "T2", "T3", "T4")
STRUCTURES = ("full_consensus_span", "3prime_anchored", "partial", "inverted_5prime")

def read_table(folder, name, optional=False):
    path = safe_path(folder / f"{name}.tsv")
    if optional and not path.is_file():
        return
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Invalid TSV row in {path}:{reader.line_num}")
            yield row

def check_chrom(chrom, folder, problems):
    issues = Counter()
    def check(condition, code, item=""):
        if not condition:
            issues[code] += 1
            problems.writerow((chrom, code, item))

    v3.HERE = safe_path(routes(chrom)[0])
    fragments, sines = v3.read_set(chrom)
    by_row = {f.row: f for f in fragments}
    report = json.loads((folder / "run.json").read_text())
    check(report["policy_fold"] == FOLDS[chrom] and report["switches"] == frozen.POLICY["default_switches"],
          "run_policy")
    check(len(fragments) == len(by_row) == report["rows"], "source_fragment_count")
    elements = {}
    for element in read_table(folder, "elements"):
        eid = element["id"]
        check(eid not in elements and element["chrom"] == chrom and not element["rm_ids"], "element_identity", eid)
        elements[eid] = element
    check(len(elements) == report["elements"], "element_count")

    members = defaultdict(list)
    owners = {}
    for row in read_table(folder, "membership"):
        rid, eid = int(row["rm_row"]), row["id"]
        frag = by_row.get(rid)
        check(rid not in owners and eid in elements and row["chrom"] == chrom
              and not row["rm_id"] and frag is not None, "membership_identity", rid)
        if frag is not None:
            check((int(row["start"]), int(row["end"]), row["fragment_strand"], row["model"])
                  == (frag.start, frag.end, frag.strand, frag.model), "membership_coordinates", rid)
        owners[rid] = eid
        members[eid].append(row)
    check(owners.keys() == by_row.keys(), "membership_coverage")

    alternatives, traceable = {}, set()
    for row in read_table(folder, "alternatives"):
        eid = row["id"]
        check(eid not in alternatives and eid in elements and row["chrom"] == chrom, "alternative_identity", eid)
        ids = [int(value) for value in row["members"].split(",")]
        groups = [[int(value) for value in group.split(",")] for group in row["alternative_members"].split(";")]
        flat = [rid for group in groups for rid in group]
        is_traceable = (isfinite(float(row["margin"])) and ids == [int(r["rm_row"]) for r in members[eid]]
                        and len(set(flat)) == len(flat) and set(ids) <= set(flat) <= by_row.keys())
        check(is_traceable, "alternative_trace", eid)
        if is_traceable:
            traceable.add(eid)
        alternatives[eid] = groups

    junction = {r["id"] for r in read_table(folder, "junction_only")}
    rule = {r["id"]: r["rule"] for r in read_table(folder, "v8_evidence", optional=True)}
    seams = {}
    tally = Counter()
    for eid, element in elements.items():
        rows = members[eid]
        tier, kind, strand = (element[k] for k in ("tier", "structure", "strand"))
        n = int(element["n_fragments"])
        check(tier in TIERS and kind in STRUCTURES and strand in {"+", "-"}, "element_classification", eid)
        check(len(rows) == n > 0, "element_member_count", eid)
        if not rows:
            continue
        ids = [int(r["rm_row"]) for r in rows]
        parts = [by_row[rid] for rid in ids]
        check(eid == f"LP1:{chrom}:{ids[0]}" and parts == sorted(parts, key=lambda f: (f.start, f.end, f.row)),
              "element_membership_order", eid)
        check((int(element["start"]), int(element["end"])) ==
              (min(f.start for f in parts), max(f.end for f in parts)), "element_bounds", eid)
        strands = [f.strand for f in parts]
        is_mixed = len(set(strands)) > 1
        is_inverted = kind == "inverted_5prime"
        check(not is_mixed or is_inverted, "mixed_strand_non_inversion", eid)
        if is_inverted:
            check(strands[0] == "-" and strands[-1] == "+" and
                  sum(a != b for a, b in pairwise(strands)) == 1, "inversion_strand_order", eid)
            check(bool(element["tsd"] or eid in junction or eid in rule), "inversion_support", eid)
        check(all(row["role"] == ("direct" if f.strand == strand else "inverted_5prime")
                  for row, f in zip(rows, parts)), "member_roles", eid)
        if tier == "T4":
            check(eid in traceable, "untraceable_T4", eid)
            tally["T4_same_alternative_membership"] += alternatives.get(eid) == [ids]
        if rule.get(eid) == "anchored_unknown_frame_inversion":
            groups = alternatives.get(eid, [])
            check(tier == "T4" and is_inverted and len(groups) >= 2
                  and all(set(group) != set(ids) for group in groups), "switch6_split_alternative", eid)
        for a, b in pairwise(parts):
            seams[a.row, b.row] = "colinear" if a.strand == b.strand else "inversion"
        tally[tier, kind, "multi" if n > 1 else "single"] += 1

    seen = set()
    for row in read_table(folder, "evidence"):
        pair = (int(row["left_row"]), int(row["right_row"]))
        check(row["chrom"] == chrom and all(r in by_row for r in pair)
              and row["decision"] in {"join", "split"}, "evidence_identity", pair)
        if row["decision"] != "join":
            continue
        check(pair not in seen and row["type"] == seams.get(pair), "joined_seam", pair)
        seen.add(pair)
        if row["type"] == "colinear":
            left, right = pair
            a, b = by_row[left], by_row[right]
            if a.strand == "-":
                a, b = b, a
            if row["model_support"] in {"same_model", "shared_submodel"} and v3.model_support(a, b):
                check(not (b.c_start < a.c_start and b.c_start - a.c_end < -55),
                      "reverse_order_unprojected_join", pair)
    check(seen == seams.keys(), "missing_selected_seam")
    for a, b in pairwise(fragments):
        if a.strand != b.strand or not -35 <= b.start - a.end <= 500 or not v3.model_support(a, b):
            continue
        up, down = (a, b) if a.strand == "+" else (b, a)
        if down.c_start < up.c_start and down.c_start - up.c_end < -55:
            tally["reverse_order_candidates"] += 1
            check(owners.get(a.row) != owners.get(b.row), "reverse_order_consensus_merge", (a.row, b.row))

    other_evidence = Counter(
        (r["element"], r["annotation"], r["class"])
        for r in read_table(folder, "non_l1_peeling")
    )
    sine_ids = {f"RM:{chrom}:{key}" for _, _, key in sines}
    links, consumed = Counter(), Counter()
    for row in read_table(folder, "relations"):
        pid, cid, kind = (row[k] for k in ("parent_id", "child_id", "child_type"))
        check(row["chrom"] == chrom and pid in elements and pid != cid, "peeling_parent", (pid, cid))
        if kind == "LINE/L1":
            child, parent = elements.get(cid), elements.get(pid)
            check(child is not None and parent is not None and
                  int(parent["start"]) <= int(child["start"]) < int(child["end"]) <= int(parent["end"]),
                  "peeling_L1_child", (pid, cid))
        elif kind == "SINE" and cid.startswith("RM:"):
            check(cid in sine_ids, "peeling_SINE_child", (pid, cid))
        else:
            consumed[pid, cid, kind] += 1
        links[kind] += 1
    check(consumed == other_evidence, "peeling_annotation_trace")
    check(links["LINE/L1"] == report["counts"].get("nested_L1", 0), "peeling_L1_count")
    check(sum(links.values()) >= links["LINE/L1"], "peeling_total")
    for tier in TIERS:
        check(sum(tally[tier, kind, n] for kind in STRUCTURES for n in ("single", "multi"))
              == report["counts"].get(tier, 0), "tier_count", tier)
    check(sum(tally[tier, "inverted_5prime", n] for tier in TIERS for n in ("single", "multi"))
          == report["counts"].get("inverted_5prime", 0), "inversion_count")
    return tally, links, issues

def merge():
    for table in TABLES:
        output = OUT / f"{table}.tsv"
        pending = output.with_suffix(".pending")
        header = None
        with pending.open("wb") as stream:
            for chrom in CHROMS:
                with (OUT / "chromosomes" / chrom / f"{table}.tsv").open("rb") as shard:
                    current = shard.readline()
                    if header is None:
                        header = current
                        stream.write(header)
                    if current != header or not current:
                        raise ValueError(f"Header mismatch: {table}, {chrom}")
                    shutil.copyfileobj(shard, stream, length=1024 * 1024)
        pending.replace(output)

def audit(folder_for, chromosomes):
    by_chromosome, totals, links, issues = {}, Counter(), Counter(), Counter()
    with (OUT / "structural_violations.tsv").open("w") as stream:
        problems = csv.writer(stream, delimiter="\t", lineterminator="\n")
        problems.writerow(("chrom", "check", "item"))
        for chrom in chromosomes:
            folder = folder_for(chrom)
            assert (folder / "DONE").is_file()
            tally, child_types, violations = check_chrom(chrom, folder, problems)
            run = json.loads((folder / "run.json").read_text())
            by_chromosome[chrom] = {
                "fragments": run["rows"], "elements": run["elements"],
                "reverse_order_candidates": tally["reverse_order_candidates"],
                "T4_same_alternative_membership": tally["T4_same_alternative_membership"],
                "peeling_links": dict(child_types), "violations": dict(violations),
                "tier_structure_and_fragment_count": {
                    "|".join(key): value for key, value in tally.items() if isinstance(key, tuple)
                },
            }
            totals.update(tally)
            links.update(child_types)
            issues.update(violations)
            print(chrom, dict(violations), flush=True)
    return by_chromosome, totals, links, issues

def main():
    start = perf_counter()
    by_chromosome, totals, links, issues = audit(lambda c: OUT / "chromosomes" / c, CHROMS)
    merge()
    write_json(OUT / "structural_audit.json", {
        "chromosomes": by_chromosome,
        "reverse_order_candidates": totals["reverse_order_candidates"],
        "T4_same_alternative_membership": totals["T4_same_alternative_membership"],
        "violations": dict(issues), "peeling_links": dict(links),
        "tier_structure_and_fragment_count": {
            "|".join(key): value for key, value in totals.items() if isinstance(key, tuple)
        },
        "merge_and_audit_seconds": round(perf_counter()-start, 3),
    })
    print("Genome-wide structural violations:", dict(issues), flush=True)

if __name__ == "__main__":
    main()
