"""Check partition invariants and attach existing LINEpedia domain evidence."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path

from reconstruct import DEV, HOLDOUT, ROOT, read_fragments


def rows(path):
    with path.open() as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def audit(path, chromosomes):
    expected = {(chrom, str(f.row)): f for chrom in chromosomes for f in read_fragments(chrom)}
    elements = {r["id"]: r for r in rows(path / "elements.tsv")}
    members = {}
    by_element = Counter()
    orientation = {}
    for row in rows(path / "membership.tsv"):
        key = row["chrom"], row["rm_row"]
        assert key in expected and key not in members, key
        assert row["fragment_strand"] == expected[key].strand, key
        identifier = row["id"]
        element = elements[identifier]
        assert element["chrom"] == row["chrom"], key
        assert int(element["start"]) <= int(row["start"]) < int(row["end"]) <= int(element["end"]), key
        members[key] = row["id"]
        by_element[identifier] += 1
        orientation.setdefault(identifier, []).append(row["fragment_strand"])
    assert expected.keys() == members.keys()
    assert elements.keys() == by_element.keys()
    for identifier, record in elements.items():
        assert by_element[identifier] == int(record["n_fragments"])
        signs = orientation[identifier]
        if record["structure"] == "inverted_5prime":
            assert signs[0] == "-" and signs[-1] == "+"
            assert sum(a != b for a, b in zip(signs, signs[1:])) == 1
            assert record["tsd"] and (
                record["strand"] == "+" and signs[-1] == "+" or
                record["strand"] == "-" and signs[0] == "-"
            )
        else:
            assert all(sign == record["strand"] for sign in signs)
    joins = Counter()
    for row in rows(path / "evidence.tsv"):
        if row["decision"] != "join":
            continue
        left = members[row["chrom"], row["left_row"]]
        right = members[row["chrom"], row["right_row"]]
        assert left == right
        joins[left] += 1
    assert all(joins[key] == n - 1 for key, n in by_element.items())
    alternative = {r["id"] for r in rows(path / "alternatives.tsv")}
    assert all(r["id"] in alternative for r in elements.values() if r["tier"] == "T4")
    for relation in rows(path / "relations.tsv"):
        if relation["child_type"] == "LINE/L1":
            parent, child = (elements[relation[key]] for key in ("parent_id", "child_id"))
            assert int(parent["start"]) < int(child["start"]) < int(child["end"]) < int(parent["end"])
    return members, elements


def annotate(path, members, elements):
    source = ROOT / "line_domain_phase2/results/domains_nobias/best_per_fragment.tsv"
    source_columns = ("fragment_id", "rm_row", "chrom", "strand", "evidence_class",
                      "profile", "profile_acc", "domain_type", "c_E", "coverage", "frame_split")
    hits = 0
    supported = set()
    with (path / "domain_evidence.tsv").open("w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("element_id", "orientation_relative_to_element", *source_columns))
        for hit in rows(source):
            identifier = members.get((hit["chrom"], hit["rm_row"]))
            if identifier and hit["pass_primary"] == "True":
                orientation = "direct" if elements[identifier]["strand"] == hit["strand"] else "inverted"
                writer.writerow((identifier, orientation, *(hit[key] for key in source_columns)))
                hits += 1
                supported.add(identifier)
    return {"domain_evidence_rows": hits, "elements_with_domain_evidence": len(supported)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--split", choices=("dev", "holdout"), required=True)
    parser.add_argument("--path", type=Path, action="append", required=True)
    parser.add_argument("--annotate", action="store_true")
    args = parser.parse_args()
    chromosomes = DEV if args.split == "dev" else HOLDOUT
    for path in args.path:
        members, elements = audit(path, chromosomes)
        result = {"validated_fragments": len(members), "validated_elements": len(elements)}
        if args.annotate:
            result.update(annotate(path, members, elements))
        (path / "verification.json").write_text(json.dumps(result, indent=2) + "\n")
        print(path, result, flush=True)


if __name__ == "__main__":
    main()
