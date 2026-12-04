"""Test subfamily-local ORF2 coverage using the original v3 projector."""

from collections import Counter, defaultdict
import copy
from itertools import takewhile
import json

from failure_funnel import read_tsv, write_tsv
from realign import SeamAligner
from reconstruct import BASES, FASTA, HERE, HOLDOUT, ROOT, IndexedFasta, Reconstructor, read_fragments, reverse_complement

SOURCE = HERE / "results/mechanistic_followup/common_frame_projection.tsv"
OUT = HERE / "results/orf2_alias_probe"


def clade(model):
    if model.startswith(("L1P", "L1HS")):
        return "L1P"
    if model.startswith("L1M"):
        return "L1M"
    return ""


def consensus_overlap(candidate, native):
    offset, seq, _ = candidate
    total = same = 0
    for start, other, name in native:
        if "_5end" not in name and "_3end" not in name:
            continue
        left = max(start, offset)
        right = min(start + len(other), offset + len(seq))
        if right <= left:
            continue
        for a,b in zip(seq[left-offset:right-offset],other[left-start:right-start]):
            if a in BASES and b in BASES:
                total += 1
                same += a == b
    return (same / total if total else -1, total)


def orf2_for(model, native, models):
    family = clade(model)
    default = {"L1P":"L1P1_orf2", "L1M":"L1M1_orf2"}.get(family)
    eligible = [x for name,x in models.items() if name.endswith("_orf2") and clade(name) == family]
    if not eligible:
        return None, "no_same_clade_ORF2"
    def rank(component):
        stem = component[2].removesuffix("_orf2")
        prefix = len(list(takewhile(lambda p:p[0] == p[1],zip(stem,model))))
        overlap, length = consensus_overlap(component,native)
        return (-int(stem == model), -prefix, -overlap, -length, component[2] != default, component[2])
    chosen = min(eligible,key=rank)
    prefix = chosen[2].removesuffix("_orf2")
    rule = "exact_stem" if prefix == model else "subfamily_prefix" if len(prefix) > 3 and model.startswith(prefix) else "same_clade_overlap"
    return chosen,rule


def probe_aligner(old, model_names):
    pieces = {name:(offset,sequence,name) for group in old.models.values()
              for offset,sequence,name in group}
    new = copy.copy(old)
    new.models = defaultdict(list,{k:list(v) for k,v in old.models.items()})
    selection = {}
    for name in sorted(model_names):
        chosen,rule = orf2_for(name,old.models[name],pieces)
        if chosen and chosen not in new.models[name]:
            new.models[name].append(chosen)
        selection[name] = dict(model=name,orf2_component=chosen[2] if chosen else "",
                               selection_rule=rule,
                               original_aliases=";".join(v[2] for v in old.models[name]))
    write_tsv(OUT/"orf2_alias_selection.tsv",list(selection.values()))
    return new,selection


def seam_query(genome, chrom, row, from_end):
    if row.length < 90:
        return ""
    right = (row.strand == "+") == from_end
    start,end = (row.end-90,row.end) if right else (row.start,row.start+90)
    bases = genome.fetch(chrom,start,end)
    return bases if row.strand == "+" else reverse_complement(bases)


def probe_pair(source, a, b, genome, aligner):
    assert a.strand == b.strand
    up,down = (a,b) if a.strand == "+" else (b,a)
    # A resolved arm uses its own coordinate. The unresolved arm uses its mate.
    up_anchor = up.c_end if up.frame != "unknown" else down.c_start
    down_anchor = down.c_start if down.frame != "unknown" else up.c_end
    p = None if up.frame == down.frame == "unknown" else aligner.project(
        up.model,seam_query(genome,source["chrom"],up,True),up_anchor,True)
    q = None if up.frame == down.frame == "unknown" else aligner.project(
        down.model,seam_query(genome,source["chrom"],down,False),down_anchor,False)
    gap = int(source["raw_gap"])-int(source["peeled_bp"])
    status = "no_arm_placement"
    c_gap = residual = ""
    if p and q:
        c_gap = q[0]-p[0]
        residual = gap-c_gap
        status = "pass" if c_gap >= -55 and abs(residual) <= 85 else "inconsistent_gap"
    elif p or q:
        status = "one_arm_only"
    return p,q,c_gap,residual,status,up,down,gap


def main():
    sources = list(read_tsv(SOURCE))
    assert Counter(r["group"] for r in sources) == {"missing_window":21,"positive_FLnI":9,
                                                     "reverse_order":30,"discordant_age_bin":30}
    fragments = {}
    for chrom in HOLDOUT:
        keep = {int(r[k]) for r in sources if r["chrom"] == chrom for k in ("left_rm_row","right_rm_row")}
        fragments[chrom] = {f.row:f for f in read_fragments(chrom) if f.row in keep}
    genome = IndexedFasta(FASTA)
    original = SeamAligner(ROOT/"line_domain_pilot/resources")
    added,selection = probe_aligner(original,{f.model for fs in fragments.values() for f in fs.values()})
    per_pair = []
    for source in sources:
        chrom = source["chrom"]
        a,b = (fragments[chrom][int(source[key])] for key in ("left_rm_row","right_rm_row"))
        base = {k:source[k] for k in ("group","source","control_record","chrom","left_rm_row","right_rm_row",
                                      "raw_gap","peeled_bp")}
        for label,aligner in (("original_aliases",original),("with_ORF2",added)):
            p,q,c_gap,residual,status,up,down,gap = probe_pair(source,a,b,genome,aligner)
            rescue = None
            if source["group"] == "missing_window":
                engine = Reconstructor(chrom,[],[],genome,{},3,aligner)
                rescue = engine.realign(up,down,gap)
            per_pair.append(dict(**base,mode=label,upstream_model=up.model,downstream_model=down.model,
                                 upstream_chosen_ORF2=selection[up.model]["orf2_component"],
                                 downstream_chosen_ORF2=selection[down.model]["orf2_component"],
                                 upstream_placement=":".join(map(str,p)) if p else "",
                                 downstream_placement=":".join(map(str,q)) if q else "",
                                 consensus_gap=c_gap,gap_residual=residual,status=status,
                                 exact_v3_one_sided_rescue=":".join(map(str,rescue)) if rescue else ""))
    write_tsv(OUT/"pair_placements.tsv",per_pair)
    summary = []
    for mode in ("original_aliases","with_ORF2"):
        for group in ("missing_window","positive_FLnI","reverse_order","discordant_age_bin"):
            rows = [r for r in per_pair if r["mode"] == mode and r["group"] == group]
            positive = defaultdict(list)
            for row in rows:
                if group == "positive_FLnI":
                    positive[row["chrom"],row["control_record"]].append(row["status"] == "pass")
            summary.append(dict(mode=mode,group=group,pairs=len(rows),
                                both_arms_placed=sum(r["status"] in {"pass","inconsistent_gap"} for r in rows),
                                gap_consistent=sum(r["status"] == "pass" for r in rows),
                                positive_records=len(positive),
                                positive_records_all_pass=sum(all(x) for x in positive.values()),
                                exact_v3_one_sided_rescues=sum(bool(r["exact_v3_one_sided_rescue"]) for r in rows)))
    write_tsv(OUT/"summary.tsv",summary)
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2),flush=True)


if __name__ == "__main__":
    main()
