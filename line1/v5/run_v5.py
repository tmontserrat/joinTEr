"""Run a switch configuration on one authorized scope and retain v4-compatible tables."""
import argparse
from collections import Counter
from dataclasses import asdict,replace
import csv
import json
from time import perf_counter

from v5_engine import Annotations,GapPolicy,HERE,Options,Reconstructor,Repeat,SUITE,V4,V4_SUITE,v3
from projector import AlignmentPolicy,CommonProjector
from calibrate_v5 import source_cases,thresholds,weak_nest
from engine import Aligner,flagged_rows,read_input,write_calls
from settings import DEV,FOLD_OF,SMOKE
from failure_funnel import read_tsv,write_tsv
from benchmark import make_case
from realign import SeamAligner
import run as previous_run


class MembershipWriter:
    def __init__(self,writer,projected):
        self.writer=writer
        self.projected=projected

    def writerow(self,row):
        row=list(row)
        if (f:=self.projected.get(row[2])) is not None:
            row[9:12]=[f.c_start,f.c_end,f"paired_gapped:{f.model}"]
        self.writer.writerow(row)


def project_outputs(engine,calls,writers):
    adjusted={}
    for call in calls:
        for edge in call.edges:
            stored=engine.projections.get(edge)
            if not stored:
                continue
            for p in stored[:2]:
                if p.row not in adjusted:
                    adjusted[p.row]=p
                    continue
                before=adjusted[p.row]
                # The two sides of a shared row can supply its two facing coordinates.
                start,end=(before.c_start,p.c_end) if p.strand=="+" else (p.c_start,before.c_end)
                if before.model==p.model and start<end:
                    adjusted[p.row]=replace(p,c_end=end,c_start=start)
    handle,original=writers["membership"]
    return {**writers,"membership":(handle,MembershipWriter(original,adjusted))}


def load_annot(chrom):
    with (HERE/"non_l1"/f"{chrom}.tsv").open() as handle:
        return Annotations(Repeat(int(a),int(b),kind,source)
                           for a,b,kind,source in (line.rstrip("\n").split("\t") for line in handle))


def controls(chrom,fs,genome,prefs,old,options,ap,gp,boundary,projector):
    archived=previous_run.Reconstructor
    def factory(*args,**kwargs):
        return Reconstructor(*args,options=options,projector=projector,
                             align_policy=ap,gap_policy=gp,**kwargs)
    previous_run.Reconstructor=factory
    try:
        common=previous_run.simulate(chrom,fs,genome,prefs,V4_SUITE["v4"],boundary,old)
    finally:
        previous_run.Reconstructor=archived
    rng,sources=source_cases(chrom,fs,genome,prefs,80)
    extra=Counter()
    for k,source in enumerate(sources):
        child=sources[(k+3)%len(sources)]
        for label in ("weak_opposite","weak_younger","both_unresolved"):
            if label=="both_unresolved":
                window,rows,sines,truth=make_case("frame_unresolved",source,child,rng)
                rows=[replace(f,frame="unknown") for f in rows]
            else:
                window,rows,sines,truth=weak_nest(chrom,source,child,rng,label)
            engine=factory(chrom,rows,sines,window,prefs,V4_SUITE["v4"],boundary,old)
            calls,parents=engine.solve()
            found={frozenset(rows[i].row for i in c.members) for c in calls}
            good=found=={frozenset(g) for g in truth}
            if label!="both_unresolved":
                good=good and len(parents)==1
            extra[label,"correct"]+=good
            extra[label,"n"]+=1
    return common+[dict(chrom=chrom,fold=FOLD_OF[chrom],scenario=label,n=extra[label,"n"],
                        correct=extra[label,"correct"]) for label in
                   ("weak_opposite","weak_younger","both_unresolved")]


def test_protection(chrom,new):
    def strict_rows(folder):
        elements={r["id"]:r for r in read_tsv(folder/"elements.tsv")
                  if r["tier"]=="T1" and int(r["n_fragments"])>1}
        members=Counter()
        for row in read_tsv(folder/"membership.tsv"):
            if row["id"] in elements:
                members[row["id"],row["rm_row"]]+=1
        return elements,members
    reference,old_members=strict_rows(V4/"results/v4"/chrom)
    current,new_members=strict_rows(new)
    not_preserved={key for key,_ in old_members-new_members}
    preserved=sum(key not in not_preserved and key in current and all(
        before[f]==current[key][f] for f in ("n_fragments","end_start","end_end","tsd"))
                  for key,before in reference.items())
    return dict(chrom=chrom,all=len(reference),preserved=preserved)


def execute(args):
    out=HERE/args.output
    out.mkdir(parents=True,exist_ok=True)
    chroms=SMOKE if args.smoke else DEV
    options=SUITE[args.configuration] if args.configuration else Options(
        args.enable_single_consensus_realigner,args.enable_generalized_gap_peeling)
    raw=json.loads((HERE/("smoke_calibration.json" if args.smoke else "calibration.json")).read_text())
    pref,boundary=thresholds()
    genome=v3.IndexedFasta(v3.FASTA)
    projector=CommonProjector()
    run=dict(configuration=args.configuration or "custom",switches=asdict(options),chromosomes={})
    catalogue,sim,proxies,retention=[],[],[],[]
    for chrom in chroms:
        begin=perf_counter()
        cache_path=HERE/"projection_cache"/("smoke" if args.smoke else "development")/f"{chrom}.json.gz"
        if options.enable_single_consensus_realigner:
            projector.load(cache_path)
        cache_start=len(projector.cache)
        fold=FOLD_OF[chrom]
        choice=raw["evaluation_folds"][fold]
        ap=AlignmentPolicy(**choice["alignment_policy"])
        gp=GapPolicy(**choice["gap_policy"])
        if args.smoke and not ap.enabled and options.enable_single_consensus_realigner:
            ap=AlignmentPolicy()
        fs,sines=read_input(chrom)
        old=Aligner(True)
        flags=flagged_rows(chrom)
        engine=Reconstructor(chrom,fs,sines,genome,pref,V4_SUITE["v4"],boundary[fold],old,flags,
                             options=options,projector=projector,align_policy=ap,gap_policy=gp,
                             annotations=load_annot(chrom) if options.enable_generalized_gap_peeling else None)
        calls,parents=engine.solve()
        folder=out/chrom
        folder.mkdir(exist_ok=True)
        writers=v3.make_writers(folder)
        from contextlib import ExitStack
        with ExitStack() as stack:
            def output(filename,header):
                handle=stack.enter_context((folder/filename).open("w"))
                obj=csv.writer(handle,delimiter="\t",lineterminator="\n")
                obj.writerow(header.split())
                return obj
            rules=output("rule_evidence.tsv","element chrom rule spacer tail tsd delta5 delta3")
            extras=output("non_l1_peeling.tsv","element chrom start end class annotation")
            projections=output("paired_alignment.tsv","element chrom left_row right_row frame left_c_start left_c_end right_c_start right_c_end up_coverage down_coverage up_identity down_identity up_unique down_unique")
            counts,audit=write_calls(engine,calls,parents,project_outputs(engine,calls,writers),rules)
            for call in calls:
                identifier=f"LP1:{chrom}:{fs[call.members[0]].row}"
                for edge in call.edges:
                    for region in engine.extras.get(edge,()):
                        extras.writerow((identifier,chrom,region.start,region.end,region.kind,region.source))
                        writers["relations"][1].writerow((chrom,identifier,region.source,region.kind))
                        engine.feature_counts["non_L1_annotations_used"]+=1
                    if picked:=engine.projections.get(edge):
                        a,b,u,d=picked
                        projections.writerow((identifier,chrom,a.row,b.row,a.model,a.c_start,a.c_end,
                                              b.c_start,b.c_end,u.coverage,d.coverage,u.identity,d.identity,
                                              u.uniqueness,d.uniqueness))
                        engine.feature_counts["paired_alignment_selected"]+=1
        for handle,_ in writers.values():
            handle.close()
        reconstruction=perf_counter()-begin
        proxies.extend(previous_run.native_proxies(chrom,fs,calls,engine))
        catalogue.extend(previous_run.assess_catalogues(chrom,fs,folder))
        retention.append(test_protection(chrom,folder))
        sim.extend(controls(chrom,fs,genome,pref,old,options,ap,gp,boundary[fold],projector))
        if options.enable_single_consensus_realigner:
            projector.save(cache_path)
        run["chromosomes"][chrom]=dict(rows=len(fs),elements=len(calls),cached_placements_at_start=cache_start,
                                        newly_computed_placements=len(projector.cache)-cache_start,
                                        counts={**counts,**engine.feature_counts},
                                        audit=audit,reconstruction_seconds=round(reconstruction,3),
                                        chromosome_seconds=round(perf_counter()-begin,3))
        print(chrom, len(fs),"rows",len(calls),"elements",flush=True)
        del engine,calls,parents,fs,sines
        projector.cache.clear()
        SeamAligner.project.cache_clear()
        v3.IndexedFasta.fetch.cache_clear()
    for file,rows in (("simulations",sim),("catalogues",catalogue),("native_nulls",proxies),
                      ("retention",retention)):
        write_tsv(out/f"{file}.tsv",rows)
    (out/"run.json").write_text(json.dumps(run,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--configuration",choices=tuple(SUITE))
    parser.add_argument("--output",required=True)
    parser.add_argument("--smoke",action="store_true")
    for name in Options.__dataclass_fields__:
        parser.add_argument("--"+name.replace("_","-"),action="store_true")
    execute(parser.parse_args())
