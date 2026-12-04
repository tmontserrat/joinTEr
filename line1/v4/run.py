"""Exercise a development configuration and write reproducible ablation counts."""
import argparse
from collections import Counter,defaultdict
import csv
from dataclasses import asdict,replace
from itertools import pairwise
import json
from pathlib import Path
import random
from time import perf_counter

from settings import DEV,FOLD_OF,HERE,SMOKE,V3
from engine import Aligner,Reconstructor,SUITE,Switches,flagged_rows,read_input,v3
from boundary import Policy
from benchmark import (SequenceWindow,WindowIndex,assess,baseline,catalogue_targets,make_case,
                       predictions,source_body)
from failure_funnel import baseline_chain,write_tsv
from mechanistic_followup import AGE_RANK


SCENARIOS = ("fragmented","frame_unresolved","inverted","nested_L1","nested_SINE",
             "independent_tandem","independent_opposite","inversion_flank_decoy","nested_inversion")


def inversion_child(window,fs):
    parent = next(f for f in fs if f.row==3)
    midpoint=(parent.start+parent.end)//2
    if parent.strand=="+":
        start,end=parent.start,midpoint
        left=replace(parent,end=midpoint)
        right=replace(parent,row=4,start=midpoint,c_end=parent.c_end)
    else:
        start,end=midpoint,parent.end
        left=replace(parent,start=midpoint)
        right=replace(parent,row=4,end=midpoint,c_end=parent.c_end)
    cut=parent.c_start+round((parent.c_end-parent.c_start)/2)
    reverse=replace(left,c_end=cut,wear3=parent.wear3+parent.c_end-cut,
                    strand="-" if parent.strand=="+" else "+")
    direct=replace(right,c_start=cut,five=False)
    sequence=window.sequence
    output=sorted([f for f in fs if f.row!=3]+[reverse,direct],key=lambda f:f.start)
    return SequenceWindow(sequence[:start]+v3.reverse_complement(sequence[start:end])+sequence[end:]),output


def simulate(chrom,fragments,genome,preference,switches,policy,aligner):
    rng=random.Random(21412+int(chrom.removeprefix("chr"))*507)
    fs=[f for f in fragments if f.length>=850 and f.wear3<=35 and f.div<=12
        and f.frame not in {"unknown","unsplit"}]
    rng.shuffle(fs)
    sources=[]
    for f in fs:
        proof=v3.match_ends(genome,chrom,f.start,f.end,f.strand,preference)
        if proof:
            sources.append((f,*source_body(genome,chrom,f,proof)))
        if len(sources)==80:
            break
    tally=Counter()
    for index,source in enumerate(sources):
        child=sources[(index+3)%len(sources)]
        for case in SCENARIOS:
            window,rows,sines,expected=make_case("nested_L1" if case=="nested_inversion" else case,
                                                source,child,rng,index%2==0)
            if case=="nested_inversion":
                window,rows=inversion_child(window,rows)
                expected=((1,2),(3,4))
            engine=Reconstructor(chrom,rows,sines,window,preference,switches,policy,aligner)
            calls,parents=engine.solve()
            actual={frozenset(rows[i].row for i in call.members) for call in calls}
            correct=actual=={frozenset(g) for g in expected}
            if case in {"nested_L1","nested_inversion"}:
                correct=correct and len(parents)==1
            tally[case,"n"]+=1
            tally[case,"correct"]+=correct
    return [dict(chrom=chrom,fold=FOLD_OF[chrom],scenario=case,n=tally[case,"n"],
                 correct=tally[case,"correct"]) for case in SCENARIOS]


def native_proxies(chrom,fragments,calls,engine):
    owner={i:k for k,call in enumerate(calls) for i in call.members}
    audit=Counter()
    for i,(a,b) in enumerate(pairwise(fragments)):
        if (a.strand!=b.strand or a.rm_id==b.rm_id or not -35<=b.start-a.end<=500
                or "unknown" in (a.frame,b.frame)):
            continue
        u,d=(a,b) if a.strand=="+" else (b,a)
        strata=[]
        if v3.model_support(a,b) and d.c_start < u.c_start and d.c_start-u.c_end < -55:
            strata.append("reverse_order")
        if a.age in AGE_RANK and b.age in AGE_RANK and a.age!=b.age:
            strata.append("discordant_age_bin")
        for tag in strata:
            audit[tag,"n"]+=1
            audit[tag,"coassigned"]+=owner[i]==owner[i+1]
    return [dict(chrom=chrom,fold=FOLD_OF[chrom],null=label,n=audit[label,"n"],
                 coassigned=audit[label,"coassigned"]) for label in ("reverse_order","discordant_age_bin")]


def row_class(target,ref,groups,fragments,index,raw_index):
    status,key,*_=ref
    if status=="covered" and target.category.endswith("_CDS"):
        chain=baseline_chain({"target_rows":"","category":target.category,"element":key,
                              "start":target.start,"end":target.end},groups,fragments,index)
        n=len(chain)
    elif status=="exact":
        n=len(groups[key])
    else:
        n=sum(f.strand==target.strand for f in raw_index.intersect(target.start,target.end))
    return "multifragment" if n>1 else "single_row" if n else "no_rows"


def assess_catalogues(chrom,fragments,path):
    methods = {label:WindowIndex(baseline(fragments,label)) for label in ("row","id","id_strand")}
    methods["LINEpedia"] = WindowIndex(predictions(path,chrom,fragments))
    groups=defaultdict(list)
    index={f.row:i for i,f in enumerate(fragments)}
    raw_index=WindowIndex(fragments)
    for i,f in enumerate(fragments):
        groups[f.rm_id].append(i)
    counts=Counter()
    for target in catalogue_targets(chrom):
        overlapping={label:idx.intersect(target.start,target.end) for label,idx in methods.items()}
        assessments={label:assess(target,elems,()) for label,elems in overlapping.items()}
        burden=row_class(target,assessments["id"],groups,fragments,index,raw_index)
        for label,answer in assessments.items():
            counts[target.category,burden,label,answer[0]] += 1
    return [dict(chrom=chrom,fold=FOLD_OF[chrom],catalogue=cat,row_burden=rows,method=method,
                 status=status,n=n) for (cat,rows,method,status),n in sorted(counts.items())]


def execute(args):
    out = HERE/args.output
    out.mkdir(parents=True,exist_ok=True)
    chroms=SMOKE if args.smoke else DEV
    fold_values=json.loads((HERE/("smoke_calibration.json" if args.smoke else "calibration.json")).read_text())
    policies={key:Policy(**entry["policy"]) for key,entry in fold_values["evaluation_folds"].items()}
    if args.smoke and args.exercise_boundary:
        policies={key:Policy(3,5,12) for key in policies}
    strict=json.loads((V3/"calibration.json").read_text())
    preference={int(k):x for k,x in strict["preference"].items()}
    genome=v3.IndexedFasta(v3.FASTA)
    switches=SUITE[args.configuration] if args.configuration else Switches(
        args.enable_orf2_alias_rescue,args.enable_element_level_peeling,args.enable_relaxed_inversion_boundary)
    run=dict(configuration=args.configuration or "custom",switches=asdict(switches),chromosomes={})
    simulations,proxies,catalogue,diagnostics=[],[],[],[]
    for chrom in chroms:
        begin=perf_counter()
        folder=out/chrom
        folder.mkdir(exist_ok=True)
        fragments,sines=read_input(chrom)
        aligner=Aligner(switches.enable_orf2_alias_rescue,trace=True)
        policy=policies[FOLD_OF[chrom]]
        flags=flagged_rows(chrom) if switches.enable_element_level_peeling else ()
        engine=Reconstructor(chrom,fragments,sines,genome,preference,switches,policy,aligner,flags)
        calls,parents=engine.solve()
        diagnostics.extend(dict(chrom=chrom,fold=FOLD_OF[chrom],reason=why,n=n)
                           for why,n in sorted(aligner.failures.items()))
        diagnostics.append(dict(chrom=chrom,fold=FOLD_OF[chrom],reason="realignment_discontinuous",
                                n=engine.audit["realignment_discontinuous"]))
        writers=v3.make_writers(folder)
        with (folder/"rule_evidence.tsv").open("w") as handle:
            rw=csv.writer(handle,delimiter="\t",lineterminator="\n")
            rw.writerow("element chrom rule spacer tail tsd delta5 delta3".split())
            from engine import write_calls
            counts,audit=write_calls(engine,calls,parents,writers,rw)
        for handle,_ in writers.values():
            handle.close()
        reconstruction_seconds=perf_counter()-begin
        assigned=[i for c in calls for i in c.members]
        assert len(assigned)==len(set(assigned))==len(fragments)
        proxies.extend(native_proxies(chrom,fragments,calls,engine))
        catalogue.extend(assess_catalogues(chrom,fragments,folder))
        simulations.extend(simulate(chrom,fragments,genome,preference,switches,policy,aligner))
        run["chromosomes"][chrom]=dict(rows=len(fragments),elements=len(calls),counts=counts,audit=audit,
                                       reconstruction_seconds=round(reconstruction_seconds,3),
                                       chromosome_seconds=round(perf_counter()-begin,3))
        print(chrom,len(fragments),"rows",len(calls),"elements",flush=True)
        del calls,parents,engine,fragments,sines
        v3.IndexedFasta.fetch.cache_clear()
        # The frozen projector's LRU keys include the per-chromosome aligner.
        from realign import SeamAligner
        SeamAligner.project.cache_clear()
    for name,rows in (("simulations",simulations),("native_nulls",proxies),("catalogues",catalogue),
                      ("realignment_diagnostics",diagnostics)):
        write_tsv(out/f"{name}.tsv",rows)
    (out/"run.json").write_text(json.dumps(run,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--configuration",choices=tuple(SUITE))
    parser.add_argument("--output",required=True)
    parser.add_argument("--smoke",action="store_true")
    parser.add_argument("--exercise-boundary",action="store_true")
    for name in Switches.__dataclass_fields__:
        parser.add_argument("--"+name.replace("_","-"),action="store_true")
    execute(parser.parse_args())
