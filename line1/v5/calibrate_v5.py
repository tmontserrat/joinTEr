"""Cross-fit two generic v5 rule policies on disjoint dev chromosomes."""
import argparse
from collections import Counter
from dataclasses import asdict,replace
import hashlib
from itertools import pairwise,product
import json
from math import sqrt
import random

from v5_engine import HERE,V4,Options,GapPolicy,Reconstructor,V4_SUITE,v3
from projector import AlignmentPolicy,CommonProjector,accepted,clade
from engine import Aligner,read_input
from settings import DEV,FOLDS,FOLD_OF,SMOKE,V3
from boundary import Policy
from benchmark import make_case,source_body,SequenceWindow
from mechanistic_followup import AGE_RANK

ALIGN_GRID=tuple(AlignmentPolicy(*x) for x in product((.65,.75,.85),(.70,.77,.83),(.08,.16)))
GAP_GRID=tuple(GapPolicy(*x) for x in product((20,40,60),(3,5)))


def thresholds(smoke=False):
    raw=json.loads((V3/"calibration.json").read_text())
    pref={int(k):v for k,v in raw["preference"].items()}
    old=json.loads((V4/"calibration.json").read_text())
    locked={fold:Policy(**row["policy"]) for fold,row in old["evaluation_folds"].items()}
    if smoke:
        path=V4/"smoke_calibration.json"
        values=json.loads(path.read_text())
        locked={fold:Policy(**row["policy"]) for fold,row in values["evaluation_folds"].items()}
    return pref,locked


def sample_pairs(fragments,chrom):
    groups={"reverse_order":[],"discordant_age_bin":[]}
    for a,b in pairwise(fragments):
        if (a.strand!=b.strand or a.rm_id==b.rm_id or not -35<=b.start-a.end<=500
                or min(a.length,b.length)<55 or not clade(a.model) or clade(a.model)!=clade(b.model)
                or "unknown" in (a.frame,b.frame) or "unsplit" in (a.frame,b.frame)):
            continue
        u,d=(a,b) if a.strand=="+" else (b,a)
        key=hashlib.sha256(f"{chrom}:{a.row}:{b.row}".encode()).digest()
        if v3.model_support(a,b) and d.c_start<u.c_start and d.c_start-u.c_end < -55:
            groups["reverse_order"].append((key,a,b))
        if a.age in AGE_RANK and b.age in AGE_RANK and a.age!=b.age:
            groups["discordant_age_bin"].append((key,a,b))
    for label,rows in groups.items():
        for _,a,b in sorted(rows)[:48]:
            yield label,a,b


def source_cases(chrom,fragments,genome,preference,limit,seed=21412):
    rng=random.Random(seed+int(chrom.removeprefix("chr"))*507)
    seed_rows=[f for f in fragments if f.length>=850 and f.wear3<=35 and f.div<=12
               and f.frame not in {"unknown","unsplit"}]
    rng.shuffle(seed_rows)
    found=[]
    for f in seed_rows:
        proof=v3.match_ends(genome,chrom,f.start,f.end,f.strand,preference)
        if proof:
            found.append((f,*source_body(genome,chrom,f,proof)))
        if len(found)==limit:
            break
    return rng,found


def weak_nest(chrom,source,child,rng,mode):
    window,rows,sines,expected=make_case("nested_L1",source,child,rng)
    middle=next(f for f in rows if f.row==3)
    sequence=window.sequence
    if mode=="weak_opposite":
        a,b=middle.start,middle.end
        sequence=sequence[:a]+v3.reverse_complement(sequence[a:b])+sequence[b:]
        alternative=replace(middle,strand="-" if middle.strand=="+" else "+")
    else:
        cut=middle.start if middle.strand=="+" else middle.end
        a,b=(cut-37,cut+7) if middle.strand=="+" else (cut-7,cut+37)
        sequence=sequence[:a]+"N"*(b-a)+sequence[b:]
        alternative=replace(middle,div=max(0,min(f.div for f in rows if f.row!=3)-6))
    corrected=[alternative if f.row==3 else f for f in rows]
    return SequenceWindow(sequence),corrected,sines,expected


def alignment_probe(chrom,a,b,sequence,projector,preference,boundary):
    up,down=(a,b) if a.strand=="+" else (b,a)
    pair=projector.pair(sequence,chrom,up,down)
    result=[]
    if pair:
        test=Reconstructor(chrom,[a,b],[],sequence,preference,V4_SUITE["v4"],boundary,
                           options=Options(True,False),projector=projector)
        edge=test.score_in_frame(0,1,(),pair)
        if edge and edge.score>0:
            result=[i for i,p in enumerate(ALIGN_GRID) if all(accepted(x,p) for x in pair[1:])]
    return result


def record_chrom(chrom,genome,projector,old,preference,boundary,smoke):
    fragments,_=read_input(chrom)
    rng,source=source_cases(chrom,fragments,genome,preference,8 if smoke else 28,701)
    counts=Counter()
    for category,a,b in sample_pairs(fragments,chrom):
        candidates=alignment_probe(chrom,a,b,genome,projector,preference,boundary)
        counts["align",category,"n"]+=1
        for i in candidates:
            counts["align",category,i]+=1
    for i,a in enumerate(source):
        b=source[(i+3)%len(source)]
        artificial,arms,_,_=make_case("frame_unresolved",a,b,rng)
        for label in ("one_unresolved","both_unresolved","short_unresolved"):
            same=[replace(f,frame="unknown") if label!="one_unresolved" else f for f in arms]
            if label=="short_unresolved":
                f=next(x for x in same if x.row==1)
                trim=max(0,f.length-90)
                if f.strand=="+":
                    f=replace(f,start=f.start+trim,c_start=f.c_start+trim)
                else:
                    f=replace(f,end=f.end-trim,c_start=f.c_start+trim)
                same=[f if x.row==1 else x for x in same]
            eligible=alignment_probe(chrom,*same,artificial,projector,preference,boundary)
            counts["align",label,"n"]+=1
            for k in eligible:
                counts["align",label,k]+=1
        for label in ("weak_opposite","weak_younger","independent_tandem"):
            example=make_case(label,a,b,rng) if label=="independent_tandem" else weak_nest(chrom,a,b,rng,label)
            window,rows,sines,expected=example
            truth={frozenset(g) for g in expected}
            counts["peel",label,"n"]+=1
            for k,policy in enumerate(GAP_GRID):
                engine=Reconstructor(chrom,rows,sines,window,preference,V4_SUITE["v4"],boundary,
                                     aligner=old,options=Options(False,True),gap_policy=policy)
                calls,parents=engine.solve()
                correct={frozenset(rows[i].row for i in c.members) for c in calls}==truth
                if label!="independent_tandem":
                    correct=correct and len(parents)==1
                counts["peel",label,k]+=correct
    print(chrom, "calibration samples",sum(v for k,v in counts.items() if k[2]=="n"),flush=True)
    return counts


def wilson_upper(hit,count):
    if not count:
        return 1
    p=hit/count
    z=1.95996398454
    return (p+z*z/(2*count)+z*sqrt(p*(1-p)/count+z*z/(4*count*count)))/(1+z*z/count)


ALIGN_LABELS=("one_unresolved","both_unresolved","short_unresolved","reverse_order","discordant_age_bin")
GAP_LABELS=("weak_opposite","weak_younger","independent_tandem")


def select(data):
    def qualifies(i):
        return all(data["align",tag,"n"] and
                   data["align",tag,i]/data["align",tag,"n"]<=.01 and
                   wilson_upper(data["align",tag,i],data["align",tag,"n"])<=.05 for tag in ALIGN_LABELS[-2:])
    accepted_align=[(sum(data["align",name,i] for name in ALIGN_LABELS[:3]),
                     -sum(data["align",name,i] for name in ALIGN_LABELS[-2:]),
                     p.coverage,p.identity,p.uniqueness,i) for i,p in enumerate(ALIGN_GRID) if qualifies(i)]
    accepted_peel=[(sum(data["peel",name,i] for name in GAP_LABELS[:2]),
                    -p.residual,p.younger,i) for i,p in enumerate(GAP_GRID)
                   if data["peel","independent_tandem",i]==data["peel","independent_tandem","n"]]
    return max(accepted_align)[-1] if accepted_align and max(accepted_align)[0] else None,(
        max(accepted_peel)[-1] if accepted_peel and max(accepted_peel)[0] else None)


def view(data,ap,gp):
    return {rule:{tag:{"pass":data[rule,tag,i] if i is not None else 0,"n":data[rule,tag,"n"]}
                  for tag in tags} for rule,i,tags in (("align",ap,ALIGN_LABELS),("peel",gp,GAP_LABELS))}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--smoke",action="store_true")
    args=parser.parse_args()
    preferred,boundary=thresholds()
    genome=v3.IndexedFasta(v3.FASTA)
    previous=Aligner(True)
    projector=CommonProjector()
    chroms=SMOKE if args.smoke else DEV
    records={}
    for chrom in chroms:
        records[chrom]=record_chrom(chrom,genome,projector,previous,preferred,boundary[FOLD_OF[chrom]],args.smoke)
        projector.cache.clear()
        v3.IndexedFasta.fetch.cache_clear()
    result={"evaluation_folds":{}}
    for fold,other in (("A","B"),("B","A")):
        train=sum((records[c] for c in FOLDS[other] if c in records),Counter())
        test=sum((records[c] for c in FOLDS[fold] if c in records),Counter())
        alignment,peeling=select(train)
        ap=ALIGN_GRID[alignment] if alignment is not None else AlignmentPolicy(enabled=False)
        gp=GAP_GRID[peeling] if peeling is not None else GapPolicy(weak_children=False)
        result["evaluation_folds"][fold]=dict(trained_on=other,alignment_policy=asdict(ap),gap_policy=asdict(gp),
                                               training=view(train,alignment,peeling),
                                               evaluation=view(test,alignment,peeling),
                                               grid_training={
                                                   "alignment":[dict(policy=asdict(p),counts=view(train,i,None)["align"]) for i,p in enumerate(ALIGN_GRID)],
                                                   "peeling":[dict(policy=asdict(p),counts=view(train,None,i)["peel"]) for i,p in enumerate(GAP_GRID)]})
    (HERE/("smoke_calibration.json" if args.smoke else "calibration.json")).write_text(
        json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
