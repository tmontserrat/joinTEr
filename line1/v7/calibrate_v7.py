"""Learn v7 policies on opposite chromosome folds, with independent held-out counters."""
from collections import Counter,defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict,replace
from hashlib import sha256
from itertools import pairwise,product
import json
from math import log1p

from dev_scope import HERE,V6,DEV,FOLD_OF,PARTITIONS,read_input,read_tsv,write_tsv,v3
from settings import FOLDS
from engine_v7 import NativePolicy,GeometryPolicy,load_native,native_pair,mapped_fragments
from engine_v7 import oriented_turns,relaxed_geometry,intrinsic_base
from engine_v6 import JunctionPolicy
from calibrate_v6 import native_inversions
from calibrate_v5 import AGE_RANK,source_cases,thresholds,sample_pairs,wilson_upper
from projector import clade
from benchmark import SequenceWindow,relocate,mirror_case

NATIVE=tuple(NativePolicy(*k) for k in product((10,25,50),(3,6,9),(True,False),(True,False)))
SHORT=((75,0,0),(35,0,20),(35,4,30),(45,0,30),(45,4,40),(55,0,45),(55,10,45))
WIDE=((0,16,60),(0,16,72),(0,20,85),(0,24,105),(4,16,85),(4,20,105),
      (4,26,125),(8,24,125),(8,32,160),(14,32,160))
GEOMETRY=tuple(GeometryPolicy(*short,*wide,d) for short,wide,d in product(SHORT,WIDE,(1,2,3,4))
               if not (short[0]==75 and wide[2]==60))
NON_TWIN,SWAPPED,OPP_AGE="non_twin_polarity","junction_swapped","opposite_discordant_age"
NAT_NEG=("reverse_order","discordant_age_bin","masked_reverse_order","masked_discordant_age_bin","observed_unknown_age")
GEOM_NULL=(NON_TWIN,SWAPPED,OPP_AGE)
GEOM_POS=("native_supported","short_truth","wide_truth")

def colinear(a,b):
    if a.strand!=b.strand:
        return False
    gap=b.start-a.end
    u,d=(a,b) if a.strand=="+" else (b,a)
    c=d.c_start-u.c_end
    div=abs(a.div-b.div)
    if (not -35<=gap<=500 or not -55<=c<=800 or div>13 or u.wear3<=35
            or d.c_start<=u.c_start+15 or d.c_end<=u.c_end+15):
        return False
    residual=gap-c
    return 4.1-(1.1 if residual>0 else .72)*log1p(abs(residual)/18)-.55*log1p(max(gap,0)/38)-div/4-.7>0

def native_stats(chrom,fs,coords):
    counts=Counter()
    lookup={f.row:f for f in fs}
    positive=[]
    for r in read_tsv(PARTITIONS/chrom/"paired_alignment.tsv"):
        a,b=(lookup[int(r[k])] for k in ("left_row","right_row"))
        ref=(int(r["left_c_end"]),int(r["right_c_start"])) if a.strand=="+" else (
             int(r["right_c_end"]),int(r["left_c_start"]))
        positive.append((a,b,ref))
    for a,b,target in positive:
        counts["paired_positive","n"]+=1
        for i,p in enumerate(NATIVE):
            if not (tips:=native_pair(a,b,coords,p)):
                continue
            tips_a,tips_b=tips
            u,d=(tips_a,tips_b) if a.strand=="+" else (tips_b,tips_a)
            counts["paired_positive",i]+=max(abs(u.end-target[0]),abs(d.start-target[1]))<=25
    negative=list(sample_pairs(fs,chrom))
    negative.extend((("masked_"+label,replace(a,frame="unknown"),b) if i%2 else
                    ("masked_"+label,a,replace(b,frame="unknown"))) for i,(label,a,b) in enumerate(tuple(negative)))
    unknown=[(sha256(f"{chrom}:{a.row}:{b.row}".encode()).digest(),a,b) for a,b in pairwise(fs)
             if a.strand==b.strand and a.rm_id!=b.rm_id and -35<=b.start-a.end<=500
             and (a.frame=="unknown" or b.frame=="unknown")
             and a.age!=b.age and a.age in AGE_RANK and b.age in AGE_RANK and clade(a.model)==clade(b.model)]
    negative.extend(("observed_unknown_age",a,b) for _,a,b in sorted(unknown)[:96])
    for label,a,b in negative:
        counts[label,"n"]+=1
        for i,p in enumerate(NATIVE):
            if (tips:=native_pair(a,b,coords,p)) and colinear(*mapped_fragments(a,b,tips)):
                counts[label,i]+=1
    return counts

def synthetic_turn(source,n,kind):
    f,window,left,right=source
    length=right-left
    split=length//2
    if kind=="short_truth":
        width=(35,42,49,55,65,70)[n%6]
        delta=(0,5,10,20,29,38)[(n//6)%6]
    else:
        width=min(split-10,450)
        delta=(65,78,90,105,120,140,160)[n%7]
    inv=window[left+split-width:left+split]
    downstream=window[left+split+delta:right]
    sequence="N"*100+v3.reverse_complement(inv)+downstream+"N"*100
    a=relocate(f,1,100,100+width,split-width,split,inverted=True)
    b=relocate(f,2,100+width,100+width+len(downstream),split+delta,length)
    if n%2:
        sequence,parts,_=mirror_case(sequence,[a,b],[])
    else:
        parts=[a,b]
    return SequenceWindow(sequence),parts

def geom_trials(chrom,fs,genome,prefs):
    templates=defaultdict(list)
    non_twin=defaultdict(list)
    canonical=set()
    for a,b in pairwise(fs):
        raw=b.start-a.end
        if a.strand==b.strand or not -12<=raw<=25 or min(a.length,b.length)<35:
            continue
        if not clade(a.model) or clade(a.model)!=clade(b.model):
            continue
        match=(tuple(sorted((a.model,b.model))),raw//8)
        if not tuple(oriented_turns(a,b)):
            non_twin[match].append((a,b,raw))
        else:
            canonical.add(match)
        if a.rm_id!=b.rm_id and a.age!=b.age and a.age in AGE_RANK and b.age in AGE_RANK:
            yield OPP_AGE,a,b,raw,None
        if (a.strand,b.strand)==("-","+") and v3.model_support(a,b):
            templates[a.model,b.model,raw//8].append((a,b,raw))
    for key in set(non_twin)&canonical:
        for a,b,g in non_twin[key]:
            yield NON_TWIN,a,b,g,None
    used=set()
    for cases in templates.values():
        cases.sort(key=lambda t:t[0].start)
        for i,(a,b,gap) in enumerate(cases):
            for shift in range(1,min(len(cases),16)):
                _,arm,_=cases[(i+len(cases)//2+shift-1)%len(cases)]
                if arm.row not in used and abs(b.start-arm.start)>=20_000:
                    used.add(arm.row)
                    yield SWAPPED,a,arm,gap,None
                    break
    for a,b,strand in native_inversions(chrom,fs):
        yield "native_supported",a,b,None,strand
    _,src=source_cases(chrom,fs,genome,prefs,40,seed=81615)
    for n,source in enumerate(src):
        for kind in GEOM_POS[1:]:
            _,(a,b)=synthetic_turn(source,n,kind)
            yield kind,a,b,None,None

def geom_stats(chrom,fs,base,genome,prefs):
    result=Counter()
    for label,a,b,gap,forced in geom_trials(chrom,fs,genome,prefs):
        features=[f for f in oriented_turns(a,b,gap) if not forced or f.strand==forced]
        result[label,"n"]+=1
        old=intrinsic_base(a,b,base,gap)
        result[label,"v6"]+=old
        if old:
            continue
        plausible=[f for f in features if f.direct_length>=75 and f.age_delta<=4
                   and f.inverted_length>=35 and -8<=f.gap<=14 and -32<=f.delta<=160]
        if plausible:
            for i,p in enumerate(GEOMETRY):
                result[label,i]+=any(relaxed_geometry(f,p,base) for f in plausible)
    return result

def record(chrom):
    fs,_=read_input(chrom)
    coords=load_native(chrom)
    raw=json.loads((V6/"calibration.json").read_text())["v6_evaluation_folds"][FOLD_OF[chrom]]
    genome=v3.IndexedFasta(v3.FASTA)
    prefs,_=thresholds()
    n=native_stats(chrom,fs,coords)
    j=geom_stats(chrom,fs,JunctionPolicy(**raw["junction"]),genome,prefs)
    print(chrom,"native controls",sum(v for (k,i),v in n.items() if i=="n"),
          "inversion controls",sum(v for (k,i),v in j.items() if i=="n"),flush=True)
    return chrom,n,j

def select_native(c):
    passing=[i for i in range(len(NATIVE)) if
             all(c[k,i]==0 for k in ("reverse_order","masked_reverse_order")) and
             all(c[k,i]<=max(1,.01*c[k,"n"]) for k in ("discordant_age_bin","masked_discordant_age_bin","observed_unknown_age"))]
    return max(passing,key=lambda i:(c["paired_positive",i],-sum(c[k,i] for k in NAT_NEG),-i),default=None)

def select_geometry(c):
    def safe(i):
        return (c[NON_TWIN,i]==0 and
                c[OPP_AGE,i]<=max(1,.002*c[OPP_AGE,"n"]) and
                c[SWAPPED,i]<=.008*c[SWAPPED,"n"] and
                wilson_upper(c[SWAPPED,i]+c[SWAPPED,"v6"],c[SWAPPED,"n"])<=.08)
    candidates=[i for i in range(len(GEOMETRY)) if safe(i)]
    return max(candidates,key=lambda i:(sum(c[k,i] for k in GEOM_POS),c["native_supported",i],
                                        -sum(c[k,i] for k in GEOM_NULL),-i),default=None)

def main():
    with ProcessPoolExecutor(max_workers=4) as pool:
        values={c:(n,j) for c,n,j in pool.map(record,DEV)}
    configs={}
    decision=[]
    heldout=[]
    grid_rows=[]
    for tested,train in (("A","B"),("B","A")):
        n,j=(sum((values[c][i] for c in FOLDS[train]),Counter()) for i in range(2))
        ni,ji=select_native(n),select_geometry(j)
        native=NATIVE[ni] if ni is not None else NativePolicy(0,-1,True)
        inv=GEOMETRY[ji] if ji is not None else GeometryPolicy(75,0,0,0,0,0,-1)
        for label,controls,table,grid in (("native",("paired_positive",*NAT_NEG),n,NATIVE),
                ("inv_geom",(*GEOM_POS,*GEOM_NULL),j,GEOMETRY)):
            for index,params in enumerate(grid):
                grid_rows.append(dict(fold=tested,rule=label,policy=json.dumps(asdict(params),separators=(",",":")),
                                      metrics=json.dumps({k:table[k,index] for k in controls},separators=(",",":"))))
        configs[tested]=dict(trained_on=train,native=asdict(native),geometry=asdict(inv))
        print(tested,configs[tested],flush=True)
        for label,grid,i,counts in (("native",NATIVE,ni,n),("inv_geom",GEOMETRY,ji,j)):
            keys=("paired_positive",*NAT_NEG) if label=="native" else (*GEOM_POS,*GEOM_NULL)
            for k in keys:
                decision.append(dict(fold=tested,trained_on=train,rule=label,control=k,
                                     n=counts[k,"n"],v6=counts[k,"v6"],added=counts[k,i]))
            for c in FOLDS[tested]:
                counts=values[c][label=="inv_geom"]
                for k in keys:
                    heldout.append(dict(chrom=c,fold=tested,rule=label,control=k,n=counts[k,"n"],
                                        v6=counts[k,"v6"],added=counts[k,i]))
    (HERE/"v7_calibration.json").write_text(json.dumps(configs,indent=2)+"\n")
    write_tsv(HERE/"results"/"training_controls.tsv",decision)
    write_tsv(HERE/"results"/"crossfit.tsv",heldout)
    write_tsv(HERE/"results"/"training_grid.tsv",grid_rows)

if __name__=="__main__":
    main()
