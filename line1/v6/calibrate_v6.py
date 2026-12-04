"""Fit junction and alignment thresholds on the opposite development fold."""
from collections import Counter, defaultdict
from dataclasses import asdict, replace
from itertools import pairwise, product
import json
import random

from engine_v6 import (HERE, V5, IdentityPolicy, JunctionPolicy, junction_features,
                       matches, CachedProjector, identity_pair, v3)
from v5_engine import Reconstructor as V5Engine, V4_SUITE, Options as V5Options
from engine import read_input
from calibrate_v5 import thresholds, sample_pairs, source_cases, wilson_upper, AGE_RANK
from projector import AlignmentPolicy, accepted, clade
from benchmark import make_case, SequenceWindow
from failure_funnel import read_tsv, write_tsv
from settings import DEV, FOLD_OF, FOLDS

JUNCTION_GRID=tuple(JunctionPolicy(*x) for x in product((4,10,18),(4,10,16),(15,35,60),(2,4,6)))
IDENTITY_GRID=(IdentityPolicy(.83,0),)+tuple(IdentityPolicy(*x) for x in product((.73,.75),(.035,.055,.075)))
JN=("non_twin_polarity","junction_swapped","opposite_discordant_age")
AN=("reverse_order","discordant_age_bin","masked_reverse_order","masked_discordant_age_bin")
JP=("masked_boundary_native",)
AP=("aged_one_unresolved","aged_both_unresolved","young_one_unresolved")

def native_inversions(chrom,fs):
    path=V5/"results/v5"/chrom
    row_key={f.row:f for f in fs}
    orientations={r["id"]:r["strand"] for r in read_tsv(path/"elements.tsv")
                  if r["structure"]=="inverted_5prime" and r["tsd"]}
    owner={int(r["rm_row"]):r["id"] for r in read_tsv(path/"membership.tsv") if r["id"] in orientations}
    for r in read_tsv(path/"evidence.tsv"):
        left,right=(int(r[k]) for k in ("left_row","right_row"))
        if r["type"]=="inversion" and r["decision"]=="join" and left in owner:
            yield row_key[left],row_key[right],orientations[owner[left]]

def measure_junction(chrom,fs):
    trials=[]
    templates=defaultdict(list)
    negatives=defaultdict(list)
    marked=defaultdict(list)
    for left,right in pairwise(fs):
        gap=right.start-left.end
        if left.strand==right.strand or not -12<=gap<=25 or min(left.length,right.length)<75:
            continue
        if not clade(left.model) or clade(left.model)!=clade(right.model):
            continue
        group=(tuple(sorted((left.model,right.model))),gap//8)
        raw=tuple(junction_features(left,right,gap))
        if not raw:
            negatives[group].append((left,right))
        else:
            marked[group].append((left,right))
        if (left.rm_id!=right.rm_id and left.age!=right.age
                and left.age in AGE_RANK and right.age in AGE_RANK):
            trials.append((JN[2],left,right,gap,None))
        if (left.strand,right.strand)==("-","+") and v3.model_support(left,right):
            templates[left.model,right.model,gap//8].append((left,right,gap))
    for group,cases in negatives.items():
        # Match an available candidate's model pair and measured distance band.
        if group in marked:
            trials.extend((JN[0],left,right,None,None) for left,right in cases)
    used=set()
    for cases in templates.values():
        cases.sort(key=lambda trio:trio[0].start)
        for i,(left,right,gap) in enumerate(cases):
            # Prefer a deterministic rotating partner disjoint in genomic space.
            for shift in range(1,min(len(cases),16)):
                j=(i+len(cases)//2+shift-1)%len(cases)
                swap=cases[j][1]
                if swap.row not in used and abs(right.start-swap.start)>=20_000:
                    used.add(swap.row)
                    trials.append((JN[1],left,swap,gap,None))
                    break
    for left,right,strand in native_inversions(chrom,fs):
        trials.append((JP[0],left,right,None,strand))
    result=Counter()
    for label,left,right,gap,strand in trials:
        features=tuple(junction_features(left,right,gap,strand))
        result[label,"n"]+=1
        for i,p in enumerate(JUNCTION_GRID):
            result[label,i]+=any(matches(f,p) for f in features)
    return result

def age_sequence(window,rows,fraction,rng):
    sequence=list(window.sequence)
    aged=[]
    for fragment in rows:
        if fraction:
            positions=rng.sample(range(fragment.start,fragment.end),round(fragment.length*fraction))
            for pos in positions:
                original=sequence[pos]
                if original in "ACGT":
                    sequence[pos]=rng.choice([base for base in "ACGT" if base!=original])
        aged.append(replace(fragment,div=fragment.div+100*fraction))
    return SequenceWindow("".join(sequence)),aged

def probe(chrom,a,b,genome,projector,pref,boundary,policy):
    u,d=(a,b) if a.strand=="+" else (b,a)
    pair=projector.pair(genome,chrom,u,d)
    if not pair:
        return [False]*len(IDENTITY_GRID)
    e=V5Engine(chrom,[a,b],[],genome,pref,V4_SUITE["v4"],boundary,
              options=V5Options(True,False)).score_in_frame(0,1,(),pair)
    if not e or e.score<=0:
        return [False]*len(IDENTITY_GRID)
    return [all(accepted(h,policy) for h in pair[1:])]+[
        identity_pair(u,d,pair[1:],policy,p) for p in IDENTITY_GRID[1:]]

def measure_alignment(chrom,fs,genome,projector,pref,boundary,policy):
    result=Counter()
    def add(label,a,b,sequence):
        passes=probe(chrom,a,b,sequence,projector,pref,boundary,policy)
        result[label,"n"]+=1
        for i,value in enumerate(passes):
            result[label,i]+=value
    for i,(label,a,b) in enumerate(sample_pairs(fs,chrom)):
        add(label,a,b,genome)
        masked=(replace(a,frame="unknown"),b) if i%2 else (a,replace(b,frame="unknown"))
        add("masked_"+label,*masked,genome)
    rng,source=source_cases(chrom,fs,genome,pref,30,seed=20771)
    for i,src in enumerate(source):
        child=source[(i+3)%len(source)]
        for label in AP:
            window,rows,_,_=make_case("frame_unresolved",src,child,rng)
            fraction=(.07,.11,.15)[i%3] if label.startswith("aged") else 0
            window,rows=age_sequence(window,rows,fraction,rng)
            if label=="aged_both_unresolved":
                rows=[replace(f,frame="unknown") for f in rows]
            add(label,*rows,window)
    return result

def acceptable(counts,label,i,rate,upper):
    n=counts[label,"n"]
    passed=counts[label,i]
    return n and passed/n<=rate and wilson_upper(passed,n)<=upper

def main():
    genomic=v3.IndexedFasta(v3.FASTA)
    projector=CachedProjector()
    pref,boundary=thresholds()
    old=json.loads((V5/"calibration.json").read_text())["evaluation_folds"]
    alignment,junction={},{}
    for chrom in DEV:
        fold=FOLD_OF[chrom]
        fragments,_=read_input(chrom)
        projector.load(HERE/"projection_cache"/"development"/f"{chrom}.json.gz")
        junction[chrom]=measure_junction(chrom,fragments)
        alignment[chrom]=measure_alignment(chrom,fragments,genomic,projector,pref,boundary[fold],
                                          AlignmentPolicy(**old[fold]["alignment_policy"]))
        print(chrom,"junction",sum(v for k,v in junction[chrom].items() if k[1]=="n"),
              "alignment",sum(v for k,v in alignment[chrom].items() if k[1]=="n"),flush=True)
        v3.IndexedFasta.fetch.cache_clear()

    report={}
    results=[]
    grid=[]
    for fold,other in (("A","B"),("B","A")):
        jtrain=sum((junction[c] for c in FOLDS[other]),Counter())
        atrain=sum((alignment[c] for c in FOLDS[other]),Counter())
        js=[i for i in range(len(JUNCTION_GRID)) if
            all(acceptable(jtrain,l,i,.05,.10) for l in JN)]
        j=max(js,key=lambda i:(jtrain[JP[0],i],-sum(jtrain[n,i] for n in JN),-i),default=None)
        choices=[i for i in range(1,len(IDENTITY_GRID)) if all(atrain[k,i]==0 for k in (AN[0],AN[2]))
                 and all(atrain[k,i]<=atrain[k,0]+1 for k in (AN[1],AN[3]))
                 and atrain[AP[2],i]>=atrain[AP[2],0]]
        a=max(choices,key=lambda i:(sum(atrain[k,i] for k in AP[:2]),-atrain[AN[1],i],-i),default=0)
        jp=JUNCTION_GRID[j] if j is not None else JunctionPolicy(0,0,0,0,False)
        for i,p in enumerate(IDENTITY_GRID):
            for label in (*AP,*AN):
                grid.append(dict(evaluation_fold=fold,training_fold=other,policy=i,
                                 hard_floor=p.hard_floor,tolerance=p.tolerance,
                                 control=label,n=atrain[label,"n"],passes=atrain[label,i]))
        report[fold]=dict(trained_on=other,identity=asdict(IDENTITY_GRID[a]),junction=asdict(jp))
        for chrom in FOLDS[fold]:
            for rule,labels,counts,k in (("junction",(*JP,*JN),junction[chrom],j),
                                         ("aligner",(*AP,*AN),alignment[chrom],a)):
                for label in labels:
                    results.append(dict(chrom=chrom,fold=fold,rule=rule,control=label,
                                        n=counts[label,"n"],passes=counts[label,k],
                                        legacy_passes=counts[label,0] if rule=="aligner" else 0))
    write_tsv(HERE/"crossfit.tsv",results)
    write_tsv(HERE/"identity_training_grid.tsv",grid)
    (HERE/"calibration.json").write_text(json.dumps(dict(evaluation_folds=old,v6_evaluation_folds=report),indent=2)+"\n")

if __name__=="__main__":
    main()
