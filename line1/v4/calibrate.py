"""Train inversion relaxations on one chromosome fold and score on the other."""
import argparse
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
import json
from math import sqrt

from settings import DEV, FOLDS, HERE, SMOKE, V3
from engine import Aligner, read_input, v3
from realign import SeamAligner
from boundary import Policy, admissible, candidates, oriented_windows, pick

GRID = [Policy(s,t,k) for s in range(4) for t,k in ((7,12),(6,12),(6,16),(5,12),(5,16))]
STRICT = Policy()
SHIFTS = (-140,-80,80,140)


@dataclass(frozen=True)
class Template:
    start: int
    end: int
    strand: str
    direct: object
    inverted: object
    gap: int
    five: str
    three: str


def templates(chrom,genome,preference,aligner):
    fs,sines = read_input(chrom)
    engine = v3.Reconstructor(chrom,fs,sines,genome,preference,3,aligner)
    engine.find_anchors()
    engine.generate()
    result = []
    for edges in engine.edges:
        for e in edges:
            if e.kind != "inversion" or e.score+v3.INVERSION_END_BONUS <= 0:
                continue
            left,right = fs[e.first],fs[e.last]
            for strand,inv,direct in (("+",left,right),("-",right,left)):
                if (direct.wear3>45 or inv.c_start>=direct.c_start
                        or abs(inv.c_end-direct.c_start)>425):
                    continue
                five,three = oriented_windows(genome,chrom,left.start,right.end,strand)
                if len(five)==44 and len(three)==97:
                    result.append(Template(left.start,right.end,strand,direct,inv,e.raw_gap,five,three))
    return result


def swapped_material(items):
    """Swap between non-neighbor templates of the same subfamily and gap bin."""
    groups = defaultdict(list)
    for idx,t in enumerate(items):
        groups[t.strand,t.direct.model,t.gap//50].append(idx)
    used = set()
    for i,a in enumerate(items):
        suitable = [j for j in groups[a.strand,a.direct.model,a.gap//50]
                    if j not in used and abs(a.start-items[j].start)>20_000
                    and abs(a.inverted.c_end-items[j].direct.c_start)<=425
                    and a.inverted.c_start<items[j].direct.c_start
                    and abs(a.inverted.div-items[j].direct.div)<=8]
        if not suitable:
            continue
        j = min(suitable,key=lambda j:(abs(a.gap-items[j].gap),
                                      abs(a.inverted.c_end-items[j].direct.c_start),
                                      abs(a.direct.length-items[j].direct.length),items[j].start))
        used.add(j)
        yield a.five,items[j].three


def synthetic_weak(material):
    for t in material:
        proof = pick(candidates(t.five,t.three),STRICT,{})
        if proof:
            for spacer,tail in ((1,12),(2,12),(3,12),(0,6),(0,5)):
                if tail<7 and len(proof.tsd)<12:
                    continue
                three = ("CG"*9+"A"*tail+"C"*spacer+proof.tsd+"CG"*50)[:97]
                yield ("spacer" if spacer else "short_A"), candidates(t.five,three)


def count_hits(records):
    totals = Counter()
    for label,hits in records:
        fits = any(h.strict for h in hits)
        totals[label,"n"] += 1
        totals[label,"strict"] += fits
        if fits:
            continue
        for i,policy in enumerate(GRID):
            if any(admissible(h,policy) for h in hits):
                totals[label,i] += 1
    return totals


def record_chromosome(chrom,genome,preference,aligner):
    sample = templates(chrom,genome,preference,aligner)
    def records():
        for t in sample:
            for shift in SHIFTS:
                left,_ = oriented_windows(genome,chrom,t.start,t.end,t.strand,shift)
                if len(left)==44:
                    yield "shifted_flank", candidates(left,t.three)
        for left,right in swapped_material(sample):
            yield "swapped_arm", candidates(left,right)
        yield from synthetic_weak(sample)
    result = count_hits(records())
    print(f"{chrom}: {len(sample)} eligible inversion templates; "
          f"shifted={result['shifted_flank','n']}; swapped={result['swapped_arm','n']}",flush=True)
    return result


def upper_wilson(n, k):
    if not n:
        return 1.
    z=1.95996398454
    p=k/n
    return (p+z*z/2/n+z*sqrt(p*(1-p)/n+z*z/(4*n*n)))/(1+z*z/n)


def choose(train):
    valid = []
    for index,policy in enumerate(GRID):
        if policy==STRICT:
            continue
        if all(train[k,"n"] and train[k,index]/train[k,"n"]<=.01
                and upper_wilson(train[k,"n"],train[k,index])<=.05
                for k in ("shifted_flank","swapped_arm")):
            gain = train["spacer",index]+train["short_A",index]
            if gain:
                valid.append((gain,-train["swapped_arm",index],-train["shifted_flank",index],
                              -policy.spacer,policy.short_run,policy.long_tsd,index))
    return GRID[max(valid)[-1]] if valid else STRICT


def view(data,policy):
    i = GRID.index(policy)
    return {label:dict(n=data[label,"n"],strict_passes=data[label,"strict"],
                       added_passes=data[label,i],total_passes=data[label,"strict"]+data[label,i],
                       added_wilson_upper=upper_wilson(data[label,"n"],data[label,i]))
            for label in ("shifted_flank","swapped_arm","spacer","short_A")}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke",action="store_true")
    args=parser.parse_args()
    genome=v3.IndexedFasta(v3.FASTA)
    preference={int(k):v for k,v in json.loads((V3/"calibration.json").read_text())["preference"].items()}
    aligner=Aligner(False)
    chroms=SMOKE if args.smoke else DEV
    counts={}
    for chrom in chroms:
        counts[chrom]=record_chromosome(chrom,genome,preference,aligner)
        v3.IndexedFasta.fetch.cache_clear()
        SeamAligner.project.cache_clear()
    result={"evaluation_folds":{}}
    for fold,other in (("A","B"),("B","A")):
        test=sum((counts[c] for c in FOLDS[fold] if c in counts),Counter())
        train=sum((counts[c] for c in FOLDS[other] if c in counts),Counter())
        policy=choose(train)
        result["evaluation_folds"][fold]={"trained_on":other,"policy":asdict(policy),
            "train":view(train,policy),"evaluation":view(test,policy),
            "grid_training":[{"policy":asdict(p),"counts":view(train,p)} for p in GRID]}
    result["chromosomes"]={c:{"fold":fold,**view(counts[c],Policy(**entry["policy"]))}
                           for fold,entry in result["evaluation_folds"].items()
                           for c in FOLDS[fold] if c in counts}
    (HERE/("smoke_calibration.json" if args.smoke else "calibration.json")).write_text(
        json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
