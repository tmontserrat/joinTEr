"""Run one v6 ablation on the locked development scope using the v5 driver."""
import argparse
from collections import Counter
from dataclasses import asdict, replace
import csv
import json

from engine_v6 import (HERE,V5,SUITE,Options,IdentityPolicy,JunctionPolicy,
                       CachedProjector,Reconstructor,junction_features)
import run_v5 as driver
from v5_engine import GapPolicy,Annotations,Repeat,v3
from calibrate_v5 import source_cases
from calibrate_v6 import age_sequence
from benchmark import make_case,SequenceWindow
from settings import FOLD_OF

def read_annotations(chrom):
    with (V5/"non_l1"/f"{chrom}.tsv").open() as f:
        return Annotations(Repeat(int(a),int(b),kind,source)
                           for a,b,kind,source in (line.rstrip("\n").split("\t") for line in f))

def extra_simulations(chrom,fragments,genome,preference,switches,ap,gp,boundary,projector,old):
    counts=Counter()
    rng,sources=source_cases(chrom,fragments,genome,preference,40,seed=30917)
    for n,source in enumerate(sources):
        child=sources[(n+3)%len(sources)]
        for scenario in ("inversion_degraded_ends","aged_unresolved"):
            if scenario=="inversion_degraded_ends":
                window,rows,sines,truth=make_case("inverted",source,child,rng)
                lo,hi=rows[0].start,rows[-1].end
                s=window.sequence
                window=SequenceWindow("N"*lo+s[lo:hi]+"N"*(len(s)-hi))
            else:
                window,rows,sines,truth=make_case("frame_unresolved",source,child,rng)
                window,rows=age_sequence(window,rows,(.07,.11,.15)[n%3],rng)
            engine=driver.Reconstructor(chrom,rows,sines,window,preference,driver.V4_SUITE["v4"],
                                        boundary,old,options=switches,projector=projector,
                                        align_policy=ap,gap_policy=gp)
            calls,_=engine.solve()
            got={frozenset(rows[i].row for i in call.members) for call in calls}
            counts[scenario,"n"]+=1
            counts[scenario,"correct"]+=got=={frozenset(g) for g in truth}
    return [dict(chrom=chrom,fold=FOLD_OF[chrom],scenario=scenario,n=counts[scenario,"n"],
                 correct=counts[scenario,"correct"])
            for scenario in ("inversion_degraded_ends","aged_unresolved")]

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--configuration",choices=tuple(SUITE),default=None)
    parser.add_argument("--enable-junction-only-inversions",action="store_true")
    parser.add_argument("--enable-divergence-aware-aligner",action="store_true")
    parser.add_argument("--output")
    args=parser.parse_args()
    name=args.configuration or "custom"
    switches=SUITE[args.configuration] if args.configuration else Options(
        args.enable_junction_only_inversions,args.enable_divergence_aware_aligner)
    output=args.output or f"results/{name}"
    raw=json.loads((HERE/"calibration.json").read_text())["v6_evaluation_folds"]

    def create_engine(chrom,*args,**kwargs):
        params=raw[FOLD_OF[chrom]]
        return Reconstructor(chrom,*args,v6=switches,identity_policy=IdentityPolicy(**params["identity"]),
                             junction_policy=JunctionPolicy(**params["junction"]),**kwargs)

    inherited_controls=driver.controls
    def aligned_controls(chrom,fragments,genome,preference,old,options,ap,gp,boundary,projector):
        return (inherited_controls(chrom,fragments,genome,preference,old,options,ap,gp,boundary,projector)
                +extra_simulations(chrom,fragments,genome,preference,options,ap,gp,boundary,projector,old))

    inherited_write=driver.write_calls
    def output_calls(engine,calls,parents,writers,rule_writer):
        folder=HERE/output/engine.chrom
        n=0
        with (folder/"junction_only.tsv").open("w") as target:
            emit=csv.writer(target,delimiter="\t",lineterminator="\n")
            emit.writerow(("id","left_row","right_row","raw_gap","signed_consensus_gap","divergence_difference"))
            fs=engine.fragments
            for c in calls:
                if (c.members,c.edges,c.strand) in engine.junction_paths and c.ends is None:
                    edge=next(e for e in c.edges if e.kind=="inversion")
                    a,b=fs[edge.first],fs[edge.last]
                    _,g,d,div=next(junction_features(a,b,edge.raw_gap,c.strand))
                    emit.writerow((f"LP1:{engine.chrom}:{fs[c.members[0]].row}",a.row,b.row,g,d,round(div,3)))
                    rule_writer.writerow((f"LP1:{engine.chrom}:{fs[c.members[0]].row}",engine.chrom,
                                          "junction_only_inversion","","","","",""))
                    n+=1
        counts,audit=inherited_write(engine,calls,parents,writers,rule_writer)
        counts["junction_only_inversions"]=n
        return counts,audit

    driver.HERE=HERE
    driver.Reconstructor=create_engine
    driver.CommonProjector=CachedProjector
    driver.load_annot=read_annotations
    driver.controls=aligned_controls
    driver.write_calls=output_calls
    driver.execute(argparse.Namespace(output=output,configuration="v5",smoke=False))
    path=HERE/output/"run.json"
    run=json.loads(path.read_text())
    run["configuration"],run["v6_switches"]=name,asdict(switches)
    path.write_text(json.dumps(run,indent=2)+"\n")

if __name__=="__main__":
    main()
