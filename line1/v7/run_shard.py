"""Execute a single v7 developer ablation chromosome with immutable v6 inputs."""
from argparse import ArgumentParser
from collections import Counter
from contextlib import ExitStack
import csv
import json
from time import perf_counter

from dev_scope import HERE,V6,DEV,FOLD_OF,read_input,read_tsv,write_tsv,v3
from engine_v7 import CONFIGS,Reconstructor,NativePolicy,GeometryPolicy,load_native,oriented_turns,mapped_fragments
from engine_v6 import Reconstructor as Frozen,SUITE as V6_SUITE,IdentityPolicy,JunctionPolicy
from engine import Aligner,flagged_rows,write_calls
from v5_engine import V4_SUITE,SUITE as V5_SUITE,GapPolicy
from projector import CommonProjector,AlignmentPolicy,clade
from calibrate_v5 import thresholds,source_cases
from calibrate_v7 import synthetic_turn
from run_v5 import load_annot,project_outputs
import run_v5 as driver
import run_v6 as v6_driver
from run import assess_catalogues,native_proxies

class Grade:
    def __init__(self,writer,geometry):
        self.writer=writer
        self.geometry=geometry
        self.changes=0
    def writerow(self,row):
        if row[0] in self.geometry and row[6]=="T1":
            row=list(row)
            row[6]="T3"
            self.changes+=1
        self.writer.writerow(row)

class NativeOutput:
    def __init__(self,writer,coords,available):
        self.writer=writer
        self.coords=coords
        self.available=available
    def writerow(self,row):
        used=self.coords.get(row[2])
        tip=used or self.available.get(row[2])
        if tip and not row[11].startswith("paired_gapped:"):
            row=list(row)
            row[9:12]=[tip.start,tip.end,"align_native_clade" if used else "align_native_available"]
        self.writer.writerow(row)

def emit_calls(engine,calls,parents,folder):
    fs=engine.fragments
    writers=v3.make_writers(folder)
    downgraded=set()
    selected_tips={}
    with ExitStack() as stack:
        def dataset(file,header):
            h=stack.enter_context((folder/file).open("w"))
            w=csv.writer(h,delimiter="\t",lineterminator="\n")
            w.writerow(header.split())
            return w
        junction=dataset("junction_only.tsv","id left_row right_row raw_gap signed_consensus_gap divergence_difference")
        rules=dataset("rule_evidence.tsv","element chrom rule spacer tail tsd delta5 delta3")
        nas=dataset("native_tip_evidence.tsv","id left_row right_row left_start left_end right_start right_end left_components right_components")
        restoration=dataset("geometry_only.tsv","id left_row right_row raw_gap signed_consensus_gap divergence_difference inverted_arm_length")
        extras=dataset("non_l1_peeling.tsv","element chrom start end class annotation")
        n=Counter()
        for c in calls:
            key=(c.members,c.edges,c.strand)
            identifier=f"LP1:{engine.chrom}:{fs[c.members[0]].row}"
            if key in engine.junction_paths and c.ends is None:
                e=next(e for e in c.edges if e.kind=="inversion")
                a,b=fs[e.first],fs[e.last]
                if t:=engine.native_edges.get(e):
                    a,b=mapped_fragments(*t[:2],t[2:])
                hit=next(f for f in oriented_turns(a,b,e.raw_gap) if f.strand==c.strand)
                row=(identifier,a.row,b.row,hit.gap,hit.delta,round(hit.age_delta,3))
                junction.writerow(row)
                if key in engine.extended_paths:
                    restoration.writerow((*row,hit.inverted_length))
                    downgraded.add(identifier)
                rules.writerow((identifier,engine.chrom,"calibrated_geometry" if key in engine.extended_paths
                                else "junction_only_inversion","","","","",""))
                n["junction_only_inversions"]+=1
            for e in c.edges:
                for q in engine.extras.get(e,()):
                    extras.writerow((identifier,engine.chrom,q.start,q.end,q.kind,q.source))
                    writers["relations"][1].writerow((engine.chrom,identifier,q.source,q.kind))
                if t:=engine.native_edges.get(e):
                    a,b,l,r=t
                    selected_tips[a.row]=l
                    selected_tips[b.row]=r
                    nas.writerow((identifier,a.row,b.row,l.start,l.end,r.start,r.end,
                                  ",".join(sorted(l.components)),",".join(sorted(r.components))))
                    n["selected_native_seams"]+=1
                    n["selected_native_unresolved_seams"]+="unknown" in (a.frame,b.frame)
                    n["selected_native_inversion_seams"]+=e.kind=="inversion"
                if e in engine.projections:
                    n["selected_sw_seams"]+=1
        eh,ew=writers["elements"]
        mh,mw=writers["membership"]
        grade=Grade(ew,downgraded)
        writers["elements"]=eh,grade
        candidates={f.row:t for f in fs if f.frame=="unknown" and (t:=engine.native.get(f.row))
                    and all(clade(m)==clade(f.model) for m in t.components)}
        n["unresolved_rows_with_native_coordinates"]=len(candidates)
        writers["membership"]=mh,NativeOutput(mw,selected_tips,candidates)
        counts,audit=write_calls(engine,calls,parents,project_outputs(engine,calls,writers),rules)
        if grade.changes:
            counts["T1"]-=grade.changes
            counts["T3"]=counts.get("T3",0)+grade.changes
        counts.update(n)
        counts["geometry_only_inversions"]=len(downgraded)
    for h,_ in writers.values():
        h.close()
    return counts,audit

def special_simulations(chrom,fs,genome,prefs,factory,frozen,switches,boundary,aligner,ap,gp,projector):
    _,controls=source_cases(chrom,fs,genome,prefs,40,seed=27183)
    counts=Counter()
    for i,s in enumerate(controls):
        for label in ("short_truth","wide_truth"):
            window,rows=synthetic_turn(s,i,label)
            for variant,build in (("v7",factory),("v6",frozen)):
                e=build(chrom,rows,[],window,prefs,V4_SUITE["v4"],boundary,
                        aligner,options=switches,projector=projector,align_policy=ap,gap_policy=gp)
                calls,_=e.solve()
                counts[variant,label,"n"]+=1
                counts[variant,label,"correct"]+=len(calls)==1 and len(calls[0].members)==2
    return [dict(chrom=chrom,fold=FOLD_OF[chrom],scenario=s,
                 n=counts[k,s,"n"],correct=counts[k,s,"correct"],implementation=k)
            for k in ("v7","v6") for s in ("short_truth","wide_truth")]

def main(config,chrom):
    dest=HERE/"results"/config/chrom
    if (dest/"DONE").exists():
        return
    dest.mkdir(parents=True,exist_ok=True)
    fold=FOLD_OF[chrom]
    p=json.loads((V6/"calibration.json").read_text())
    old=p["evaluation_folds"][fold]
    v6=p["v6_evaluation_folds"][fold]
    changes=json.loads((HERE/"v7_calibration.json").read_text())[fold]
    ap=AlignmentPolicy(**old["alignment_policy"])
    gp=GapPolicy(**old["gap_policy"])
    ip=IdentityPolicy(**v6["identity"])
    jp=JunctionPolicy(**v6["junction"])
    np=NativePolicy(**changes["native"])
    geometry=GeometryPolicy(**changes["geometry"])
    pbase,bound=thresholds()
    boundary=bound[fold]
    opts=V5_SUITE["v5"]
    v6opts=V6_SUITE["both"]
    alignment=CommonProjector()
    alignment.load(V6/"projection_cache"/"development"/f"{chrom}.json.gz")
    cache_in=len(alignment.cache)
    fs,sines=read_input(chrom)
    old_aligner=Aligner(True)
    genome=v3.IndexedFasta(v3.FASTA)
    native=load_native(chrom) if CONFIGS[config].enable_align_native_frames else {}
    start=perf_counter()
    engine=Reconstructor(chrom,fs,sines,genome,pbase,V4_SUITE["v4"],boundary,old_aligner,flagged_rows(chrom),
                         options=opts,projector=alignment,align_policy=ap,gap_policy=gp,
                         annotations=load_annot(chrom),v6=v6opts,identity_policy=ip,junction_policy=jp,
                         switches=CONFIGS[config],native=native,native_policy=np,geometry_policy=geometry)
    calls,parents=engine.solve()
    seconds=perf_counter()-start
    counts,audit=emit_calls(engine,calls,parents,dest)
    cache_new=len(alignment.cache)-cache_in
    feats=dict(engine.feature_counts)
    assert sum(len(c.members) for c in calls)==len(fs)
    cat=assess_catalogues(chrom,fs,dest)
    null=native_proxies(chrom,fs,calls,engine)
    def factory(*args,**kwargs):
        return Reconstructor(*args,v6=v6opts,identity_policy=ip,junction_policy=jp,switches=CONFIGS[config],
                             native_policy=np,geometry_policy=geometry,**kwargs)
    def archived(*args,**kwargs):
        return Frozen(*args,v6=v6opts,identity_policy=ip,junction_policy=jp,**kwargs)
    driver.Reconstructor=factory
    sims=driver.controls(chrom,fs,genome,pbase,old_aligner,opts,ap,gp,boundary,alignment)
    sims+=v6_driver.extra_simulations(chrom,fs,genome,pbase,opts,ap,gp,boundary,alignment,old_aligner)
    special=special_simulations(chrom,fs,genome,pbase,factory,archived,opts,boundary,old_aligner,ap,gp,alignment)
    for name,table in (("catalogues",cat),("native_nulls",null),("simulations",sims),("special_simulations",special)):
        write_tsv(dest/f"{name}.tsv",table)
    (dest/"run.json").write_text(json.dumps(dict(chrom=chrom,fold=fold,configuration=config,
        fragments=len(fs),elements=len(calls),reconstruction_seconds=seconds,cache_entries=cache_in,
        new_sw_cache_entries=cache_new,counts=counts,feature_counts=feats,audit=audit),indent=2)+"\n")
    (dest/"DONE").touch()
    print(config,chrom,len(fs),len(calls),"reconstruction",round(seconds,2),flush=True)
if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("configuration",choices=tuple(CONFIGS))
    p.add_argument("chrom",choices=DEV)
    a=p.parse_args()
    main(a.configuration,a.chrom)
