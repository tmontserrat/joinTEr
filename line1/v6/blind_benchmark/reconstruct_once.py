"""Route the frozen reconstructors to write-once blind chromosome shards."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from contextlib import ExitStack
import ast
import csv
import json
import re
from time import perf_counter

from blind_common import (HERE,V6,PILOT,ROOT,LINE,PM40,CHROMS,FOLD,stage,output,load_stage,v3)
from engine_v6 import Reconstructor,SUITE,IdentityPolicy,JunctionPolicy,junction_features
from v5_engine import GapPolicy,Annotations,Repeat,V4_SUITE,SUITE as V5_SUITE
from projector import CommonProjector,AlignmentPolicy
from engine import Aligner,write_calls
from calibrate_v5 import thresholds
from run_v5 import project_outputs
from realign import SeamAligner, consensus_records
from failure_funnel import read_tsv

def release_library():
    library=Aligner(True)
    source=ROOT/"rm426_check/data_dfam40/human_curated_4.0.fa"
    sequences={name.split("#",1)[0].removesuffix("_"):seq for name,seq in consensus_records(source)}
    text=PM40.read_text()
    prefix="%preProcData = ("
    start=text.index(prefix)+len(prefix)
    end=text.index("\n  );",start)
    preproc=ast.literal_eval("{"+text[start:end].replace("=>",":")+"}")
    library.models=defaultdict(list)
    for name,info in preproc.items():
        if name not in sequences:
            continue
        aliases={re.sub(r"_(5end|3endX?|orf2)$","",name),*(r["name"] for r in info.get("rangeNames",[]))}
        for label in aliases:
            library.models[label].append((int(info.get("relToReference",0)),sequences[name],name))
    library.components={part[2]:part for items in library.models.values() for part in items}
    assert any(k.startswith("L1P") and k.endswith("_orf2") for k in library.components)
    assert any(k.startswith("L1M") and k.endswith("_orf2") for k in library.components)
    return library

def annotations(version,chrom):
    with (stage(version)/"non_l1"/f"{chrom}.tsv").open() as f:
        return Annotations(Repeat(int(a),int(b),kind,source)
                           for a,b,kind,source in (line.rstrip("\n").split("\t") for line in f))

def save_v6(engine,calls,parents,writers,folder):
    def writer(stack,name,header):
        f=stack.enter_context((folder/name).open("w"))
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(header.split())
        return w
    with ExitStack() as stack:
        rule=writer(stack,"rule_evidence.tsv","element chrom rule spacer tail tsd delta5 delta3")
        junction=writer(stack,"junction_only.tsv","id left_row right_row raw_gap signed_consensus_gap divergence_difference")
        alignment=writer(stack,"paired_alignment.tsv","element chrom left_row right_row frame left_c_start left_c_end right_c_start right_c_end up_coverage down_coverage up_identity down_identity up_unique down_unique")
        extras=writer(stack,"non_l1_peeling.tsv","element chrom start end class annotation")
        counts,audit=write_calls(engine,calls,parents,project_outputs(engine,calls,writers),rule)
        ns=0
        for c in calls:
            identifier=f"LP1:{engine.chrom}:{engine.fragments[c.members[0]].row}"
            if (c.members,c.edges,c.strand) in engine.junction_paths and c.ends is None:
                e=next(x for x in c.edges if x.kind=="inversion")
                a,b=(engine.fragments[j] for j in (e.first,e.last))
                _,gap,delta,div=next(junction_features(a,b,e.raw_gap,c.strand))
                junction.writerow((identifier,a.row,b.row,gap,delta,round(div,3)))
                rule.writerow((identifier,engine.chrom,"junction_only_inversion","","","","",""))
                ns+=1
            for e in c.edges:
                for r in engine.extras.get(e,()):
                    extras.writerow((identifier,engine.chrom,r.start,r.end,r.kind,r.source))
                    writers["relations"][1].writerow((engine.chrom,identifier,r.source,r.kind))
                if hit:=engine.projections.get(e):
                    a,b,u,d=hit
                    alignment.writerow((identifier,engine.chrom,a.row,b.row,a.model,a.c_start,a.c_end,
                                        b.c_start,b.c_end,u.coverage,d.coverage,u.identity,d.identity,
                                        u.uniqueness,d.uniqueness))
        counts["junction_only_inversions"]=ns
    return counts,audit

def main(version,method):
    assert (stage(version)/"DONE").is_file()
    if method=="v3":
        assert version=="rm418"
    prefs,boundary=thresholds()
    calibration=json.loads((V6/"calibration.json").read_text())
    fasta=v3.IndexedFasta(v3.FASTA)
    for chrom in CHROMS:
        dest=output(version,method,chrom)
        if (dest/"DONE").exists():
            continue
        dest.parent.mkdir(parents=True,exist_ok=True)
        partial=dest.with_name(dest.name+".running")
        partial.mkdir(exist_ok=False)
        start=perf_counter()
        fragments,sines=load_stage(version,chrom)
        fold=FOLD[chrom]
        if method=="v3":
            reconstructor=v3.Reconstructor(chrom,fragments,sines,fasta,prefs,3,SeamAligner(LINE/"resources"))
        else:
            old=Aligner(True) if version=="rm418" else release_library()
            projector=CommonProjector(Aligner(False) if version=="rm418" else release_library())
            params=calibration["evaluation_folds"][fold]
            chosen=calibration["v6_evaluation_folds"][fold]
            flagged={int(r["rm_row"]) for r in read_tsv(stage(version)/"input"/f"{chrom}.line.tsv")
                     if r["overlap_flag"]=="*" and int(r["length"])<=250}
            reconstructor=Reconstructor(chrom,fragments,sines,fasta,prefs,V4_SUITE["v4"],boundary[fold],
                        old,flagged,options=V5_SUITE["v5"],projector=projector,
                        align_policy=AlignmentPolicy(**params["alignment_policy"]),
                        gap_policy=GapPolicy(**params["gap_policy"]),annotations=annotations(version,chrom),
                        v6=SUITE["both"],identity_policy=IdentityPolicy(**chosen["identity"]),
                        junction_policy=JunctionPolicy(**chosen["junction"]))
        calls,parents=reconstructor.solve()
        writers=v3.make_writers(partial)
        try:
            if method=="v3":
                counts,audit=v3.write_calls(reconstructor,calls,parents,writers)
            else:
                counts,audit=save_v6(reconstructor,calls,parents,writers,partial)
        finally:
            for h,_ in writers.values():
                h.close()
        assert sum(len(c.members) for c in calls)==len(fragments)
        report=dict(chrom=chrom,method=method,release=version,policy_fold=fold if method=="v6" else None,
                    rows=len(fragments),elements=len(calls),seconds=perf_counter()-start,counts=counts,audit=audit)
        (partial/"run.json").write_text(json.dumps(report,indent=2)+"\n")
        (partial/"DONE").touch()
        partial.rename(dest)
        print(version,method,chrom,len(fragments),len(calls),round(report["seconds"],2),flush=True)
        del fragments,sines,reconstructor,calls,parents
        v3.IndexedFasta.fetch.cache_clear()
        SeamAligner.project.cache_clear()
        if method=="v6":
            projector.frame.cache_clear()

if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("version",choices=("rm418","rm426"))
    p.add_argument("method",choices=("v6","v3"))
    a=p.parse_args()
    main(a.version,a.method)
