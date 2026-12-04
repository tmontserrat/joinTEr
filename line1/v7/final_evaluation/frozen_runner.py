"""Read-only entry point for frozen v7 and v6 and their native-tip adapter."""
from argparse import ArgumentParser
import csv
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
import json
from time import perf_counter

from scope import configure,V7,V6,ROOT,BLOCKS

def extract_job(args):
    block,chrom,rows=args
    c=configure(block)
    import align_source as adapter
    from engine import Aligner
    # The frozen source-coordinate matcher is unchanged. Only input locations
    # are selected here, without grouping or comparing RepeatMasker IDs.
    adapter.read_input=lambda chr_:c.load_stage("rm418",chr_)
    adapter.align_path=lambda chr_:ROOT/"RM_align_2_1"/"alias_census_v2"/chr_/(
        "unmodified/GRCh38.primary_assembly.genome.fa.align.gz")
    assert adapter.align_path(chrom).is_file()
    evidence,stats=adapter.scan(chrom,rows,set(),Aligner(False).components)
    assert stats["eligible_L1"]==stats["L1_with_source"],stats
    folder=c.HERE/"native"
    folder.mkdir(exist_ok=True)
    header=("row","source_c_start","source_c_end","source_models","exact_source")
    path=folder/f"{chrom}.native.tsv"
    temp=path.with_suffix(".running")
    with temp.open("w") as f:
        w=csv.DictWriter(f,header,delimiter="\t",lineterminator="\n",extrasaction="ignore")
        w.writeheader()
        w.writerows(r for r in evidence if r["source_frame_available"])
    temp.replace(path)
    print(chrom,stats,flush=True)
    return stats

def extract(block,workers):
    c=configure(block)
    from align_source import raw_rows
    start=perf_counter()
    existing=c.HERE/"native"/"DONE"
    if existing.is_file():
        return
    rows=raw_rows(c.CHROMS)
    args=[(block,chrom,rows[chrom]) for chrom in c.CHROMS]
    if workers==1:
        output=[extract_job(x) for x in args]
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            output=list(pool.map(extract_job,args))
    c.write_tsv(c.HERE/"results"/"native_extraction.tsv",output)
    (c.HERE/"results"/"native_extraction.json").write_text(json.dumps(
        {"wall_seconds":perf_counter()-start,"workers":workers},indent=2)+"\n")
    existing.touch()

def read_tips(c,chrom,version):
    from engine_v7 import NativeTips
    if version!="rm418":
        return {}
    path=c.HERE/"native"/f"{chrom}.native.tsv"
    if not path.is_file():
        return {}
    return {int(r["row"]):NativeTips(int(r["source_c_start"]),int(r["source_c_end"]),
        frozenset(r["source_models"].split(",")),r["exact_source"]=="1") for r in c.read_tsv(path)}

def reconstruct(block,version,method,chrom):
    c=configure(block)
    from engine import Aligner
    from engine_v6 import Reconstructor as V6Engine,SUITE as V6_SUITE,IdentityPolicy,JunctionPolicy
    from engine_v7 import Reconstructor as V7Engine,CONFIGS,NativePolicy,GeometryPolicy
    from v5_engine import GapPolicy,V4_SUITE,SUITE as V5_SUITE
    from projector import CommonProjector,AlignmentPolicy
    from calibrate_v5 import thresholds
    from reconstruct_once import release_library,annotations,save_v6
    from run_shard import emit_calls

    assert chrom in c.CHROMS and method in {"v7","v6"}
    assert method=="v7" or block=="chrX_blind"
    dest=c.output(version,method,chrom)
    if (dest/"DONE").is_file():
        return
    dest.parent.mkdir(parents=True,exist_ok=True)
    partial=dest.with_name(dest.name+".running")
    partial.mkdir(exist_ok=False)
    start=perf_counter()
    prefs,boundary=thresholds()
    p=json.loads((V6/"calibration.json").read_text())
    fold=c.FOLD[chrom]
    args=p["evaluation_folds"][fold]
    p6=p["v6_evaluation_folds"][fold]
    p7=json.loads((V7/"v7_calibration.json").read_text())[fold]
    fs,sines=c.load_stage(version,chrom)
    flags={int(r["rm_row"]) for r in c.read_tsv(c.stage(version)/"input"/f"{chrom}.line.tsv")
           if r["overlap_flag"]=="*" and int(r["length"])<=250}
    genome=c.v3.IndexedFasta(c.v3.FASTA)
    old=Aligner(True) if version=="rm418" else release_library()
    projector=CommonProjector(Aligner(False) if version=="rm418" else release_library())
    tips=read_tips(c,chrom,version) if method=="v7" else {}
    additional=dict(switches=CONFIGS["v7"],native=tips,native_policy=NativePolicy(**p7["native"]),
                    geometry_policy=GeometryPolicy(**p7["geometry"])) if method=="v7" else {}
    engine=(V7Engine if method=="v7" else V6Engine)(
        chrom,fs,sines,genome,prefs,V4_SUITE["v4"],boundary[fold],old,flags,
        options=V5_SUITE["v5"],projector=projector,align_policy=AlignmentPolicy(**args["alignment_policy"]),
        gap_policy=GapPolicy(**args["gap_policy"]),annotations=annotations(version,chrom),
        v6=V6_SUITE["both"],identity_policy=IdentityPolicy(**p6["identity"]),
        junction_policy=JunctionPolicy(**p6["junction"]),**additional)
    solve=perf_counter()
    calls,parents=engine.solve()
    reconstruction_seconds=perf_counter()-solve
    if method=="v7":
        counts,audit=emit_calls(engine,calls,parents,partial)
        if version=="rm426":
            assert not tips and counts.get("selected_native_seams",0)==0
            assert engine.feature_counts["alignment_attempted"]>0
    else:
        writers=c.v3.make_writers(partial)
        counts,audit=save_v6(engine,calls,parents,writers,partial)
        for fd,_ in writers.values():
            fd.close()
    assert sum(len(x.members) for x in calls)==len(fs)
    stats=dict(chrom=chrom,method=method,release=version,policy_fold=fold,rows=len(fs),
               elements=len(calls),seconds=perf_counter()-start,reconstruction_seconds=reconstruction_seconds,
               native_rows_available=len(tips),counts=counts,features=dict(engine.feature_counts),audit=audit)
    (partial/"run.json").write_text(json.dumps(stats,indent=2)+"\n")
    (partial/"DONE").touch()
    partial.rename(dest)
    print(block,method,version,chrom,len(fs),len(calls),round(stats["seconds"],2),flush=True)

def main():
    p=ArgumentParser()
    p.add_argument("block",choices=BLOCKS)
    modes=p.add_subparsers(dest="action",required=True)
    e=modes.add_parser("extract")
    e.add_argument("--workers",type=int,choices=range(1,7),default=1)
    r=modes.add_parser("reconstruct")
    r.add_argument("version",choices=("rm418","rm426"))
    r.add_argument("method",choices=("v7","v6"))
    r.add_argument("chrom")
    args=p.parse_args()
    if args.action=="extract":
        extract(args.block,args.workers)
    else:
        reconstruct(args.block,args.version,args.method,args.chrom)
if __name__=="__main__":
    main()
