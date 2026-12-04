"""Stream the regenerated ProcessRepeats source groups and stage native L1 coordinates."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
import csv
from dataclasses import dataclass
from itertools import zip_longest
import re
from time import perf_counter
import sys

from dev_scope import ROOT,DEV,OUT,align_path,read_input,read_tsv,write_tsv
from failure_funnel import RAW
from engine import Aligner

sys.path.insert(0,str(ROOT/"herv_rm_align/scripts"))
from rmio import byte_blocks,align_fields

@dataclass(slots=True)
class OutRow:
    row: int
    start: int
    end: int
    strand: str
    name: str
    kind: str

def source_groups(path):
    group=[]
    for header,body in byte_blocks(path):
        group.append((align_fields(header),body))
        if body.endswith(b"\n\n\n"):
            yield group
            group=[]
    if group:
        yield group

def raw_rows(chroms):
    valid=set(chroms)
    records=defaultdict(list)
    named=0
    with RAW.open() as handle:
        for line in handle:
            if not line.strip() or line.lstrip().startswith(("SW","score")):
                continue
            named+=1
            x=line.split(None,11)
            if x[4] in valid:
                records[x[4]].append(OutRow(named,int(x[5]),int(x[6]),"-" if x[8]=="C" else "+",x[9],x[10]))
    return records

def linked(row,group):
    return any(f["strand"]==row.strand and f["start"]<=row.end and f["end"]>=row.start for f,_ in group)

def exact(row,group):
    return any(f["strand"]==row.strand and (f["start"],f["end"])==(row.start,row.end) for f,_ in group)

def matches(row,group):
    return [f for f,_ in group if f["strand"]==row.strand and f["start"]<=row.end and f["end"]>=row.start]

def correspondence_score(row,group):
    result=0
    for f,_ in group:
        if f["strand"]!=row.strand:
            continue
        overlap=max(0,min(f["end"],row.end)-max(f["start"],row.start)+1)
        if overlap==0:
            continue
        score=1+int(f["cls"]==row.kind)+4*int((f["start"],f["end"])==(row.start,row.end))
        result=max(result,score)
    return result

def single_extra_group(rows,path):
    """Locate the one chr11 extra group by a global order/signature check."""
    leading,shifted=[],[]
    for i,g in enumerate(source_groups(path)):
        leading.append(correspondence_score(rows[i],g) if i<len(rows) else 0)
        shifted.append(correspondence_score(rows[i-1],g) if 0<i<=len(rows) else 0)
    if len(leading)==len(rows):
        return None,set()
    assert len(leading)==len(rows)+1,("chr11 expected one additional source group",len(rows),len(leading))
    leading_sum=0
    shifted_sum=sum(shifted)
    best=-1
    opts=[]
    for j in range(len(leading)):
        shifted_sum-=shifted[j]
        value=leading_sum+shifted_sum
        if value>best:
            best=value
            opts=[j]
        elif value==best:
            opts.append(j)
        leading_sum+=leading[j]
    assert max(opts)-min(opts)<=2,opts
    slot=opts[0]
    unsafe={rows[i].row for i in range(max(0,min(opts)-1),min(len(rows),max(opts)+1))}
    return slot,unsafe

def sync(rows,path,chrom,counts):
    skip,unsafe=single_extra_group(rows,path) if chrom=="chr11" else (None,set())
    if skip is not None:
        counts["chr11_extra_source_group"]=1
        counts["chr11_uncertain_OUT_rows"]=len(unsafe)
    groups=(g for i,g in enumerate(source_groups(path)) if i!=skip)
    for row,group in zip_longest(rows,groups):
        assert row is not None and group is not None,(chrom,"source/OUT group counts differ")
        yield row,group,row.row in unsafe

QE=re.compile(rb"^\s*(?:C\s+)?(\S+)\s+(-?\d+)\s+([A-Za-z.\-]+)\s+(-?\d+)\s*$")
RUN=re.compile(rb"-+")

def body_data(raw,chrom,row,orientation,need_trace):
    lines=raw.splitlines()[1:]
    qseq,tseq=[],[]
    q=None
    coords=[]
    for ln in lines:
        m=QE.match(ln)
        if not m:
            continue
        name,start,sequence,end=m.groups()
        if name==chrom:
            q=(int(start),int(end),sequence)
        elif q and len(q[2])==len(sequence):
            qseq.append(q[2]); tseq.append(sequence)
            if need_trace:
                p=q[0]
                d=int(start)
                step=1 if orientation=="+" else -1
                for a,b in zip(q[2],sequence):
                    if a!=45 and b!=45 and row.start<=p<=row.end:
                        coords.append((p,d))
                    if a!=45:
                        p+=1
                    if b!=45:
                        d+=step
            q=None
    if not qseq:
        return None
    a,b=(b"".join(x) for x in (qseq,tseq))
    aq=[len(m.group()) for m in RUN.finditer(a)]
    bq=[len(m.group()) for m in RUN.finditer(b)]
    return dict(del_bp=sum(aq),ins_bp=sum(bq),max_del=max(aq,default=0),max_ins=max(bq,default=0),
                observed_query_bases=len(a)-sum(aq),coordinates=(coords[0],coords[-1]) if coords else None)

def evidence(row,group,fragment,components,body):
    same=[(f,raw) for f,raw in group if f["strand"]==row.strand and f["start"]<=row.end
          and f["end"]>=row.start and f["cls"]=="LINE/L1"]
    if not same:
        return None
    left,right=set(),set()
    end_models=[set(),set()]
    traces=[]
    for f,raw in same:
        part=components.get(f["model"])
        if part is None:
            continue
        off,seq,name=part
        a,b=f["cons_start"],f["cons_end"]
        if not 1<=a<=b<=len(seq):
            continue
        lo=f["cons_start"]-1+off
        hi=f["cons_end"]+off
        exact_left,exact_right=f["start"]==row.start,f["end"]==row.end
        lo_g,hi_g=(lo,hi) if row.strand=="+" else (hi,lo)
        if exact_left:
            left.add(lo_g); end_models[0].add(name)
        if exact_right:
            right.add(hi_g); end_models[1].add(name)
        if body:
            res=body_data(raw,f["chrom"].encode(),row,f["strand"],False)
            if res and res["observed_query_bases"]==f["end"]-f["start"]+1:
                traces.append(res)
    allowed=len(left)==1 and len(right)==1
    cstart,cend=("", "")
    if allowed:
        cstart,cend=(next(iter(left)),next(iter(right))) if row.strand=="+" else (next(iter(right)),next(iter(left)))
        if cstart>=cend:
            allowed=False
            cstart,cend="",""
    models=sorted({f["model"] for f,_ in same})
    return dict(chrom=group[0][0]["chrom"],row=row.row,frame=fragment.frame,out_model=fragment.model,
                source_models=",".join(models),n_source=len(same),exact_source=int(exact(row,same)),
                left_tip_models=",".join(sorted(end_models[0])),right_tip_models=",".join(sorted(end_models[1])),
                source_c_start=cstart,source_c_end=cend,source_frame_available=int(allowed),
                unresolved_tip_conflict=int(len(left)>1 or len(right)>1),
                body_parsed=int(bool(traces)),body_del_bp=sum(t["del_bp"] for t in traces) if traces else "",
                body_ins_bp=sum(t["ins_bp"] for t in traces) if traces else "",
                body_max_del=max(t["max_del"] for t in traces) if traces else "",
                body_max_ins=max(t["max_ins"] for t in traces) if traces else "")

def scan(chrom,rows,watch,components):
    clock=perf_counter()
    fs,_=read_input(chrom)
    by_row={f.row:f for f in fs}
    raw_index={r.row:r for r in rows if r.kind=="LINE/L1"}
    assert all((raw_index[f.row].start-1,raw_index[f.row].end,raw_index[f.row].strand)==(f.start,f.end,f.strand) for f in fs)
    counts=Counter()
    out=[]
    for row,g,uncertain in sync(rows,align_path(chrom),chrom,counts):
        counts["source_groups"]+=1
        assert all(f["chrom"]==chrom for f,_ in g)
        counts["same_strand_overlap"]+=linked(row,g)
        counts["exact_interval_source"]+=exact(row,g)
        fragment=by_row.get(row.row)
        if fragment is None:
            continue
        counts["eligible_L1"]+=1
        if not uncertain and (hit:=evidence(row,g,fragment,components,row.row in watch)):
            out.append(hit)
            counts["L1_with_source"]+=1
            counts["L1_projectable_both_tips"]+=hit["source_frame_available"]
    counts["L1_with_source"]=len(out)
    counts["L1_projectable_both_tips"]=sum(r["source_frame_available"] for r in out)
    assert counts["eligible_L1"]==len(fs)
    return out,dict(chrom=chrom,out_rows=len(rows),**counts,seconds=round(perf_counter()-clock,3))

def main():
    parser=ArgumentParser()
    parser.add_argument("--pilot",action="store_true")
    args=parser.parse_args()
    order=("chr19","chr20")+tuple(c for c in DEV if c not in {"chr19","chr20"})
    chroms=order[:2] if args.pilot else order
    watch=defaultdict(set)
    if (OUT/"target_seams.tsv").exists():
        for r in read_tsv(OUT/"target_seams.tsv"):
            watch[r["chrom"]].update((int(r["left"]),int(r["right"])))
    obs=raw_rows(chroms)
    library=Aligner(False).components
    records,ledger=[],[]
    for c in chroms:
        result,stats=scan(c,obs.pop(c),watch[c],library)
        records.extend(result)
        ledger.append(stats)
        print(stats,flush=True)
    names=sorted(set().union(*(x.keys() for x in ledger))-{"chrom"})
    write_tsv(OUT/("align_pilot_inventory.tsv" if args.pilot else "align_inventory.tsv"),
              [dict(chrom=x["chrom"],**{k:x.get(k,"") for k in names}) for x in ledger])
    write_tsv(OUT/("align_pilot_rows.tsv" if args.pilot else "align_native_rows.tsv"),records)

if __name__=="__main__":
    main()
