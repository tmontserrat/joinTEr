"""Library-derived common frames and unseeded local alignment of both arms."""
from dataclasses import astuple,dataclass
import gzip
import json
from functools import lru_cache
from itertools import islice,takewhile
from math import ceil

from Bio.Align import PairwiseAligner

from engine import Aligner,clade,consensus_overlap,nearest_orf2,v3


@dataclass(frozen=True)
class Placement:
    end:int
    coverage:float
    identity:float
    uniqueness:float
    aligned:int
    clip:int


@dataclass(frozen=True)
class AlignmentPolicy:
    coverage:float=.75
    identity:float=.75
    uniqueness:float=.10
    enabled:bool=True


def accepted(hit,policy):
    return bool(policy.enabled and hit and hit.coverage>=policy.coverage
                and hit.identity>=policy.identity and hit.uniqueness>=policy.uniqueness)


def extract(genome,chrom,fragment,from_end):
    width=min(fragment.length,420)
    if width<55:
        return ""
    if (fragment.strand=="+")==from_end:
        sequence=genome.fetch(chrom,fragment.end-width,fragment.end)
    else:
        sequence=genome.fetch(chrom,fragment.start,fragment.start+width)
    return sequence if fragment.strand=="+" else v3.reverse_complement(sequence)


class CommonProjector:
    def __init__(self,library=None):
        self.library=library or Aligner(False)
        self.cache={}
        self.sw=PairwiseAligner(mode="local",match_score=2,mismatch_score=-3,
                                gap_score=-4)

    def nearest_end(self,model,center,side):
        parts=[p for p in self.library.components.values()
               if clade(p[2])==clade(model) and clade(model)
               and (p[2].endswith("_5end") if side=="5" else
                    p[2].endswith(("_3end","_3endX")))]
        def rank(part):
            stem=part[2].rsplit("_",1)[0]
            prefix=sum(1 for _ in takewhile(lambda pair:pair[0]==pair[1],zip(stem,model)))
            overlap,count=consensus_overlap(center,[part])
            aliases=self.library.models[model]
            is_named=part in aliases
            return (-int(stem==model),-int(is_named),-prefix,-overlap,-count,part[2])
        return min(parts,key=rank,default=None)

    @lru_cache(maxsize=512)
    def frame(self,model):
        mid=nearest_orf2(model,self.library.models[model],self.library.components)
        if mid is None:
            return None
        a=self.nearest_end(model,mid,"5")
        b=self.nearest_end(model,mid,"3")
        center,seq_mid,_=mid
        first=center
        last=center+len(seq_mid)
        sequence=[]
        origin=center
        if a:
            left,seq_left,_=a
            origin=left
            end=left+len(seq_left)
            first=(center+end)//2 if end>=center else center
            sequence.extend((seq_left[:max(0,first-left)],"N"*max(0,center-end)))
        if b:
            right,seq_right,_=b
            last=(right+center+len(seq_mid))//2 if right<=center+len(seq_mid) else center+len(seq_mid)
        sequence.append(seq_mid[max(0,first-center):max(0,last-center)])
        if b:
            sequence.extend(("N"*max(0,right-last),seq_right[max(0,last-right):]))
        return origin,"".join(sequence)

    def locate(self,model,query,from_end,anchor=None):
        key=model,query,from_end,anchor
        if key not in self.cache:
            self.cache[key]=self._locate(*key)
        return self.cache[key]

    def load(self,path):
        self.cache.clear()
        if path.exists():
            with gzip.open(path,"rt") as handle:
                for row in json.load(handle):
                    key=tuple(row[:4])
                    self.cache[key]=Placement(*row[4]) if row[4] else None

    def save(self,path):
        path.parent.mkdir(parents=True,exist_ok=True)
        temp=path.with_suffix(".tmp")
        with gzip.open(temp,"wt",compresslevel=1) as handle:
            json.dump([(*key,astuple(val) if val else None) for key,val in self.cache.items()],
                      handle,separators=(",",":"))
        temp.replace(path)

    def _locate(self,model,query,from_end,anchor):
        frame=self.frame(model)
        if not frame or not query or query.count("N")>.10*len(query):
            return None
        origin,target=frame
        if anchor is not None:
            anchor0=anchor-origin
            left=max(0,anchor0-1024)
            right=min(len(target),anchor0+1024)
            if right-left<55:
                return None
            target=target[left:right]
            origin+=left
        candidates=list(islice(self.sw.align(target,query),6))
        if not candidates:
            return None
        hit=candidates[0]
        path=hit.coordinates
        ref_start,ref_end=int(path[0,0]),int(path[0,-1])
        query_start,query_end=int(path[1,0]),int(path[1,-1])
        clip=len(query)-query_end if from_end else query_start
        if clip>max(8,min(20,ceil(.08*len(query)))):
            return None
        near=ref_end+clip if from_end else ref_start-clip
        for other in candidates[1:]:
            other_pos=int(other.coordinates[0,-1] if from_end else other.coordinates[0,0])
            if abs(other_pos-(ref_end if from_end else ref_start))>12:
                return None
        aligned=matches=0
        for (a,c),(b,d) in zip(path.T,path.T[1:]):
            if b>a and d>c:
                aligned+=int(d-c)
                matches+=sum(x==y and x!="N" for x,y in zip(target[a:b],query[c:d]))
        if not aligned:
            return None
        coverage=aligned/len(query)
        identity=matches/max(aligned,ref_end-ref_start,query_end-query_start)
        if coverage<.65 or identity<.70:
            return None
        # A non-overlapping placement in the same search interval is a competitor.
        left,right=target[:ref_start],target[ref_end:]
        alternate=max(self.sw.score(left,query) if len(left)>=35 else 0,
                      self.sw.score(right,query) if len(right)>=35 else 0)
        return Placement(origin+near,coverage,identity,
                         (hit.score-alternate)/len(query),aligned,clip)

    def pair(self,genome,chrom,up,down):
        if (not clade(up.model) or clade(up.model)!=clade(down.model) or
                min(up.length,down.length)<55):
            return None
        # Use a resolved mate's model when one exists and otherwise the larger arm.
        chosen=min((up,down),key=lambda f:(f.frame=="unknown",-f.length,f.model)).model
        first_query=extract(genome,chrom,up,True)
        last_query=extract(genome,chrom,down,False)

        def coarse(pos):
            return round(pos/128)*128

        if down.frame!="unknown" and up.frame=="unknown" or (
                up.frame==down.frame=="unknown" and down.length>up.length):
            last=self.locate(chosen,last_query,False,coarse(down.c_start) if down.frame!="unknown" else None)
            first=self.locate(chosen,first_query,True,coarse(last.end-224)) if last else None
        else:
            first=self.locate(chosen,first_query,True,coarse(up.c_end) if up.frame!="unknown" else None)
            last=self.locate(chosen,last_query,False,coarse(first.end+224)) if first else None
        return (chosen,first,last) if first and last else None
