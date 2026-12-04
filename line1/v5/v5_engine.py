"""Switchable v5 extensions; uses archived v4 thresholds for the ordinary scorer."""
from bisect import bisect_left
from collections import Counter
from dataclasses import dataclass,replace
import sys

from pathlib import Path
HERE=Path(__file__).resolve().parent
V4=HERE.parent/"v4"
sys.path.insert(0,str(V4))

from engine import Reconstructor as V4Engine,SUITE as V4_SUITE,v3
from projector import AlignmentPolicy,accepted,clade


@dataclass(frozen=True)
class Options:
    enable_single_consensus_realigner:bool=False
    enable_generalized_gap_peeling:bool=False


@dataclass(frozen=True)
class GapPolicy:
    residual:int=30
    younger:float=5
    weak_children:bool=True


SUITE={"v4":Options(),"aligner":Options(True,False),"peeling":Options(False,True),"v5":Options(True,True)}


@dataclass(frozen=True)
class Repeat:
    start:int
    end:int
    kind:str
    source:str


class Annotations:
    def __init__(self,repeats=()):
        self.repeats=sorted(repeats,key=lambda r:(r.start,r.end,r.source))
        self.starts=[r.start for r in self.repeats]

    def contained(self,start,end):
        lo=bisect_left(self.starts,start)
        hi=bisect_left(self.starts,end)
        return tuple(r for r in self.repeats[lo:hi] if r.end<=end)


class Reconstructor(V4Engine):
    def __init__(self,*args,options=Options(),projector=None,align_policy=AlignmentPolicy(),
                 gap_policy=GapPolicy(),annotations=None,**kwargs):
        super().__init__(*args,**kwargs)
        self.options=options
        self.projector=projector
        self.align_policy=align_policy
        self.gap_policy=gap_policy
        self.annotations=annotations if annotations is not None else Annotations()
        self.projections={}
        self.extras={}
        self.soft={}
        self.soft_at={}
        self.soft_by_edge={}
        self.active_extra=()
        self.selected_soft={}
        self.feature_counts=Counter()

    def compatible_projection(self,a,b):
        return (a.strand==b.strand and clade(a.model) and clade(a.model)==clade(b.model)
                and "unsplit" not in (a.frame,b.frame)
                and ("unknown" in (a.frame,b.frame) or not v3.model_support(a,b)))

    def score_in_frame(self,i,j,skips,pair):
        a,b=self.fragments[i],self.fragments[j]
        model,up,down=pair
        def adjust(fragment,hit,upstream):
            width=max(1,fragment.c_end-fragment.c_start)
            start,end=(hit.end-width,hit.end) if upstream else (hit.end,hit.end+width)
            return replace(fragment,c_start=start,c_end=end,frame="reference",model=model,
                           submodels=frozenset({model}))
        p,q=(adjust(a,up,True),adjust(b,down,False)) if a.strand=="+" else (
             adjust(a,down,False),adjust(b,up,True))
        self.fragments[i],self.fragments[j]=p,q
        try:
            edge=super().make_edge(i,j,skips)
        finally:
            self.fragments[i],self.fragments[j]=a,b
        if not edge:
            return None
        edge=replace(edge,score=edge.score-.7,support="pair_gapped_realign")
        self.projections[edge]=(p,q,up,down)
        return edge

    def base_pieces(self,a,b,skips):
        lower=bisect_left(self.sine_starts,a.end)
        upper=bisect_left(self.sine_starts,b.start)
        pieces=[(start,end) for start,end,_ in self.sines[lower:upper] if end<=b.start]
        for i in skips:
            if i in self.anchors:
                proof=self.anchors[i]
                pieces.append((proof.start,proof.end))
        children={self.child_at[i] for i in skips if i in self.child_at}
        for key in children:
            proof=self.children[key][1]
            pieces.append((max(a.end,proof.start),min(b.start,proof.end)))
        return pieces

    def peeled(self,a,b,skips):
        if not self.active_extra:
            return super().peeled(a,b,skips)
        _,sines=super().peeled(a,b,skips)
        return v3.union_length(self.base_pieces(a,b,skips)+list(self.active_extra)),sines

    def can_skip(self,k,i,j):
        return super().can_skip(k,i,j) or self.soft_eligible(k,i,j)

    def soft_eligible(self,k,i,j):
        if k not in self.soft_at:
            return False
        child=self.soft[self.soft_at[k]]
        a,b=self.fragments[i],self.fragments[j]
        if (a.strand!=b.strand or child.members[0]<=i or child.members[-1]>=j
                or a.end-20>self.fragments[child.members[0]].start
                or self.fragments[child.members[-1]].end>b.start+20):
            return False
        if child.strand!=a.strand:
            return True
        members=[self.fragments[n] for n in child.members]
        direct=[r for r in members if r.strand==child.strand]
        terminal=direct[-1] if child.strand=="+" else direct[0]
        child_div=sum(r.div*r.length for r in direct)/sum(r.length for r in direct)
        u,d=(a,b) if a.strand=="+" else (b,a)
        start=direct[0] if child.strand=="+" else direct[-1]
        restart=(u.model==d.model==start.model and all(r.frame!="unknown" for r in (u,d,start))
                 and start.c_start+100<min(u.c_end,d.c_start))
        return child_div+self.gap_policy.younger<=min(a.div,b.div) and (terminal.wear3<=45 or restart)

    def make_edge(self,i,j,skips):
        a,b=self.fragments[i],self.fragments[j]
        pair=None
        if (self.options.enable_single_consensus_realigner and self.align_policy.enabled
                and b.start-a.end>=-35 and self.compatible_projection(a,b)):
            u,d=(a,b) if a.strand=="+" else (b,a)
            raw_gap=b.start-a.end
            if u.wear3<=35 or min(a.length,b.length)<55 or abs(a.div-b.div)>13:
                return None
            if raw_gap>500:
                coverage=self.base_pieces(a,b,skips)
                if self.pass2 and self.options.enable_generalized_gap_peeling:
                    coverage.extend((r.start,r.end) for r in self.annotations.contained(a.end,b.start))
                    coverage.extend((max(a.end,self.fragments[self.soft[self.soft_at[k]].members[0]].start),
                                     min(b.start,self.fragments[self.soft[self.soft_at[k]].members[-1]].end))
                                    for k in skips if k in self.soft_at)
                if raw_gap-v3.union_length(coverage)>500:
                    return None
            self.feature_counts["alignment_attempted"]+=1
            pair=self.projector.pair(self.genome,self.chrom,u,d)
            if not pair or not all(accepted(p,self.align_policy) for p in pair[1:]):
                self.feature_counts["alignment_rejected"]+=1
                return None

        def score(extra):
            self.active_extra=extra
            try:
                return (self.score_in_frame(i,j,skips,pair) if pair else
                        super(Reconstructor,self).make_edge(i,j,skips))
            finally:
                self.active_extra=()

        if not self.options.enable_generalized_gap_peeling or not self.pass2 or a.strand!=b.strand:
            return score(())
        soft=tuple(sorted({self.soft_at[k] for k in skips if k in self.soft_at
                           and k not in self.short_flags}))
        # A short flagged row can be skipped independently of a larger shadow call.
        soft=tuple(k for k in soft if all(j0 in skips for j0 in self.soft[k].members)
                   and self.soft_eligible(k,i,j))
        soft_regions=tuple((max(a.end,self.fragments[self.soft[k].members[0]].start),
                            min(b.start,self.fragments[self.soft[k].members[-1]].end)) for k in soft)
        required=[k for k in skips if k not in self.child_at and k not in self.anchors
                  and k not in self.short_flags]
        if any(k not in self.soft_at or self.soft_at[k] not in soft for k in required):
            return None
        base=score(soft_regions)
        labels=()
        contained=self.annotations.contained(a.end,b.start)
        if contained:
            existing=self.base_pieces(a,b,skips)+list(soft_regions)
            added=tuple(r for r in contained if v3.union_length(existing+[(r.start,r.end)])>
                         v3.union_length(existing))
            if added:
                candidate=score(soft_regions+tuple((r.start,r.end) for r in added))
                if (candidate and abs(candidate.raw_gap-candidate.removed-candidate.consensus_gap)
                        <=self.gap_policy.residual and (not base or candidate.score>base.score)):
                    base,labels=candidate,added
        if soft and base and (base.consensus_gap>100 or abs(base.raw_gap-base.removed-
                                                         base.consensus_gap)>self.gap_policy.residual):
            return None
        if base:
            if soft:
                self.soft_by_edge[base]=soft
            if labels:
                self.extras[base]=labels
        return base

    def generate(self):
        if not self.options.enable_generalized_gap_peeling or not self.pass2 or not self.soft_at:
            return super().generate()
        for i,a in enumerate(self.fragments):
            self.edges[i]=()
            if i in self.anchors or i in self.child_at:
                continue
            skips=[]
            edges=[]
            for j in range(i+1,min(i+v3.MAX_MEMBERS+1,len(self.fragments))):
                b=self.fragments[j]
                if b.start-a.end>v3.MAX_DISTANCE:
                    break
                protected=j in self.anchors or j in self.child_at
                if not protected and all(self.can_skip(k,i,j) for k in skips):
                    edge=self.make_edge(i,j,tuple(skips))
                    if edge:
                        edges.append(edge)
                if not (protected or j in self.short_flags or j in self.soft_at):
                    break
                skips.append(j)
            self.edges[i]=tuple(edges)

    def comparable_junction(self,previous,edge):
        if not previous:
            return True
        if previous.projection and edge.projection:
            a,offset_a,*_=previous.projection
            b,offset_b,*_=edge.projection
            if a==b and abs(offset_a-offset_b)>12:
                return False
        p=self.projections.get(previous)
        q=self.projections.get(edge)
        if p and q:
            old,new=p[1],q[0]
            return old.model==new.model and (abs(old.c_start-new.c_start)<=45 or
                                             abs(old.c_end-new.c_end)<=45)
        return True

    def build_paths(self):
        if not (self.options.enable_generalized_gap_peeling or
                self.options.enable_single_consensus_realigner):
            return super().build_paths()
        for i in range(len(self.fragments)):
            candidates=[]
            stack=[((i,),(),0.,False,0.)]
            while stack:
                members,edges,score,inverted,child_score=stack.pop()
                if len(members)>=v3.MAX_MEMBERS:
                    continue
                for edge in self.edges[members[-1]]:
                    if edge.kind=="inversion" and inverted:
                        continue
                    if edges and not self.comparable_junction(edges[-1],edge):
                        continue
                    merged=(*members,edge.last)
                    new_edges=(*edges,edge)
                    host=score+edge.score
                    total_child=child_score+sum(self.soft[k].score for k in self.soft_by_edge.get(edge,()))
                    has_inversion=inverted or edge.kind=="inversion"
                    paths=self.evaluate_path(merged,new_edges,host,has_inversion)
                    candidates.extend(replace(path,score=path.score+total_child) for path in paths)
                    stack.append((merged,new_edges,host,has_inversion,total_child))
            self.paths[i]=tuple(candidates)

    def pass1_children(self,first):
        for call in first:
            key=call.members[0]
            proof=self.strict_child(call)
            if proof:
                self.children[key]=call,proof
                self.child_at.update((i,key) for i in call.members)
            elif self.gap_policy.weak_children and key not in self.anchors:
                self.soft[key]=call
                self.soft_at.update((i,key) for i in call.members)
        for i,f in enumerate(self.fragments):
            if (f.row in self.flags and f.length<=250 and i not in self.anchors and
                    i not in self.child_at and not self.endpoints(f.start,f.end,f.strand)):
                self.short_flags.add(i)

    def solve(self):
        if not self.options.enable_generalized_gap_peeling:
            return super().solve()
        first,old_parents=v3.Reconstructor.solve(self)
        self.pass1_children(first)
        self.pass2=True
        self.generate()
        self.build_paths()
        _,choices=self.solve_interval(0,len(self.fragments)-1)
        fixed={c:p for c,p in old_parents.items() if p in self.children}
        parents=dict(fixed)
        selected=[call for call,_ in self.children.values()]
        i=0
        while i<len(self.fragments):
            if i in self.child_at:
                i+=1
                continue
            call=choices[i]
            if call is None:
                f=self.fragments[i]
                selected.append(v3.PathCall((i,),(),f.strand,0,self.anchors.get(i)))
                i+=1
                continue
            selected.append(call)
            for edge in call.edges:
                soft=self.soft_by_edge.get(edge,())
                consumed=set()
                for key in soft:
                    child=self.soft[key]
                    selected.append(child)
                    self.selected_soft[key]=child
                    parents.setdefault(key,i)
                    consumed.update(child.members)
                    for member,old_parent in old_parents.items():
                        if old_parent==key:
                            parents[member]=key
                for j in edge.skips:
                    if j in self.child_at:
                        parents.setdefault(self.child_at[j],i)
                    elif j not in consumed:
                        f=self.fragments[j]
                        selected.append(v3.PathCall((j,),(),f.strand,0,self.anchors.get(j)))
                        if j in self.anchors:
                            parents.setdefault(j,i)
                        else:
                            assert j in self.short_flags
                            self.feature_counts["short_flagged_rows_bypassed"]+=1
            i=call.members[-1]+1
        for call in [*(call for call,_ in self.children.values()),*self.selected_soft.values()]:
            for edge in call.edges:
                if edge not in self.edges[edge.first]:
                    self.edges[edge.first]=(*self.edges[edge.first],edge)
        members=[i for call in selected for i in call.members]
        assert len(members)==len(set(members))==len(self.fragments)
        assert all(parent<child for child,parent in parents.items())
        self.feature_counts["weak_L1_children_peeled"]=len(self.selected_soft)
        self.feature_counts["whole_protected_children_peeled"]=sum(
            child in self.children and child not in fixed for child in parents)
        return sorted(selected,key=lambda c:c.members[0]),parents
