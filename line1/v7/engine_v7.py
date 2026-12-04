"""Independent native-frame and inversion-geometry switches layered on frozen v6."""
from dataclasses import dataclass,replace
from math import log1p

from dev_scope import HERE,OUT,DEV,v3,read_tsv
from engine_v6 import Reconstructor as V6Engine, matches as archived_matches, junction_features
from projector import clade

@dataclass(frozen=True)
class Switches:
    enable_align_native_frames: bool=False
    enable_calibrated_inversion_geometry: bool=False

CONFIGS={"align_native":Switches(True,False),"inv_geom":Switches(False,True),"v7":Switches(True,True)}

@dataclass(frozen=True)
class NativeTips:
    start: int
    end: int
    components: frozenset
    exact: bool

@dataclass(frozen=True)
class NativePolicy:
    resolved_tolerance: int
    model_divergence_delta: int
    require_exact_cross_model: bool
    same_age_cross_model: bool=True
    colinear_max_divergence: float=100.

@dataclass(frozen=True)
class GeometryPolicy:
    min_inverted_length: int
    short_gap: int
    short_del: int
    long_gap: int
    overlap: int
    deletion: int
    divergence: int

@dataclass(frozen=True)
class Turn:
    strand: str
    gap: int
    delta: int
    age_delta: float
    inverted_length: int
    direct_length: int

def load_native(chrom):
    assert chrom in DEV
    path=HERE/"input"/f"{chrom}.native.tsv"
    if not path.is_file():
        return {}
    return {int(r["row"]):NativeTips(int(r["source_c_start"]),int(r["source_c_end"]),
                                    frozenset(r["source_models"].split(",")),r["exact_source"]=="1")
            for r in read_tsv(path)}

def native_pair(a,b,coords,policy):
    """Native endpoints have already been checked for unique coordinate support."""
    if policy.model_divergence_delta<0:
        return None
    if a.strand==b.strand and max(a.div,b.div)>policy.colinear_max_divergence:
        return None
    x,y=(coords.get(r.row) for r in (a,b))
    family=clade(a.model)
    if not x or not y or not family or family!=clade(b.model):
        return None
    if any(clade(label)!=family for t in (x,y) for label in t.components):
        return None
    if a.model!=b.model:
        if policy.same_age_cross_model and a.age!=b.age:
            return None
        if abs(a.div-b.div)>policy.model_divergence_delta:
            return None
        if policy.require_exact_cross_model and (not x.exact or not y.exact) and not x.components&y.components:
            return None
    for f,t in ((a,x),(b,y)):
        if f.frame!="unknown" and max(abs(f.c_start-t.start),abs(f.c_end-t.end))>policy.resolved_tolerance:
            return None
    return x,y

def mapped_fragments(a,b,tips):
    # The archived native component offsets map both fragments onto the same
    # clade reference axis. Keep the original repeat models in output.
    return tuple(replace(f,c_start=t.start,c_end=t.end,frame="reference",model=a.model)
                 for f,t in zip((a,b),tips))

def oriented_turns(left,right,raw_gap=None):
    """Enumerate structural orientations before applying an arm length gate."""
    if (left.strand,right.strand)!=("-","+") or not v3.model_support(left,right):
        return
    gap=right.start-left.end if raw_gap is None else raw_gap
    for strand,inv,direct in (("+",left,right),("-",right,left)):
        if (inv.c_start+15>=direct.c_start or inv.c_end+15>=direct.c_end
                or inv.wear3<150):
            continue
        yield Turn(strand,gap,direct.c_start-inv.c_end,abs(left.div-right.div),inv.length,direct.length)

def geometry_score(f):
    return 1.50-.38*log1p(abs(f.delta)/16)-abs(f.gap)/42-f.age_delta/5

def relaxed_geometry(f,p,base):
    if f.direct_length<75 or f.inverted_length<p.min_inverted_length or f.age_delta>p.divergence:
        return False
    if f.inverted_length<75:
        if not -4<=f.gap<=p.short_gap or not -base.overlap<=f.delta<=p.short_del:
            return False
    else:
        if not -8<=f.gap<=p.long_gap or not -p.overlap<=f.delta<=p.deletion:
            return False
        if -base.overlap<=f.delta<=base.deletion:
            return False
    return geometry_score(f)>0

def intrinsic_base(left,right,base,gap=None):
    return any(archived_matches(x,base) for x in junction_features(left,right,gap))

class Reconstructor(V6Engine):
    def __init__(self,*args,switches=Switches(),native=None,native_policy=None,geometry_policy=None,**kwargs):
        super().__init__(*args,**kwargs)
        self.v7=switches
        self.native=native if native is not None else {}
        self.native_policy=native_policy
        self.geometry_policy=geometry_policy
        self.native_edges={}
        self.extended_paths=set()

    def make_edge(self,i,j,skips):
        a,b=self.fragments[i],self.fragments[j]
        use_native=self.v7.enable_align_native_frames and (
             (a.strand==b.strand and self.compatible_projection(a,b)) or
             ((a.strand,b.strand)==("-","+") and not v3.model_support(a,b)))
        tips=native_pair(a,b,self.native,self.native_policy) if use_native else None
        if use_native:
            self.feature_counts["native_eligible"]+=1
            if not tips:
                self.feature_counts["native_quality_fallback"]+=1
        if tips:
            self.feature_counts["native_available"]+=1
            self.fragments[i],self.fragments[j]=mapped_fragments(a,b,tips)
        try:
            edge=super().make_edge(i,j,skips)
            if not edge and self.v7.enable_calibrated_inversion_geometry and not skips:
                left,right=self.fragments[i],self.fragments[j]
                turns=oriented_turns(left,right)
                f=next((x for x in turns if relaxed_geometry(x,self.geometry_policy,self.junction_policy)),None)
                if f:
                    edge=v3.Edge(i,j,"inversion",0.,f.gap,0,abs(f.delta),(),(),"v7_intrinsic")
        finally:
            self.fragments[i],self.fragments[j]=a,b
        if edge and tips:
            previous=edge
            if a.strand==b.strand:
                edge=replace(edge,score=edge.score-.7,support="align_native_clade")
            else:
                edge=replace(edge,support="align_native_clade" if edge.support!="v7_intrinsic" else edge.support)
            self.native_edges[edge]=(a,b,*tips)
            if previous in self.soft_by_edge:
                self.soft_by_edge[edge]=self.soft_by_edge[previous]
            if previous in self.extras:
                self.extras[edge]=self.extras[previous]
        return edge

    def comparable_junction(self,previous,edge):
        if not super().comparable_junction(previous,edge) or previous is None:
            return previous is None
        prior=self.native_edges.get(previous)
        follow=self.native_edges.get(edge)
        p=self.projections.get(previous)
        q=self.projections.get(edge)
        if prior and q:
            tip, row=prior[3],q[0]
        elif follow and p:
            tip,row=follow[2],p[1]
        else:
            return True
        return min(abs(tip.start-row.c_start),abs(tip.end-row.c_end))<=45

    def evaluate_path(self,members,edges,score,inverted):
        if not inverted:
            yield from super().evaluate_path(members,edges,score,inverted)
            return
        junction=next(e for e in edges if e.kind=="inversion")
        i,j=junction.first,junction.last
        natives=self.native_edges.get(junction)
        left,right=self.fragments[i],self.fragments[j]
        if natives:
            self.fragments[i],self.fragments[j]=mapped_fragments(*natives[:2],natives[2:])
        try:
            ordinary=tuple(super().evaluate_path(members,edges,score,inverted)) if junction.support!="v7_intrinsic" else ()
            yield from ordinary
            if ordinary or not self.v7.enable_calibrated_inversion_geometry:
                return
            first,last=(self.fragments[k] for k in (members[0],members[-1]))
            for f in oriented_turns(self.fragments[i],self.fragments[j],junction.raw_gap):
                terminal=last if f.strand=="+" else first
                if terminal.wear3>90 or not relaxed_geometry(f,self.geometry_policy,self.junction_policy):
                    continue
                value=score-junction.score+geometry_score(f)
                if value>0:
                    key=(members,edges,f.strand)
                    self.extended_paths.add(key)
                    self.junction_paths.add(key)
                    yield v3.PathCall(members,edges,f.strand,value)
        finally:
            self.fragments[i],self.fragments[j]=left,right

    def strict_child(self,call):
        if (call.members,call.edges,call.strand) in self.extended_paths:
            return None
        return super().strict_child(call)
