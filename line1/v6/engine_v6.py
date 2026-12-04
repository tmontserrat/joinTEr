"""Switchable LINEpedia v6 rules layered on the archived v5 reconstructor."""
from dataclasses import dataclass
from math import log1p
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
V5 = HERE.parent/"v5"
sys.path.insert(0,str(V5))
from v5_engine import Reconstructor as V5Engine, SUITE as BASE_SUITE, v3
from projector import CommonProjector, accepted

@dataclass(frozen=True)
class Options:
    enable_junction_only_inversions: bool = False
    enable_divergence_aware_aligner: bool = False

SUITE = {"v5":Options(), "junction":Options(True,False),
         "div_aligner":Options(False,True), "both":Options(True,True)}

@dataclass(frozen=True)
class IdentityPolicy:
    hard_floor: float
    tolerance: float

    def floor(self, divergence, nominal=.83):
        return min(nominal, max(self.hard_floor, .98-divergence/100-self.tolerance))

    def accepts(self, fragment, hit, old):
        return (old.enabled and hit and hit.coverage>=old.coverage
                and hit.uniqueness>=old.uniqueness and hit.identity>=self.floor(fragment.div,old.identity))


def identity_pair(up,down,hits,old,policy):
    # Relax only when the pair needs a coordinate rescue. Resolved cross-model
    # joins retain v5's identity guard in light of their independent vetoes.
    if "unknown" not in (up.frame,down.frame):
        return all(accepted(h,old) for h in hits)
    return all(policy.accepts(f,h,old) for f,h in zip((up,down),hits))

@dataclass(frozen=True)
class JunctionPolicy:
    gap: int
    overlap: int
    deletion: int
    divergence: float
    enabled: bool = True

def junction_features(left,right,raw_gap=None,forced_strand=None):
    """Features in genomic order, with an explicitly oriented 5′ and 3′ arm."""
    if (left.strand,right.strand)!=("-","+") or min(left.length,right.length)<75:
        return
    if not v3.model_support(left,right):
        return
    gap=right.start-left.end if raw_gap is None else raw_gap
    for strand, inverted, direct in (("+",left,right),("-",right,left)):
        if forced_strand and strand!=forced_strand:
            continue
        if (inverted.c_start+15>=direct.c_start or inverted.c_end+15>=direct.c_end
                or inverted.wear3<150):
            continue
        yield strand,gap,direct.c_start-inverted.c_end,abs(left.div-right.div)

def strength(gap,delta,div):
    return 1.55-.40*log1p(abs(delta)/10)-abs(gap)/45-div/5

def matches(features,policy):
    _,gap,delta,div=features
    return (policy.enabled and -min(12,policy.gap)<=gap<=policy.gap
            and -policy.overlap<=delta<=policy.deletion and div<=policy.divergence
            and strength(gap,delta,div)>0)

class CachedProjector(CommonProjector):
    def load(self,path):
        previous = V5 / path.relative_to(HERE)
        super().load(path if path.exists() else previous)

class Reconstructor(V5Engine):
    def __init__(self,*args,v6=Options(),identity_policy=None,junction_policy=None,**kwargs):
        super().__init__(*args,**kwargs)
        self.v6=v6
        self.identity_policy=identity_policy
        self.junction_policy=junction_policy
        self.junction_paths=set()

    def evaluate_path(self,members,edges,score,inverted):
        archived = tuple(super().evaluate_path(members,edges,score,inverted))
        yield from archived
        if (archived or not inverted or not self.v6.enable_junction_only_inversions
                or not self.junction_policy.enabled):
            return
        junction=next(edge for edge in edges if edge.kind=="inversion")
        left,right=(self.fragments[i] for i in (junction.first,junction.last))
        first,last=(self.fragments[i] for i in (members[0],members[-1]))
        for feats in junction_features(left,right,junction.raw_gap):
            strand,gap,delta,div=feats
            terminal=last if strand=="+" else first
            if terminal.wear3>90 or not matches(feats,self.junction_policy):
                continue
            path_score=score-junction.score+strength(gap,delta,div)
            if path_score>0:
                self.junction_paths.add((members,edges,strand))
                yield v3.PathCall(members,edges,strand,path_score)

    def make_edge(self,i,j,skips):
        # Preserve the v5 entry point when the alignment switch is disabled.
        if not self.v6.enable_divergence_aware_aligner:
            return super().make_edge(i,j,skips)
        return self.make_divergence_edge(i,j,skips)

    def make_divergence_edge(self,i,j,skips):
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
            if not pair or not identity_pair(u,d,pair[1:],self.align_policy,self.identity_policy):
                self.feature_counts["alignment_rejected"]+=1
                return None

        def score(extra):
            self.active_extra=extra
            try:
                return (self.score_in_frame(i,j,skips,pair) if pair else
                        super(V5Engine,self).make_edge(i,j,skips))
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

