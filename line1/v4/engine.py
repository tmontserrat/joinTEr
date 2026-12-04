"""Switchable extension of the frozen LINEpedia v3 engine."""
from bisect import bisect_left
from collections import Counter
from dataclasses import dataclass
from itertools import takewhile
import sys

from settings import HERE, V3
sys.path.insert(0,str(V3))

import reconstruct as v3
from failure_funnel import TracedAligner
from orf2_alias_probe import clade, consensus_overlap
from boundary import Policy, candidates, endpoints, oriented_windows, pick


@dataclass(frozen=True)
class Switches:
    enable_orf2_alias_rescue: bool = False
    enable_element_level_peeling: bool = False
    enable_relaxed_inversion_boundary: bool = False


SUITE = {
    "v3": Switches(),
    "orf2": Switches(enable_orf2_alias_rescue=True),
    "peeling": Switches(enable_element_level_peeling=True),
    "boundary": Switches(enable_relaxed_inversion_boundary=True),
    "v4": Switches(True,True,True),
}


def nearest_orf2(model, native, components):
    family = clade(model)
    eligible = [part for name,part in components.items()
                if family and name.endswith("_orf2") and clade(name) == family]
    def rank(component):
        stem = component[2].removesuffix("_orf2")
        prefix = sum(1 for _ in takewhile(lambda pair: pair[0] == pair[1], zip(stem,model)))
        overlap,length = consensus_overlap(component,native)
        return (-int(stem == model),-prefix,-overlap,-length,component[2])
    return min(eligible,key=rank,default=None)


class Aligner(TracedAligner):
    """Add one Dfam library-derived component on first use of a model."""
    def __init__(self, augment, trace=False):
        super().__init__(v3.ROOT/"line_domain_pilot/resources")
        self.components = {part[2]:part for values in self.models.values() for part in values}
        self.augment = augment
        self.seen = set()
        self.trace = trace
        self.failures = Counter()

    def project(self, model, query, known_boundary, from_end):
        if self.augment and model not in self.seen:
            self.seen.add(model)
            component = nearest_orf2(model,self.models[model],self.components)
            if component and component not in self.models[model]:
                self.models[model].append(component)
        self.last_failure = ""
        placement = super().project(model,query,known_boundary,from_end)
        if self.trace and not placement:
            self.failures[self.last_failure] += 1
        return placement


def read_input(chrom):
    v3.HERE = HERE
    return v3.read_set(chrom)


def flagged_rows(chrom):
    from failure_funnel import read_tsv
    return {int(r["rm_row"]) for r in read_tsv(HERE/"input"/f"{chrom}.line.tsv")
            if r["overlap_flag"] == "*" and int(r["length"]) <= 250}


class Reconstructor(v3.Reconstructor):
    def __init__(self, chrom, fragments, sines, genome, preference, switches, policy=Policy(),
                 aligner=None, flags=()):
        super().__init__(chrom,fragments,sines,genome,preference,3,aligner)
        self.switches = switches
        self.policy = policy
        self.flags = flags
        self.children = {}
        self.child_at = {}
        self.short_flags = set()
        self.relaxed_proofs = {}
        self.relaxed_checked = set()
        self.strict_proof_cache = {}
        self.pass2 = False

    def endpoints(self, start, end, strand):
        key = start,end,strand
        if key not in self.strict_proof_cache:
            self.strict_proof_cache[key] = super().endpoints(start,end,strand)
        return self.strict_proof_cache[key]

    def evaluate_path(self, members, edges, score, inverted):
        strict = list(super().evaluate_path(members,edges,score,inverted))
        yield from strict
        if (strict or not self.switches.enable_relaxed_inversion_boundary or not inverted
                or self.policy == Policy() or score + v3.INVERSION_END_BONUS <= 0):
            return
        first,last = members[0],members[-1]
        a,b = self.fragments[first],self.fragments[last]
        junction = next(edge for edge in edges if edge.kind == "inversion")
        left,right = self.fragments[junction.first],self.fragments[junction.last]
        for strand,terminal,flipped,direct in (("+",b,left,right),("-",a,right,left)):
            if (terminal.wear3 > 45 or flipped.c_start >= direct.c_start
                    or abs(flipped.c_end-direct.c_start)>425):
                continue
            key = first,last,strand
            if key not in self.relaxed_checked:
                self.relaxed_checked.add(key)
                windows = oriented_windows(self.genome,self.chrom,a.start,b.end,strand)
                hit = pick(candidates(*windows),self.policy,self.preference)
                if hit and not hit.strict:
                    self.relaxed_proofs[key] = hit
            hit = self.relaxed_proofs.get(key)
            if hit:
                yield v3.PathCall(members,edges,strand,score+v3.INVERSION_END_BONUS,
                                  endpoints(hit,a.start,b.end,strand))

    def strict_child(self, call):
        if len(call.members) < 2:
            return None
        a,b = (self.fragments[i] for i in (call.members[0],call.members[-1]))
        if (b if call.strand == "+" else a).wear3>45:
            return None
        if not self.endpoints(a.start,b.end,call.strand):
            return None
        _,margin = self.alternative(call)
        return self.endpoints(a.start,b.end,call.strand) if margin > .6 else None

    def can_skip(self, k, i, j):
        a,b = (self.fragments[n] for n in (i,j))
        if k in self.child_at:
            call,proof = self.children[self.child_at[k]]
            return (i < call.members[0] and call.members[-1] < j
                    and a.end-20 <= proof.start and proof.end <= b.start+20)
        if k in self.anchors:
            proof = self.anchors[k]
            return a.end <= proof.start and proof.end <= b.start
        return k in self.short_flags

    def peeled(self, a, b, skips):
        if not self.pass2:
            return super().peeled(a,b,skips)
        lo = bisect_left(self.sine_starts,a.end)
        hi = bisect_left(self.sine_starts,b.start)
        sines = [(s,e,key) for s,e,key in self.sines[lo:hi] if e<=b.start]
        pieces = [(s,e) for s,e,_ in sines]
        for key in {self.child_at[n] for n in skips if n in self.child_at}:
            proof = self.children[key][1]
            pieces.append((max(a.end,proof.start),min(b.start,proof.end)))
        for n in skips:
            if n in self.anchors:
                proof = self.anchors[n]
                pieces.append((proof.start,proof.end))
        return v3.union_length(pieces),tuple(key for _,_,key in sines)

    def generate(self):
        if not self.pass2:
            return super().generate()
        for i,a in enumerate(self.fragments):
            self.edges[i] = ()
            if i in self.anchors or i in self.child_at:
                continue
            skips = []
            edges = []
            for j in range(i+1,min(i+v3.MAX_MEMBERS+1,len(self.fragments))):
                b = self.fragments[j]
                if b.start-a.end>v3.MAX_DISTANCE:
                    break
                is_protected = j in self.anchors or j in self.child_at
                if not is_protected and all(self.can_skip(k,i,j) for k in skips):
                    edge = self.make_edge(i,j,tuple(skips))
                    if edge is not None:
                        edges.append(edge)
                if not (is_protected or j in self.short_flags):
                    break
                skips.append(j)
            self.edges[i] = tuple(edges)

    def alternative(self, call):
        partition,margin = super().alternative(call)
        if not self.pass2 or not partition:
            return partition,margin
        child_by_row = {self.fragments[n].row:key for n,key in self.child_at.items()
                        if call.members[0] <= n <= call.members[-1]}
        used = set()
        result = []
        for group in partition:
            remain = []
            for row in group:
                key = child_by_row.get(row)
                if key is None:
                    remain.append(row)
                elif key not in used:
                    used.add(key)
                    result.append(tuple(self.fragments[i].row for i in self.children[key][0].members))
            if remain:
                result.append(tuple(remain))
        return result,margin

    def solve(self):
        first,parents = super().solve()
        if not self.switches.enable_element_level_peeling:
            return first,parents
        for call in first:
            proof = self.strict_child(call)
            if proof:
                key = call.members[0]
                self.children[key] = (call,proof)
                self.child_at.update((n,key) for n in call.members)
        for i,fragment in enumerate(self.fragments):
            if (fragment.row in self.flags and fragment.length <= 250 and i not in self.anchors
                    and i not in self.child_at
                    and not self.endpoints(fragment.start,fragment.end,fragment.strand)):
                self.short_flags.add(i)
        if not self.children and not self.short_flags:
            return first,parents

        self.pass2 = True
        self.generate()
        self.build_paths()
        _,choices = self.solve_interval(0,len(self.fragments)-1)
        # Protected children are constant across all competing host partitions.
        selected = [call for call,_ in self.children.values()]
        fixed_parents = {c:p for c,p in parents.items() if p in self.children}
        parents = dict(fixed_parents)
        i = 0
        while i < len(self.fragments):
            if i in self.child_at:
                i += 1
                continue
            call = choices[i]
            if call is None:
                f = self.fragments[i]
                selected.append(v3.PathCall((i,),(),f.strand,0,self.anchors.get(i)))
                i += 1
                continue
            selected.append(call)
            for edge in call.edges:
                for j in edge.skips:
                    if j in self.child_at:
                        parents.setdefault(self.child_at[j],i)
                    else:
                        f = self.fragments[j]
                        selected.append(v3.PathCall((j,),(),f.strand,0,self.anchors.get(j)))
                        if j in self.anchors:
                            parents.setdefault(j,i)
                        else:
                            self.audit["short_flagged_rows_bypassed"] += 1
            i = call.members[-1]+1
        for call,_ in self.children.values():
            for edge in call.edges:
                self.edges[edge.first] = (*self.edges[edge.first],edge)
        members = [i for call in selected for i in call.members]
        assert len(members) == len(set(members)) == len(self.fragments)
        assert all(parent < child for child,parent in parents.items())
        self.audit["whole_protected_children_peeled"] += sum(
            child in self.children and child not in fixed_parents for child in parents)
        return sorted(selected,key=lambda p:p.members[0]),parents


class ElementWriter:
    def __init__(self, writer, relaxed):
        self.writer = writer
        self.relaxed = relaxed
        self.transferred = 0

    def writerow(self,row):
        row = list(row)
        if row[0] in self.relaxed and row[6] == "T1":
            row[6] = "T3"
            self.transferred += 1
        self.writer.writerow(row)


def write_calls(engine,calls,parents,writers,rule_writer):
    relaxed = {}
    for call in calls:
        first,last = call.members[0],call.members[-1]
        key = first,last,call.strand
        hit = engine.relaxed_proofs.get(key)
        if hit and call.ends and not engine.endpoints(
                engine.fragments[first].start,engine.fragments[last].end,call.strand):
            identifier = f"LP1:{engine.chrom}:{engine.fragments[first].row}"
            relaxed[identifier] = hit
            rule_writer.writerow((identifier,engine.chrom,"relaxed_inversion_boundary",
                                  hit.spacer,hit.tail,hit.tsd,hit.delta5,hit.delta3))
    handle,writer = writers["elements"]
    adjusted = ElementWriter(writer,relaxed)
    writers_for_v3 = {**writers,"elements":(handle,adjusted)}
    counts,audit = v3.write_calls(engine,calls,parents,writers_for_v3)
    if adjusted.transferred:
        counts["T1"] -= adjusted.transferred
        counts["T3"] = counts.get("T3",0)+adjusted.transferred
    counts["relaxed_inversions"] = len(relaxed)
    return counts,audit
