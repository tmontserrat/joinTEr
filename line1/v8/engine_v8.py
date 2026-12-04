"""LINEpedia v8 switch-gated reconstructor layered cleanly on frozen v7."""
import reconstruct as v3
from engine_v7 import Reconstructor as V7Engine, mapped_fragments, native_pair
from rules_v8 import (
    V8Switches, TwinPrimingPolicy, UnknownFrameInvPolicy,
    UnknownFrameInversionAligner, unk_inv_edge_value,
    find_imperfect_tsd, twin_priming_turns, tsd_inversion_eligible,
    utr3_tip_rescue_check, tsd_colinear_eligible,
)


class Reconstructor(V7Engine):
    def __init__(self, *args, v8_switches=V8Switches(), twin_policy=TwinPrimingPolicy(),
                 unk_inv_policy=UnknownFrameInvPolicy(), **kwargs):
        super().__init__(*args, **kwargs)
        self.v8 = v8_switches
        self.twin_policy = twin_policy
        self.unk_inv_policy = unk_inv_policy
        self.unk_aligner = (UnknownFrameInversionAligner(self.projector)
                            if self.v8.anchored_unknown_frame_inversion else None)
        self.v8_edges = {}
        self.twin_turns_by_edge = {}
        self.tsd_inv_by_edge = {}
        self.unk_inv_by_edge = {}
        self.tsd_col_by_edge = {}
        self.v8_paths = {}        # (members, edges, strand) -> rule_label
        self.unk_inv_paths = {}   # (members, edges, strand) -> (junction_edge, UnknownInvObs)
        self.imperfect_tsd_cache = {}

    def imperfect_endpoints(self, start, end, strand, min_exact=8, min_mm1=12):
        key = (start, end, strand, min_exact, min_mm1)
        if key not in self.imperfect_tsd_cache:
            self.imperfect_tsd_cache[key] = find_imperfect_tsd(
                self.genome, self.chrom, start, end, strand, self.preference,
                min_exact=min_exact, min_mm1=min_mm1,
            )
        return self.imperfect_tsd_cache[key]

    def make_edge(self, i, j, skips):
        edge = super().make_edge(i, j, skips)
        if not self.v8.any_enabled() or not self.pass2:
            return edge
        a, b = self.fragments[i], self.fragments[j]
        raw_gap = b.start - a.end

        # --- Opposite-strand (-, +) inversion switches ---
        if a.strand != b.strand:
            if skips or (a.strand, b.strand) != ("-", "+"):
                return edge
            la, lb = a, b
            tips = None
            if not v3.model_support(a, b) and self.v7.enable_align_native_frames:
                tips = native_pair(a, b, self.native, self.native_policy)
                if tips:
                    la, lb = mapped_fragments(a, b, tips)

            # Switch 2 (+ optional Switch 5 near3): twin_priming_geometry
            tp_hits = {}
            if self.v8.twin_priming_geometry or self.v8.near3_inversion:
                for st, subrule, sc, delta, zd in twin_priming_turns(
                    la, lb, raw_gap, self.junction_policy, self.twin_policy,
                    allow_near3=self.v8.near3_inversion,
                ):
                    if subrule != "near3_wear3" and not self.v8.twin_priming_geometry:
                        continue
                    if st not in tp_hits or sc > tp_hits[st][1]:
                        tp_hits[st] = (subrule, sc, delta, zd)

            # Switch 1: tsd_mismatch_inversion
            tsd_orients = ()
            if self.v8.tsd_mismatch_inversion:
                tsd_orients = tsd_inversion_eligible(la, lb, raw_gap, allow_near3=self.v8.near3_inversion)

            # Switch 6 (T4-only, strictly unknown-frame inverted partner not already handled by v7/Switches 1-5)
            unk_hits = {}
            if (self.v8.anchored_unknown_frame_inversion and self.unk_inv_policy.enabled
                    and not tp_hits and (a.frame == "unknown" or b.frame == "unknown")):
                for obs in self.unk_aligner.inversion(self.genome, self.chrom, a, b, raw_gap, self.native):
                    if self.unk_inv_policy.accepts(obs) and unk_inv_edge_value(obs) > 0:
                        if obs.strand not in unk_hits or unk_inv_edge_value(obs) > unk_inv_edge_value(unk_hits[obs.strand]):
                            unk_hits[obs.strand] = obs

            if not tp_hits and not tsd_orients and not unk_hits:
                return edge

            if edge is None:
                if tp_hits:
                    support, delta0 = "v8_twin_priming", next(iter(tp_hits.values()))[2]
                elif tsd_orients:
                    support, delta0 = "v8_tsd_inv", tsd_orients[0][1]
                else:
                    support, delta0 = "v8_unk_inv", next(iter(unk_hits.values())).delta
                edge = v3.Edge(i, j, "inversion", 0.0, raw_gap, 0, abs(delta0), (), (), support)
                if tips:
                    self.native_edges[edge] = (a, b, *tips)

            if tp_hits:
                self.twin_turns_by_edge[edge] = tp_hits
            if tsd_orients:
                self.tsd_inv_by_edge[edge] = tsd_orients
            if unk_hits:
                self.unk_inv_by_edge[edge] = unk_hits
            return edge

        # --- Same-strand colinear switches ---
        if edge is not None and edge.score > 0:
            return edge
        if skips:
            return edge

        # Switch 3: 3'-UTR poly-A-signal microsatellite split rescue
        if self.v8.utr3_tip_rescue:
            hit = utr3_tip_rescue_check(self.genome, self.chrom, a, b)
            if hit is not None:
                sc, rg, cg, at_frac = hit
                rescued = v3.Edge(i, j, "colinear", sc, rg, 0, cg, (), (), "v8_3prime_utr_tip")
                self.v8_edges[rescued] = dict(rule="3prime_utr_tip_rescue", at_frac=at_frac, score=sc)
                return rescued

        # Switch 4: Outer-TSD-verified colinear rescue
        if self.v8.tsd_colinear_rescue:
            removed, sines = self.peeled(a, b, ())
            covered = self.base_pieces(a, b, ())
            repeats = [r for r in self.annotations.contained(a.end, b.start)
                       if v3.union_length(covered + [(r.start, r.end)]) > removed]
            peeled_total = v3.union_length(covered + [(r.start, r.end) for r in repeats])
            eff_gap = raw_gap - peeled_total
            elig = tsd_colinear_eligible(a, b, eff_gap)
            if elig is not None:
                cg, zd = elig
                cand = v3.Edge(i, j, "colinear", 0.0, raw_gap, peeled_total, cg, (), sines, "v8_tsd_colinear")
                self.tsd_col_by_edge[cand] = (cg, zd)
                if repeats:
                    self.extras[cand] = tuple(repeats)
                return cand

        return edge

    def evaluate_path(self, members, edges, score, inverted):
        if not self.v8.any_enabled() or not self.pass2:
            yield from super().evaluate_path(members, edges, score, inverted)
            return

        # Switch 4 paths (must pass outer <=1-mm TSD)
        tsd_col_edges = [e for e in edges if e in self.tsd_col_by_edge]
        if tsd_col_edges:
            if not inverted:
                first, last = members[0], members[-1]
                a, b = self.fragments[first], self.fragments[last]
                st = a.strand
                term = b if st == "+" else a
                if term.wear3 <= 45:
                    hit = self.imperfect_endpoints(a.start, b.end, st, min_exact=10, min_mm1=13)
                    if hit is not None:
                        bonus = 1.8 if hit.mismatches == 0 else 1.2
                        total = score + bonus * len(tsd_col_edges)
                        if total > 0:
                            key = (members, edges, st)
                            self.v8_paths[key] = "tsd_colinear_rescue"
                            yield v3.PathCall(members, edges, st, total, hit.ends)
            return

        junction = next((e for e in edges if e.kind == "inversion"), None) if inverted else None
        v8_only_inv = bool(junction and junction.support in {"v8_twin_priming", "v8_tsd_inv", "v8_unk_inv"})
        ordinary = () if v8_only_inv else tuple(super().evaluate_path(members, edges, score, inverted))
        for p in ordinary:
            if any(e in self.v8_edges for e in edges):
                self.v8_paths[(p.members, p.edges, p.strand)] = "3prime_utr_tip_rescue"
            yield p

        if not junction:
            return
        prior_strands = {p.strand for p in ordinary}
        first, last = members[0], members[-1]
        a, b = self.fragments[first], self.fragments[last]

        # Switch 1: tsd_mismatch_inversion
        if junction in self.tsd_inv_by_edge:
            for st, delta, zd in self.tsd_inv_by_edge[junction]:
                if st in prior_strands:
                    continue
                terminal = b if st == "+" else a
                if terminal.wear3 > 90:
                    continue
                hit = self.imperfect_endpoints(a.start, b.end, st, min_exact=8, min_mm1=12)
                if hit is not None:
                    val = score - junction.score + (2.0 if hit.mismatches == 0 else 1.4) - zd / 6.0
                    if val > 0:
                        key = (members, edges, st)
                        self.v8_paths[key] = "tsd_mismatch_inversion"
                        self.extended_paths.add(key)
                        prior_strands.add(st)
                        yield v3.PathCall(members, edges, st, val, hit.ends)

        # Switch 2 (+ optional Switch 5 near3): twin_priming_geometry
        if junction in self.twin_turns_by_edge:
            for st, (subrule, sc, delta, zd) in self.twin_turns_by_edge[junction].items():
                if st in prior_strands:
                    continue
                terminal = b if st == "+" else a
                if terminal.wear3 > 90:
                    continue
                val = score - junction.score + sc
                if val > 0:
                    key = (members, edges, st)
                    self.v8_paths[key] = f"twin_priming:{subrule}"
                    self.extended_paths.add(key)
                    prior_strands.add(st)
                    yield v3.PathCall(members, edges, st, val)

        # Switch 6 (T4-only): anchored_unknown_frame_inversion (only if strand not already covered!)
        if junction in self.unk_inv_by_edge:
            for st, obs in self.unk_inv_by_edge[junction].items():
                if st in prior_strands:
                    continue
                terminal = b if st == "+" else a
                if terminal.wear3 > 90:
                    continue
                val = score - junction.score + unk_inv_edge_value(obs)
                if val > 0:
                    key = (members, edges, st)
                    self.v8_paths[key] = "anchored_unknown_frame_inversion"
                    self.unk_inv_paths[key] = (junction, obs)
                    self.extended_paths.add(key)
                    prior_strands.add(st)
                    yield v3.PathCall(members, edges, st, val)

    def strict_child(self, call):
        if (call.members, call.edges, call.strand) in self.v8_paths:
            return None
        return super().strict_child(call)

    def alternative(self, call):
        """Force explicit split alternative for Switch 6 (unk_inv) T4 calls."""
        key = (call.members, call.edges, call.strand)
        rec = self.unk_inv_paths.get(key)
        if rec is None:
            return super().alternative(call)
        first = call.members[0]
        existing = self.paths[first]
        self.paths[first] = tuple(opt for opt in existing if opt.members != call.members or opt == call)
        try:
            groups, margin = super().alternative(call)
        finally:
            self.paths[first] = existing
        if not groups or any(set(g) == {self.fragments[k].row for k in call.members} for g in groups):
            split_idx = rec[0].last
            groups = []
            for k in call.members:
                if not groups or k == split_idx:
                    groups.append([])
                groups[-1].append(self.fragments[k].row)
        return groups, margin
