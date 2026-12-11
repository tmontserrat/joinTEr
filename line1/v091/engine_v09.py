"""LINEpedia v0.9 switch-gated reconstructor layered cleanly on copied v0.8 base."""
from dataclasses import replace
from math import log1p
from pathlib import Path
import sys

SRC_DIR = Path(__file__).resolve().parent
V8_BASE = SRC_DIR.parent
for p in (str(SRC_DIR), str(V8_BASE / "v8"), str(V8_BASE / "v7"), str(V8_BASE / "v6"),
          str(V8_BASE / "v5"), str(V8_BASE / "v4"), str(V8_BASE)):
    if p not in sys.path:
        sys.path.insert(0, p)

import reconstruct as v3
from engine_v7 import mapped_fragments, native_pair as v7_native_pair
from engine_v8 import Reconstructor as V8Engine
from projector import clade
from rules_v8 import (
    twin_priming_turns, tsd_inversion_eligible,
    utr3_tip_rescue_check, tsd_colinear_eligible,
    unk_inv_edge_value, z_div_score,
)
from rules_v09 import (
    V09Switches, div_compatible, mean_divergence, native_pair_v09,
    v09_twin_priming_turns, colinear_internal_deletion_check,
    colinear_advancing_overlap_check, age_aware_colinear_penalty,
    ancient_non_tsd_inv_reject,
)


class ReconstructorV09(V8Engine):
    def __init__(self, *args, v09_switches=V09Switches(), **kwargs):
        super().__init__(*args, **kwargs)
        self.v09 = v09_switches
        self.v09_paths = {}        # (members, edges, strand) -> rule_label
        self.v09_edges = {}        # edge -> dict(rule=...)
        self.v09_inv_turns = {}    # edge -> {strand: (subrule, sc, delta, zd)}
        self.v09_tsd_inv = {}      # edge -> tuple((strand, delta, zd))
        self.v09_same_era_soft = set()

    def _native_pair(self, a, b):
        if not (self.v09.native_clade_any or self.v09.cross_age_same_clade):
            return v7_native_pair(a, b, self.native, self.native_policy)
        return native_pair_v09(
            a, b, self.native, self.native_policy,
            clade_any=self.v09.native_clade_any,
            cross_age=self.v09.cross_age_same_clade,
        )

    def _peeled_gap_for_pair(self, a, b, skips):
        """Compute effective genomic gap subtracting SINEs + contained non-L1 repeats."""
        raw_gap = b.start - a.end
        removed, sines = self.peeled(a, b, skips)
        covered = self.base_pieces(a, b, skips)
        repeats = [r for r in self.annotations.contained(a.end, b.start)
                   if v3.union_length(covered + [(r.start, r.end)]) > removed]
        peeled_total = v3.union_length(covered + [(r.start, r.end) for r in repeats])
        return raw_gap, peeled_total, raw_gap - peeled_total, sines, tuple(repeats)

    def soft_eligible(self, k, i, j):
        if super().soft_eligible(k, i, j):
            return True
        if not self.v09.peel_relaxed_same_era or k not in self.soft_at:
            return False
        child = self.soft[self.soft_at[k]]
        a, b = self.fragments[i], self.fragments[j]
        if (a.strand != b.strand or child.members[0] <= i or child.members[-1] >= j
                or a.end - 20 > self.fragments[child.members[0]].start
                or self.fragments[child.members[-1]].end > b.start + 20):
            return False
        members = [self.fragments[n] for n in child.members]
        direct = [r for r in members if r.strand == child.strand]
        if not direct:
            return False
        terminal = direct[-1] if child.strand == "+" else direct[0]
        start_frag = direct[0] if child.strand == "+" else direct[-1]
        child_div = sum(r.div * r.length for r in direct) / sum(r.length for r in direct)
        child_len = sum(r.length for r in members)
        has_inv = any(e.kind == "inversion" for e in child.edges)
        u, d = (a, b) if a.strand == "+" else (b, a)
        restart = (u.model == d.model == start_frag.model
                   and all(r.frame != "unknown" for r in (u, d, start_frag))
                   and start_frag.c_start + 100 < min(u.c_end, d.c_start))
        if not (terminal.wear3 <= 45 or has_inv or restart):
            return False
        if child_div > max(a.div, b.div) + (5.0 if child_len <= 250 else 2.0):
            return False
        la, lb = a, b
        if not v3.model_support(a, b) and self.v7.enable_align_native_frames:
            tips = self._native_pair(a, b)
            if tips:
                la, lb = mapped_fragments(a, b, tips)
        if not v3.model_support(la, lb):
            return False
        lu, ld = (la, lb) if a.strand == "+" else (lb, la)
        c_gap = ld.c_start - lu.c_end
        return -45 <= c_gap <= 45 and ld.c_start > lu.c_start + 15 and ld.c_end > lu.c_end + 15

    def make_edge(self, i, j, skips):
        if not self.v09.any_enabled():
            return super().make_edge(i, j, skips)

        a, b = self.fragments[i], self.fragments[j]
        raw_gap = b.start - a.end

        # I1a/I1b: allow enhanced native_pair inside the inherited v7/v8 chain
        if self.v09.native_clade_any or self.v09.cross_age_same_clade:
            import engine_v7 as ev7
            import engine_v8 as ev8
            orig_ev7_np = ev7.native_pair
            orig_ev8_np = ev8.native_pair
            def _wrapped_np(fa, fb, coords, pol):
                return native_pair_v09(
                    fa, fb, coords, pol,
                    clade_any=self.v09.native_clade_any,
                    cross_age=self.v09.cross_age_same_clade,
                )
            ev7.native_pair = _wrapped_np
            ev8.native_pair = _wrapped_np
            try:
                edge = super().make_edge(i, j, skips)
            finally:
                ev7.native_pair = orig_ev7_np
                ev8.native_pair = orig_ev8_np
        else:
            edge = super().make_edge(i, j, skips)

        # I6: if a soft child was peeled ONLY via same-era rule, enforce tight continuity (|c_gap|<=45, |res|<=35)
        if self.v09.peel_relaxed_same_era and edge is not None and edge in self.soft_by_edge:
            soft_keys = self.soft_by_edge[edge]
            used_same_era = any(not V8Engine.soft_eligible(self, k, i, j) for k in soft_keys)
            if used_same_era:
                res = abs(edge.raw_gap - edge.removed - edge.consensus_gap)
                if abs(edge.consensus_gap) > 45 or res > 35:
                    return None
                self.v09_same_era_soft.add(edge)

        # I7a: divergence-scaled density penalty on baseline colinear edges
        if (self.v09.age_aware_colinear_scoring and edge is not None
                and edge.kind == "colinear" and edge.score > 0
                and edge.support not in {"v8_3prime_utr_tip", "v8_tsd_colinear"}):
            eff_g = edge.raw_gap - edge.removed
            pen = age_aware_colinear_penalty(a, b, eff_g, edge.consensus_gap)
            if pen > 0:
                new_sc = edge.score - pen
                if new_sc <= 0:
                    edge = None
                else:
                    old_edge = edge
                    edge = replace(edge, score=new_sc)
                    for tbl in (self.native_edges, self.projections, self.soft_by_edge,
                                self.extras, self.v8_edges, self.v09_edges):
                        if old_edge in tbl:
                            tbl[edge] = tbl[old_edge]

        allow_pass = self.pass2 or self.v09.peel_relaxed_same_era
        if not allow_pass:
            return edge

        # --- Opposite-strand (-, +) v0.9 inversion rules (I1, I2, I3) ---
        if a.strand != b.strand:
            if skips or (a.strand, b.strand) != ("-", "+"):
                return edge
            la, lb = a, b
            tips = None
            if not v3.model_support(a, b) and self.v7.enable_align_native_frames:
                tips = self._native_pair(a, b)
                if tips:
                    la, lb = mapped_fragments(a, b, tips)

            if self.v09.inv_junction_overlap_gap:
                _, peeled_bp, eff_gap, sines, repeats = self._peeled_gap_for_pair(a, b, ())
            else:
                peeled_bp, eff_gap, sines, repeats = 0, raw_gap, (), ()

            # I1b + I3a: outer-TSD-verified inversions for cross-age same-clade OR wide turnaround deletions (delta up to 5500)
            v09_tsd_orients = []
            if self.v8.tsd_mismatch_inversion and (self.v09.cross_age_same_clade or self.v09.inv_junction_delta_and_wear3):
                if (-20 <= eff_gap <= 25 and min(a.length, b.length) >= 25
                        and clade(a.model) and clade(a.model) == clade(b.model)):
                    age_ok = (a.age == b.age) or (
                        self.v09.cross_age_same_clade and mean_divergence(a, b) <= 9.5
                        and div_compatible(a, b, z_max=2.5, abs_max=5.0, cpg_abs_max=4.0)
                    )
                    if age_ok and div_compatible(a, b, z_max=3.0, abs_max=8.5, cpg_abs_max=5.0):
                        zd = z_div_score(a, b)
                        has_sup = bool(v3.model_support(la, lb))
                        max_delta = 5500 if self.v09.inv_junction_delta_and_wear3 else 500
                        for st, inv, direct in (("+", la, lb), ("-", lb, la)):
                            if direct.wear3 > 90:
                                continue
                            if not self.v8.near3_inversion and inv.wear3 < 150:
                                continue
                            if has_sup:
                                if inv.c_start + 15 >= direct.c_start or inv.c_end + 15 >= direct.c_end:
                                    continue
                                delta = direct.c_start - inv.c_end
                                if not (-200 <= delta <= max_delta):
                                    continue
                                if inv.wear3 < direct.wear3 + 20:
                                    continue
                            else:
                                delta = 0
                            v09_tsd_orients.append((st, delta, zd))

            # I2 & I3: extended non-TSD twin-priming turnaround turns
            v09_tp_hits = {}
            if self.v09.inv_junction_overlap_gap or self.v09.inv_junction_delta_and_wear3:
                for st, subrule, sc, delta, zd in v09_twin_priming_turns(
                    la, lb, eff_gap, self.junction_policy, self.twin_policy,
                    allow_near3=self.v8.near3_inversion,
                    allow_overlap_gap=self.v09.inv_junction_overlap_gap,
                    allow_delta_wear3=self.v09.inv_junction_delta_and_wear3,
                    allow_cross_model_turnaround=self.v09.inv_turnaround_cross_model,
                    same_orig_model=(a.model == b.model),
                ):
                    if st not in v09_tp_hits or sc > v09_tp_hits[st][1]:
                        v09_tp_hits[st] = (subrule, sc, delta, zd)

            # Pass 1 twin-priming when I6 is active so nested 5'-inversions peel cleanly
            if not self.pass2 and self.v09.peel_relaxed_same_era and self.v8.twin_priming_geometry:
                for st, subrule, sc, delta, zd in twin_priming_turns(
                    la, lb, eff_gap, self.junction_policy, self.twin_policy,
                    allow_near3=self.v8.near3_inversion,
                ):
                    if st not in v09_tp_hits or sc > v09_tp_hits[st][1]:
                        v09_tp_hits[st] = (f"pass1_{subrule}", sc, delta, zd)

            if not v09_tp_hits and not v09_tsd_orients:
                return edge

            if edge is None:
                if v09_tp_hits:
                    support, delta0 = "v09_inv", next(iter(v09_tp_hits.values()))[2]
                else:
                    support, delta0 = "v09_tsd_inv", v09_tsd_orients[0][1]
                edge = v3.Edge(i, j, "inversion", 0.0, raw_gap, peeled_bp, abs(delta0), (), sines, support)
                if tips:
                    self.native_edges[edge] = (a, b, *tips)
                if repeats:
                    self.extras[edge] = repeats

            if v09_tp_hits:
                self.v09_inv_turns[edge] = v09_tp_hits
            if v09_tsd_orients:
                self.v09_tsd_inv[edge] = tuple(v09_tsd_orients)
            return edge

        # --- Same-strand colinear v0.9 rules (I4, I5) ---
        if skips:
            return edge
        if edge is not None and edge.score > 0:
            return edge

        la, lb = a, b
        tips = None
        same_model_unk_bridge = False
        if not v3.model_support(a, b) and self.v7.enable_align_native_frames:
            tips = self._native_pair(a, b)
            if tips:
                la, lb = mapped_fragments(a, b, tips)
            elif (self.v09.native_clade_any and a.model == b.model
                  and "unsplit" not in (a.frame, b.frame)
                  and min(a.length, b.length) >= 200 and mean_divergence(a, b) <= 15.0):
                # Same-model fallback when .align.gz native tip is absent for one/both unknown-frame rows
                la = replace(a, frame="reference")
                lb = replace(b, frame="reference")
                same_model_unk_bridge = True

        _, peeled_bp, eff_gap, sines, repeats = self._peeled_gap_for_pair(a, b, ())

        # I1a same-model unknown-frame continuous bridge (only when native tip was absent & seam is tight)
        if same_model_unk_bridge and -20 <= eff_gap <= 10:
            lu, ld = (la, lb) if a.strand == "+" else (lb, la)
            c_gap = ld.c_start - lu.c_end
            if (lu.wear3 > 35 and ld.c_start > lu.c_start + 50 and ld.c_end > lu.c_end + 50
                    and -45 <= c_gap <= 50 and div_compatible(a, b, z_max=2.5, abs_max=4.5, cpg_abs_max=3.8)):
                zd = z_div_score(a, b)
                sc = 2.40 - 0.35 * log1p(abs(c_gap) / 18.0) - max(0.0, eff_gap) / 25.0 - min(zd, 3.0) / 5.0
                if sc > 0:
                    rescued = v3.Edge(i, j, "colinear", sc, raw_gap, peeled_bp, c_gap, (), sines, "v09_same_model_unk")
                    self.v09_edges[rescued] = dict(rule="same_model_unk_bridge", c_gap=c_gap, z_div=zd)
                    if repeats:
                        self.extras[rescued] = repeats
                    return rescued

        # I4: Abutting colinear internal deletion (+ exact-seam unmasked-insertion rescue)
        if self.v09.colinear_internal_deletion:
            hit = colinear_internal_deletion_check(la, lb, eff_gap, same_orig_model=(a.model == b.model))
            if hit is not None:
                sc, c_gap, zd = hit
                if tips or same_model_unk_bridge:
                    sc -= 0.20
                if sc > 0:
                    rescued = v3.Edge(i, j, "colinear", sc, raw_gap, peeled_bp, c_gap, (), sines, "v09_col_internal_del")
                    self.v09_edges[rescued] = dict(rule="colinear_internal_deletion", c_gap=c_gap, z_div=zd)
                    if tips:
                        self.native_edges[rescued] = (a, b, *tips)
                    if repeats:
                        self.extras[rescued] = repeats
                    return rescued

        # I5: Strictly advancing colinear internal overlap (non-trap!)
        if self.v09.colinear_advancing_overlap and self.pass2:
            hit = colinear_advancing_overlap_check(la, lb, eff_gap)
            if hit is not None:
                sc, c_gap, zd = hit
                if tips or same_model_unk_bridge:
                    sc -= 0.20
                if sc > 0:
                    rescued = v3.Edge(i, j, "colinear", sc, raw_gap, peeled_bp, c_gap, (), sines, "v09_col_adv_overlap")
                    self.v09_edges[rescued] = dict(rule="colinear_advancing_overlap", c_gap=c_gap, z_div=zd)
                    if tips:
                        self.native_edges[rescued] = (a, b, *tips)
                    if repeats:
                        self.extras[rescued] = repeats
                    return rescued

        return edge

    def evaluate_path(self, members, edges, score, inverted):
        if not self.v09.any_enabled():
            yield from super().evaluate_path(members, edges, score, inverted)
            return

        # CRITICAL GUARD: v8_tsd_colinear edges are strictly non-inverted! Never combine with v09_inv!
        if any(e in self.tsd_col_by_edge for e in edges):
            yield from super().evaluate_path(members, edges, score, inverted)
            return

        junction = next((e for e in edges if e.kind == "inversion"), None) if inverted else None
        v09_only_inv = bool(junction and junction.support in {"v09_inv", "v09_tsd_inv"})
        ordinary = () if v09_only_inv else tuple(super().evaluate_path(members, edges, score, inverted))

        kept_ordinary = []
        for p in ordinary:
            # I7b: density guard for non-TSD ancient inversions (only affects calls with p.ends is None!)
            if (self.v09.age_aware_colinear_scoring and inverted and p.ends is None and junction is not None):
                ja, jb = self.fragments[junction.first], self.fragments[junction.last]
                if ancient_non_tsd_inv_reject(ja, jb, junction.raw_gap - junction.removed, junction.consensus_gap):
                    continue
            v09_col_rules = [self.v09_edges[e]["rule"] for e in edges if e in self.v09_edges]
            if v09_col_rules:
                self.v09_paths[(p.members, p.edges, p.strand)] = "+".join(sorted(set(v09_col_rules)))
            elif any(e in self.v09_same_era_soft for e in edges):
                self.v09_paths[(p.members, p.edges, p.strand)] = "peel_relaxed_same_era"
            kept_ordinary.append(p)
            yield p

        if not junction:
            return
        prior_strands = {p.strand for p in kept_ordinary}
        first, last = members[0], members[-1]
        a, b = self.fragments[first], self.fragments[last]

        # I1b + I3a: outer-TSD-verified inversions (zero opp_inv!)
        if junction in self.v09_tsd_inv:
            for st, delta, zd in self.v09_tsd_inv[junction]:
                if st in prior_strands:
                    continue
                terminal = b if st == "+" else a
                other_end = a if st == "+" else b
                if terminal.wear3 > 90 or other_end.wear3 < 150:
                    continue
                hit = self.imperfect_endpoints(a.start, b.end, st, min_exact=8, min_mm1=12)
                if hit is not None:
                    val = score - junction.score + (2.0 if hit.mismatches == 0 else 1.4) - min(zd, 3.0) / 6.0
                    if val > 0:
                        key = (members, edges, st)
                        self.v09_paths[key] = "v09_tsd_inv"
                        self.extended_paths.add(key)
                        prior_strands.add(st)
                        yield v3.PathCall(members, edges, st, val, hit.ends)

        # I2 & I3: extended non-TSD turnaround inversions
        if junction in self.v09_inv_turns:
            for st, (subrule, sc, delta, zd) in self.v09_inv_turns[junction].items():
                if st in prior_strands:
                    continue
                terminal = b if st == "+" else a
                other_end = a if st == "+" else b
                # Biological invariant: an L1 element has at most ONE 3'-end; the inverted 5' arm
                # (ending at other_end) must NEVER reach a second L1 3'-end (wear3 < 150)!
                if other_end.wear3 < 150:
                    continue
                if subrule == "v09_inv_mid_or_trunc3":
                    ja, jb = self.fragments[junction.first], self.fragments[junction.last]
                    # Accept either when chained to a 3'-anchored terminal OR razor-tight same-model 3'-truncated
                    if terminal.wear3 > 45:
                        if not (ja.model == jb.model and mean_divergence(ja, jb) <= 7.5
                                and -15 <= junction.raw_gap - junction.removed <= 4
                                and -30 <= delta <= 30 and min(ja.length, jb.length) >= 100
                                and zd <= 1.8):
                            continue
                elif subrule == "v09_inv_turnaround_del":
                    if terminal.wear3 > 35:
                        continue
                else:
                    if terminal.wear3 > 90:
                        continue
                val = score - junction.score + sc
                if val > 0:
                    key = (members, edges, st)
                    self.v09_paths[key] = subrule
                    self.extended_paths.add(key)
                    prior_strands.add(st)
                    yield v3.PathCall(members, edges, st, val)

    def strict_child(self, call):
        if (call.members, call.edges, call.strand) in self.v09_paths:
            return None
        return super().strict_child(call)

    def verify_structural_invariants(self, calls, parents):
        """Mandatory §5 structural assertions on every run."""
        n = len(self.fragments)
        seen = []
        for c in calls:
            seen.extend(c.members)
        assert len(seen) == len(set(seen)) == n, f"Partition error: {len(seen)} vs {len(set(seen))} vs {n}"

        for c in calls:
            strands = {self.fragments[i].strand for i in c.members}
            has_inv = any(e.kind == "inversion" for e in c.edges)
            if len(strands) > 1:
                assert has_inv, f"Mixed strands without inversion edge: {c.members}"
                inv_edges = [e for e in c.edges if e.kind == "inversion"]
                assert len(inv_edges) == 1, f"Multiple inversion edges: {c.members}"
                je = inv_edges[0]
                assert self.fragments[je.first].strand == "-" and self.fragments[je.last].strand == "+", (
                    f"Non-twin inversion polarity: {je}"
                )
            else:
                assert not has_inv, f"Inversion edge on same-strand element: {c.members}"

        for c in calls:
            for e in c.edges:
                if e.kind == "colinear":
                    a, b = self.fragments[e.first], self.fragments[e.last]
                    if v3.model_support(a, b):
                        u, d = (a, b) if a.strand == "+" else (b, a)
                        assert not (d.c_start < u.c_start and d.c_start - u.c_end < -55), (
                            f"Reverse-order trap joined: {a.row} -> {b.row}"
                        )

        for child, parent in parents.items():
            cur = child
            visited = {cur}
            while cur in parents:
                cur = parents[cur]
                assert cur not in visited, f"Cycle in nesting graph at {cur}"
                visited.add(cur)
        return True
