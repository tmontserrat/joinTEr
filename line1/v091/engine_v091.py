"""LINEpedia v0.9.1 switch-gated reconstructor layered cleanly on frozen v0.9."""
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
from dfam_bridge import get_dfam_bridge
from engine_v7 import mapped_fragments
from engine_v8 import Reconstructor as V8Engine
from engine_v09 import ReconstructorV09
from genome_priors import DEFAULT_PRIORS, GenomePriors
from projector import clade
from rules_v8 import twin_priming_turns, z_div_score
from rules_v09 import (
    V09Switches, colinear_advancing_overlap_check, div_compatible, mean_divergence,
)
from rules_v091 import (
    V091Switches, V09_FULL_SWITCHES,
    age_aware_colinear_penalty_v091, ancient_non_tsd_inv_reject_v091,
    colinear_advancing_overlap_v091, colinear_internal_deletion_v091,
    cpg_5utr_compatible_v091, has_distinct_3end_submodels,
    native_pair_v091, v091_twin_priming_turns,
)


class ReconstructorV091(ReconstructorV09):
    """Switch-gated v0.9.1 engine. With v091_switches=V091Switches(), byte-identical to v0.9."""

    def __init__(self, *args, v09_switches=V09_FULL_SWITCHES,
                 v091_switches=V091Switches(), priors=None, dfam_bridge=None, **kwargs):
        super().__init__(*args, v09_switches=v09_switches, **kwargs)
        self.v091 = v091_switches
        if priors is not None:
            self.priors = priors
        elif self.v091.genome_learned_priors:
            self.priors = GenomePriors.from_fragments(self.fragments, source=f"chrom:{self.chrom}")
        else:
            self.priors = DEFAULT_PRIORS
        self.dfam_bridge = (
            dfam_bridge if dfam_bridge is not None
            else (get_dfam_bridge() if self.v091.dfam_bridge_older_primate else None)
        )
        self.v091_paths = {}  # (members, edges, strand) -> rule_label
        self.v091_micro_skips = set()

    def _native_pair_v091(self, a, b, eff_gap=None):
        return native_pair_v091(
            a, b, self.native, self.native_policy,
            clade_any=self.v09.native_clade_any,
            cross_age=self.v09.cross_age_same_clade,
            priors=self.priors,
            dfam_bridge=self.dfam_bridge if self.v091.dfam_bridge_older_primate else None,
            allow_cpg_5utr=self.v091.inv_cpg_and_short_arm,
            allow_older_primate_tight=self.v091.dfam_bridge_older_primate,
            eff_gap=eff_gap,
        )

    def _is_micro_overlap_artifact(self, k, i, j):
        """J5d: Detect tiny internal RM overlap artifact k contained inside flanking host i..j."""
        if not self.v091.colinear_refinements:
            return False
        if k in self.anchors or k in self.child_at:
            return False
        f, a, b = self.fragments[k], self.fragments[i], self.fragments[j]
        if a.strand != b.strand or f.length > 160 or f.wear3 < 150:
            return False
        if not clade(a.model) or clade(a.model) != clade(b.model) or clade(f.model) != clade(a.model):
            return False
        if f.start < a.end - 30 or f.end > b.start + 30:
            return False
        u, d = (a, b) if a.strand == "+" else (b, a)
        in_u = (u.c_start - 20 <= f.c_start and f.c_end <= u.c_end + 20)
        in_d = (d.c_start - 20 <= f.c_start and f.c_end <= d.c_end + 20)
        if not (in_u or in_d):
            return False
        # Require flanking pair to be tightly continuous and divergence-compatible
        cg = d.c_start - u.c_end
        return (-120 <= cg <= 45 and d.c_start > u.c_start + 30 and d.c_end > u.c_end + 30
                and div_compatible(a, b, z_max=2.5, abs_max=4.5, cpg_abs_max=3.8))

    def can_skip(self, k, i, j):
        if super().can_skip(k, i, j):
            return True
        if self.pass2 and self._is_micro_overlap_artifact(k, i, j):
            self.v091_micro_skips.add(k)
            self.short_flags.add(k)
            return True
        return False

    def soft_eligible(self, k, i, j):
        if super().soft_eligible(k, i, j):
            return True
        if not (self.v091.colinear_refinements and self.v09.peel_relaxed_same_era and k in self.soft_at):
            return False
        # J5c: Allow same-era peeling for hosts with moderate internal deletion (-45 <= c_gap <= 550)
        # ONLY when the peeled child is clearly younger (child_div + 1.0 <= min(a.div, b.div))
        # and self-contained (3'-anchored wear3 <= 20 or inverted).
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
        child_div = sum(r.div * r.length for r in direct) / sum(r.length for r in direct)
        has_inv = any(e.kind == "inversion" for e in child.edges)
        if not (terminal.wear3 <= 20 or has_inv):
            return False
        if child_div + 1.0 > min(a.div, b.div):
            return False
        la, lb = a, b
        if not v3.model_support(a, b) and self.v7.enable_align_native_frames:
            tips = self._native_pair_v091(a, b)
            if tips:
                la, lb = mapped_fragments(a, b, tips)
        if not v3.model_support(la, lb):
            return False
        lu, ld = (la, lb) if a.strand == "+" else (lb, la)
        c_gap = ld.c_start - lu.c_end
        return -45 <= c_gap <= 550 and ld.c_start > lu.c_start + 30 and ld.c_end > lu.c_end + 30

    def make_edge(self, i, j, skips):
        if not self.v091.any_enabled():
            return super().make_edge(i, j, skips)

        a, b = self.fragments[i], self.fragments[j]
        raw_gap = b.start - a.end

        # Inherit v7/v8 chain using enhanced native_pair_v091
        import engine_v7 as ev7
        import engine_v8 as ev8
        orig_ev7_np = ev7.native_pair
        orig_ev8_np = ev8.native_pair
        _, pre_peeled, pre_eff_gap, _, _ = self._peeled_gap_for_pair(a, b, skips)

        def _wrapped_np(fa, fb, coords, pol):
            return self._native_pair_v091(fa, fb, eff_gap=pre_eff_gap)

        ev7.native_pair = _wrapped_np
        ev8.native_pair = _wrapped_np
        try:
            edge = V8Engine.make_edge(self, i, j, skips)
        finally:
            ev7.native_pair = orig_ev7_np
            ev8.native_pair = orig_ev8_np

        # I6 + J5c: enforce continuity for soft children peeled ONLY via same-era rule
        if self.v09.peel_relaxed_same_era and edge is not None and edge in self.soft_by_edge:
            soft_keys = self.soft_by_edge[edge]
            used_same_era = any(not V8Engine.soft_eligible(self, k, i, j) for k in soft_keys)
            if used_same_era:
                res = abs(edge.raw_gap - edge.removed - edge.consensus_gap)
                max_cg = 550 if self.v091.colinear_refinements else 45
                if edge.consensus_gap < -45 or edge.consensus_gap > max_cg:
                    return None
                if edge.consensus_gap <= 45:
                    if res > 35:
                        return None
                else:
                    # J5c moderate host deletion: require peeled gap ~ 0 (|raw_gap - removed| <= 35)
                    if abs(edge.raw_gap - edge.removed) > 35:
                        return None
                self.v09_same_era_soft.add(edge)

        # I7a (parameterized by GenomePriors when J6 is ON)
        if (self.v09.age_aware_colinear_scoring and edge is not None
                and edge.kind == "colinear" and edge.score > 0
                and edge.support not in {"v8_3prime_utr_tip", "v8_tsd_colinear"}):
            eff_g = edge.raw_gap - edge.removed
            pen = age_aware_colinear_penalty_v091(a, b, eff_g, edge.consensus_gap, priors=self.priors)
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

        # --- Opposite-strand (-, +) v0.9 / v0.9.1 inversion rules ---
        if a.strand != b.strand:
            if skips or (a.strand, b.strand) != ("-", "+"):
                return edge
            if self.v09.inv_junction_overlap_gap:
                _, peeled_bp, eff_gap, sines, repeats = self._peeled_gap_for_pair(a, b, ())
            else:
                peeled_bp, eff_gap, sines, repeats = 0, raw_gap, (), ()

            la, lb = a, b
            tips = None
            same_model_unk_inv = False
            if not v3.model_support(a, b) and self.v7.enable_align_native_frames:
                tips = self._native_pair_v091(a, b, eff_gap=eff_gap)
                if tips:
                    la, lb = mapped_fragments(a, b, tips)
                elif (self.v091.dfam_bridge_older_primate and a.model == b.model
                      and "unsplit" not in (a.frame, b.frame)
                      and min(a.length, b.length) >= 120
                      and mean_divergence(a, b) <= self.priors.div_ancient_onset
                      and -15 <= eff_gap <= 4):
                    # J4b: Same-model unknown-frame fallback for (-, +) inversions
                    la = replace(a, frame="reference")
                    lb = replace(b, frame="reference")
                    same_model_unk_inv = True

            # Outer-TSD-verified inversions (J1 bugfix: do NOT block direct.wear3 > 90 in make_edge!)
            v09_tsd_orients = []
            if self.v8.tsd_mismatch_inversion and (self.v09.cross_age_same_clade or self.v09.inv_junction_delta_and_wear3):
                if (-20 <= eff_gap <= 25 and min(a.length, b.length) >= 25
                        and clade(a.model) and clade(a.model) == clade(b.model)):
                    cpg_tsd = self.v091.inv_cpg_and_short_arm and (
                        cpg_5utr_compatible_v091(la, lb, priors=self.priors, min_len=250)
                        or cpg_5utr_compatible_v091(lb, la, priors=self.priors, min_len=250)
                    )
                    age_ok = (a.age == b.age) or (
                        self.v09.cross_age_same_clade and mean_divergence(a, b) <= self.priors.div_low_ceil
                        and (div_compatible(a, b, z_max=2.5, abs_max=5.0, cpg_abs_max=4.0) or cpg_tsd)
                    )
                    if age_ok and (div_compatible(a, b, z_max=3.0, abs_max=8.5, cpg_abs_max=5.0) or cpg_tsd):
                        zd = z_div_score(a, b)
                        has_sup = bool(v3.model_support(la, lb))
                        max_delta = self.priors.inv_del_tsd_max if self.v09.inv_junction_delta_and_wear3 else 500
                        for st, inv, direct in (("+", la, lb), ("-", lb, la)):
                            if not self.v091.fix_v09_bugs and direct.wear3 > 90:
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

            # Extended non-TSD twin-priming turnaround turns (J1 + J2 + J3 + J4)
            # Restrict J2 wide turnaround del strictly to pass2 so it never consumes a host before peeling!
            v09_tp_hits = {}
            if self.v09.inv_junction_overlap_gap or self.v09.inv_junction_delta_and_wear3:
                for st, subrule, sc, delta, zd in v091_twin_priming_turns(
                    la, lb, eff_gap, raw_gap, self.twin_policy,
                    allow_overlap_gap=self.v09.inv_junction_overlap_gap,
                    allow_delta_wear3=self.v09.inv_junction_delta_and_wear3,
                    allow_cross_model_turnaround=self.v09.inv_turnaround_cross_model,
                    same_orig_model=(a.model == b.model),
                    distinct_3end=has_distinct_3end_submodels(a, b),
                    fix_shadowing=self.v091.fix_v09_bugs,
                    allow_wide_del=(self.v091.inv_wide_turnaround and self.pass2),
                    allow_cpg_short=self.v091.inv_cpg_and_short_arm,
                    priors=self.priors,
                ):
                    if same_model_unk_inv and not (-45 <= delta <= 50):
                        continue
                    if st not in v09_tp_hits or sc > v09_tp_hits[st][1]:
                        v09_tp_hits[st] = (subrule if not same_model_unk_inv else "v091_unk_inv", sc, delta, zd)

            # J4c: Tight continuous older-primate (div_low..div_ancient_onset) non-TSD inversions
            max_op_gap = 12 if a.model == b.model else 4
            if (self.v091.dfam_bridge_older_primate and not v09_tp_hits
                    and v3.model_support(la, lb) and -10 <= eff_gap <= max_op_gap and raw_gap <= 25
                    and self.priors.div_low_ceil < mean_divergence(a, b) <= self.priors.div_ancient_onset + 0.5
                    and div_compatible(a, b, z_max=(1.6 if a.model == b.model else 1.8), abs_max=2.8, cpg_abs_max=2.5)):
                zd = z_div_score(a, b)
                for st, inv, direct in (("+", la, lb), ("-", lb, la)):
                    if inv.wear3 >= 150 and inv.length >= 80 and direct.length >= 100:
                        if inv.c_start + 15 < direct.c_start and inv.c_end + 15 < direct.c_end:
                            delta = direct.c_start - inv.c_end
                            if -35 <= delta <= 35:
                                sc = 1.35 - 0.35 * log1p(abs(delta) / 16.0) - abs(eff_gap) / 35.0 - zd / 4.0
                                if sc > 0 and (st not in v09_tp_hits or sc > v09_tp_hits[st][1]):
                                    v09_tp_hits[st] = ("v091_older_primate_inv", sc, delta, zd)

            # Pass 1 twin-priming when I6 is active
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

        # --- Same-strand colinear v0.9 / v0.9.1 rules ---
        if skips:
            # J5d: If ALL skips are micro-overlap artifacts and v8 returned None, allow clean bridge
            if (self.v091.colinear_refinements and edge is None
                    and all(k in self.v091_micro_skips for k in skips)):
                la, lb = a, b
                tips = None
                if not v3.model_support(a, b) and self.v7.enable_align_native_frames:
                    tips = self._native_pair_v091(a, b, eff_gap=0)
                    if tips:
                        la, lb = mapped_fragments(a, b, tips)
                if v3.model_support(la, lb):
                    lu, ld = (la, lb) if a.strand == "+" else (lb, la)
                    c_gap = ld.c_start - lu.c_end
                    skip_bp = sum(self.fragments[k].length for k in skips)
                    eff_gap_sk = raw_gap - skip_bp
                    if (-120 <= c_gap <= 45 and -30 <= eff_gap_sk <= 25
                            and lu.wear3 > 35 and ld.c_start > lu.c_start + 30 and ld.c_end > lu.c_end + 30
                            and div_compatible(a, b, z_max=2.5, abs_max=4.5, cpg_abs_max=3.8)):
                        zd = z_div_score(a, b)
                        sc = 1.85 - 0.25 * log1p(abs(c_gap) / 25.0) - max(0.0, eff_gap_sk) / 25.0 - min(zd, 3.0) / 5.0
                        if sc > 0:
                            rescued = v3.Edge(i, j, "colinear", sc, raw_gap, skip_bp, c_gap, skips, (), "v091_micro_ov_skip")
                            self.v09_edges[rescued] = dict(rule="v091_micro_ov_skip", c_gap=c_gap, z_div=zd)
                            if tips:
                                self.native_edges[rescued] = (a, b, *tips)
                            return rescued
            return edge

        if edge is not None and edge.score > 0:
            return edge

        _, peeled_bp, eff_gap, sines, repeats = self._peeled_gap_for_pair(a, b, ())
        la, lb = a, b
        tips = None
        same_model_unk_bridge = False
        if not v3.model_support(a, b) and self.v7.enable_align_native_frames:
            tips = self._native_pair_v091(a, b, eff_gap=eff_gap)
            if tips:
                la, lb = mapped_fragments(a, b, tips)
            elif (self.v09.native_clade_any and a.model == b.model
                  and "unsplit" not in (a.frame, b.frame)
                  and min(a.length, b.length) >= 200 and mean_divergence(a, b) <= self.priors.div_ancient_onset + 1.0):
                la = replace(a, frame="reference")
                lb = replace(b, frame="reference")
                same_model_unk_bridge = True

        # I1a same-model unknown-frame continuous bridge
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

        # I4: Abutting colinear internal deletion (+ J1 Pass-1 same-model-only fix + J3/J5 enhancements)
        if self.v09.colinear_internal_deletion:
            allow_i4_pass = self.pass2 or (not self.v091.fix_v09_bugs) or (a.model == b.model)
            if allow_i4_pass:
                hit = colinear_internal_deletion_v091(
                    la, lb, eff_gap, same_orig_model=(a.model == b.model),
                    allow_cpg_cross=self.v091.inv_cpg_and_short_arm,
                    allow_refinements=self.v091.colinear_refinements,
                    priors=self.priors,
                )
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

        # I5: Strictly advancing colinear internal overlap (J1 pass1 fix + J5 long own-frame shift)
        if self.v09.colinear_advancing_overlap and (self.pass2 or self.v091.fix_v09_bugs):
            hit = colinear_advancing_overlap_v091(
                la, lb, eff_gap, allow_long_shift=self.v091.colinear_refinements,
            )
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
        if not self.v091.any_enabled():
            yield from super().evaluate_path(members, edges, score, inverted)
            return

        if any(e in self.tsd_col_by_edge for e in edges):
            yield from V8Engine.evaluate_path(self, members, edges, score, inverted)
            return

        junction = next((e for e in edges if e.kind == "inversion"), None) if inverted else None
        v09_only_inv = bool(junction and junction.support in {"v09_inv", "v09_tsd_inv"})
        ordinary = () if v09_only_inv else tuple(V8Engine.evaluate_path(self, members, edges, score, inverted))

        kept_ordinary = []
        for p in ordinary:
            if self.v09.age_aware_colinear_scoring and inverted and p.ends is None and junction is not None:
                ja, jb = self.fragments[junction.first], self.fragments[junction.last]
                if ancient_non_tsd_inv_reject_v091(
                    ja, jb, junction.raw_gap - junction.removed, junction.consensus_gap,
                    allow_cpg_exempt=self.v091.inv_cpg_and_short_arm,
                    allow_older_primate=self.v091.dfam_bridge_older_primate,
                    priors=self.priors,
                ):
                    continue
            v09_col_rules = [self.v09_edges[e]["rule"] for e in edges if e in self.v09_edges]
            if v09_col_rules:
                lbl = "+".join(sorted(set(v09_col_rules)))
                self.v09_paths[(p.members, p.edges, p.strand)] = lbl
                if any(r.startswith("v091_") for r in v09_col_rules):
                    self.v091_paths[(p.members, p.edges, p.strand)] = lbl
            elif any(e in self.v09_same_era_soft for e in edges):
                self.v09_paths[(p.members, p.edges, p.strand)] = "peel_relaxed_same_era"
            kept_ordinary.append(p)
            yield p

        if not junction:
            return
        prior_strands = {p.strand for p in kept_ordinary}
        first, last = members[0], members[-1]
        a, b = self.fragments[first], self.fragments[last]

        # Outer-TSD-verified inversions (terminal.wear3 <= 90 checked on path endpoint!)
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

        # Extended non-TSD turnaround inversions (I2, I3, J2, J4)
        if junction in self.v09_inv_turns:
            for st, (subrule, sc, delta, zd) in self.v09_inv_turns[junction].items():
                if st in prior_strands:
                    continue
                terminal = b if st == "+" else a
                other_end = a if st == "+" else b
                if other_end.wear3 < 150:
                    continue
                if subrule == "v09_inv_mid_or_trunc3":
                    ja, jb = self.fragments[junction.first], self.fragments[junction.last]
                    if terminal.wear3 > 45:
                        if not (ja.model == jb.model and mean_divergence(ja, jb) <= 7.5
                                and -15 <= junction.raw_gap - junction.removed <= 4
                                and -30 <= delta <= 30 and min(ja.length, jb.length) >= 100
                                and zd <= 1.8):
                            continue
                        # Prefer a competing 3'-anchored colinear join over a 3'-truncated inversion
                        sc = max(0.05, sc - 0.35)
                elif subrule == "v091_inv_wide_del":
                    if terminal.wear3 > 30:
                        continue
                elif subrule == "v09_inv_turnaround_del":
                    if terminal.wear3 > 35:
                        continue
                elif subrule in {"v091_older_primate_inv", "v091_unk_inv"}:
                    if terminal.wear3 > 45:
                        continue
                else:
                    if terminal.wear3 > 90:
                        continue
                val = score - junction.score + sc
                if val > 0:
                    key = (members, edges, st)
                    self.v09_paths[key] = subrule
                    if subrule.startswith("v091_"):
                        self.v091_paths[key] = subrule
                    self.extended_paths.add(key)
                    prior_strands.add(st)
                    yield v3.PathCall(members, edges, st, val)

    def solve(self):
        calls, parents = super().solve()
        if not (self.v091.any_enabled() and self.v091.nested_child_resolve):
            return calls, parents

        # J7: Post-peel sibling re-solve for peeled singletons sharing the EXACT same parent!
        # When an older host peels >=2 adjacent Pass-1 singletons (e.g. a 5'-inverted child
        # whose seam requires Pass-2 v091_inv_wide_del inside an L1MA5A host), re-solving
        # strictly within that peeled sibling run rescues the nested child WITHOUT ever
        # touching the host or risking host consumption in Pass 1.
        by_first = {c.members[0]: c for c in calls}
        peeled_by_parent = {}
        for c in calls:
            if len(c.members) == 1 and c.members[0] in parents and c.members[0] not in self.anchors:
                p_id = parents[c.members[0]]
                peeled_by_parent.setdefault(p_id, []).append(c.members[0])

        merged_remove = set()
        merged_add = []
        self.pass2 = True
        for p_id, idx_list in peeled_by_parent.items():
            if len(idx_list) < 2:
                continue
            idx_list.sort()
            # Split into maximal contiguous index runs (each consecutive pair has no intervening fragment)
            runs = []
            cur = [idx_list[0]]
            for x in idx_list[1:]:
                if x == cur[-1] + 1:
                    cur.append(x)
                else:
                    if len(cur) >= 2:
                        runs.append(cur)
                    cur = [x]
            if len(cur) >= 2:
                runs.append(cur)

            for run in runs:
                # Re-evaluate adjacent pairs inside this peeled run using live Pass-2 make_edge + evaluate_path
                # Dynamic program strictly over indices in `run` (length typically 2..4)
                n_r = len(run)
                # Build local candidate paths up to length min(4, n_r)
                local_edges = {}
                for a_pos in range(n_r - 1):
                    i, j = run[a_pos], run[a_pos + 1]
                    if self.fragments[j].start - self.fragments[i].end > v3.MAX_DISTANCE:
                        continue
                    ed = self.make_edge(i, j, ())
                    if ed is not None:
                        local_edges[a_pos] = ed
                if not local_edges:
                    continue
                local_paths = [[] for _ in range(n_r)]
                for a_pos in range(n_r - 1):
                    if a_pos not in local_edges:
                        continue
                    members = (run[a_pos],)
                    edges = ()
                    sc = 0.0
                    inv = False
                    for b_pos in range(a_pos, min(n_r - 1, a_pos + 3)):
                        ed = local_edges.get(b_pos)
                        if ed is None or (ed.kind == "inversion" and inv):
                            break
                        members = (*members, run[b_pos + 1])
                        edges = (*edges, ed)
                        sc += ed.score
                        inv = inv or (ed.kind == "inversion")
                        for pc in self.evaluate_path(members, edges, sc, inv):
                            if pc.score > 0:
                                local_paths[a_pos].append((b_pos + 1, pc))
                # DP over run[0..n_r-1]
                dp = [0.0] * (n_r + 1)
                ch = [None] * n_r
                for pos in range(n_r - 1, -1, -1):
                    dp[pos] = dp[pos + 1]
                    for nxt, pc in local_paths[pos]:
                        val = pc.score + dp[nxt + 1]
                        if val > dp[pos]:
                            dp[pos] = val
                            ch[pos] = (nxt, pc)
                pos = 0
                while pos < n_r:
                    if ch[pos] is None:
                        pos += 1
                        continue
                    nxt, pc = ch[pos]
                    for m in pc.members:
                        merged_remove.add(m)
                        if m != pc.members[0] and m in parents:
                            del parents[m]
                    parents[pc.members[0]] = p_id
                    for ed in pc.edges:
                        if ed not in self.edges[ed.first]:
                            self.edges[ed.first] = (*self.edges[ed.first], ed)
                    if pc not in self.paths[pc.members[0]]:
                        self.paths[pc.members[0]] = (*self.paths[pc.members[0]], pc)
                    key = (pc.members, pc.edges, pc.strand)
                    self.v09_paths.setdefault(key, "v091_nested_child_resolve")
                    self.v091_paths[key] = self.v09_paths[key]
                    merged_add.append(pc)
                    pos = nxt + 1

        if merged_remove:
            new_calls = [c for c in calls if not (len(c.members) == 1 and c.members[0] in merged_remove)]
            new_calls.extend(merged_add)
            new_calls.sort(key=lambda c: c.members[0])
            return new_calls, parents
        return calls, parents
