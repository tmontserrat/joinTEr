#!/usr/bin/env python3
"""Unit tests with hand-built RepeatMasker-like toy cases for LINEpedia v0.9.

Covers all 6 mandatory §5 toy scenarios plus tests for every new v0.9 switch:
  1. Clean colinear L1
  2. 5'-inverted L1 (twin priming)
  3. L1 split by a younger Alu (SINE peeling)
  4. Reverse-order trap pair (must NEVER join)
  5. Two independent neighbours of the same subfamily (must NOT join)
  6. Old L1 with a large consensus gap (internal deletion)
"""
import sys
sys.dont_write_bytecode = True

from pathlib import Path
import unittest

LINE1_DIR = Path(__file__).resolve().parents[1]
SRC_DIR = LINE1_DIR / "v091"
V8_BASE = LINE1_DIR
for p in (str(SRC_DIR), str(V8_BASE / "v8"), str(V8_BASE / "v7"), str(V8_BASE / "v6"),
          str(V8_BASE / "v5"), str(V8_BASE / "v4"), str(V8_BASE)):
    if p not in sys.path:
        sys.path.insert(0, p)

import reconstruct as v3
from boundary import Policy as BoundaryPolicy
from engine_v6 import SUITE as V6_SUITE, IdentityPolicy, JunctionPolicy
from engine_v7 import CONFIGS as V7_CONFIGS, GeometryPolicy, NativePolicy, NativeTips
from engine_v09 import ReconstructorV09
from projector import AlignmentPolicy
from rules_v8 import TwinPrimingPolicy, UnknownFrameInvPolicy, V8Switches
from rules_v09 import V09Switches
from v5_engine import Annotations, GapPolicy, SUITE as V5_SUITE, V4_SUITE


class FakeGenome:
    """Deterministic toy sequence genome with optional TSD + poly-A injection."""
    def __init__(self, length=40_000, edits=()):
        # Pseudo-random non-repetitive deterministic background (no accidental A{6,} or TSD)
        pattern = "ACGTCGTAGCATCGATCGTACGATGCTAGCATCGTAGCTAGCATCGAT"
        buf = list((pattern * (length // len(pattern) + 1))[:length])
        for pos, seq in edits:
            buf[pos:pos + len(seq)] = list(seq)
        self.seq = "".join(buf)

    def fetch(self, chrom, start, end):
        if start < 0 or end > len(self.seq) or start >= end:
            return ""
        return self.seq[start:end]


def frag(row, start, end, strand, model="L1PA4", c_start=0, c_end=1000, wear3=1000,
         age="L1PA4_8", div=4.0, five=False, frame="reference", submodels=None, sw=2000):
    sm = frozenset(submodels) if submodels is not None else frozenset({f"{model}_3end"})
    return v3.Fragment(row, start, end, strand, model, sm, c_start, c_end,
                       wear3, age, div, five, "", frame, sw)


def make_engine(fragments, sines=(), genome=None, v09_switches=V09Switches(),
                native=None, annotations=None):
    genome = genome or FakeGenome()
    prefs = {L: 0.5 for L in range(8, 31)}
    bp = BoundaryPolicy()
    ap = AlignmentPolicy(coverage=0.75, identity=0.83, uniqueness=0.16, enabled=False)
    gp = GapPolicy(residual=60, younger=3, weak_children=True)
    ip = IdentityPolicy(hard_floor=0.72, tolerance=0.05)
    jp = JunctionPolicy(gap=10, overlap=24, deletion=85, divergence=4.0, enabled=True)
    np_pol = NativePolicy(resolved_tolerance=50, model_divergence_delta=9,
                          require_exact_cross_model=False, same_age_cross_model=True,
                          colinear_max_divergence=18.0)
    geom = GeometryPolicy(min_inverted_length=35, short_gap=4, short_del=30,
                          long_gap=0, overlap=24, deletion=105, divergence=1)
    v8_sw = V8Switches(True, True, True, True, True, False)
    tp_pol = TwinPrimingPolicy(z_div_max=2.5, abs_div_max=6.5, wear3_margin=25,
                               wear3_z_max=2.5, max_overlap=70, overlap_z_max=2.0,
                               overlap_gap_max=2, enabled=True)
    uk_pol = UnknownFrameInvPolicy(gain=0.8, coverage=0.85, identity_slack=0.11, enabled=False)
    eng = ReconstructorV09(
        "chrToy", list(fragments), list(sines), genome, prefs, V4_SUITE["v4"], bp,
        aligner=None, flags=set(), options=V5_SUITE["v5"], projector=None,
        align_policy=ap, gap_policy=gp, annotations=annotations or Annotations(),
        v6=V6_SUITE["both"], identity_policy=ip, junction_policy=jp,
        switches=V7_CONFIGS["v7"], native=native or {}, native_policy=np_pol,
        geometry_policy=geom, v8_switches=v8_sw, twin_policy=tp_pol,
        unk_inv_policy=uk_pol, v09_switches=v09_switches,
    )
    return eng


def partition_sets(calls, frags):
    return sorted([tuple(frags[i].row for i in c.members) for c in calls])


class TestToyCasesBaseline(unittest.TestCase):
    def test_1_clean_colinear_l1(self):
        fs = [
            frag(1, 5000, 7000, "+", "L1PA4", 1000, 3000, 3155, "L1PA4_8", 4.0),
            frag(2, 7002, 10157, "+", "L1PA4", 3002, 6155, 0, "L1PA4_8", 4.2),
        ]
        eng = make_engine(fs)
        calls, parents = eng.solve()
        eng.verify_structural_invariants(calls, parents)
        self.assertEqual(partition_sets(calls, fs), [(1, 2)])
        self.assertEqual(calls[0].strand, "+")

    def test_2_five_prime_inverted_l1(self):
        fs = [
            frag(1, 5000, 5600, "-", "L1PA4", 4400, 5000, 1155, "L1PA4_8", 3.8),
            frag(2, 5600, 6755, "+", "L1PA4", 5000, 6155, 0, "L1PA4_8", 4.0),
        ]
        eng = make_engine(fs)
        calls, parents = eng.solve()
        eng.verify_structural_invariants(calls, parents)
        self.assertEqual(partition_sets(calls, fs), [(1, 2)])
        self.assertEqual(calls[0].strand, "+")

    def test_3_l1_split_by_younger_alu(self):
        fs = [
            frag(1, 5000, 7000, "+", "L1PA4", 1000, 3000, 3155, "L1PA4_8", 4.5),
            frag(2, 7300, 10455, "+", "L1PA4", 3000, 6155, 0, "L1PA4_8", 4.6),
        ]
        sines = [(7000, 7300, "sine:7000-7300")]
        eng = make_engine(fs, sines=sines)
        calls, parents = eng.solve()
        eng.verify_structural_invariants(calls, parents)
        self.assertEqual(partition_sets(calls, fs), [(1, 2)])
        self.assertEqual(calls[0].edges[0].removed, 300)

    def test_4_reverse_order_trap_never_joins(self):
        # Upstream has LATER consensus coords than downstream (classic reverse-order trap!)
        fs = [
            frag(1, 5000, 6000, "+", "L1PA4", 4000, 5000, 1155, "L1PA4_8", 4.5),
            frag(2, 6050, 7050, "+", "L1PA4", 3000, 4000, 2155, "L1PA4_8", 4.5),
        ]
        eng = make_engine(fs)
        calls, parents = eng.solve()
        eng.verify_structural_invariants(calls, parents)
        self.assertEqual(partition_sets(calls, fs), [(1,), (2,)])

    def test_5_two_independent_same_subfamily_neighbours(self):
        # Both reach 3' end (wear3=0) and repeat the 3' region -> independent tandem insertions
        fs = [
            frag(1, 5000, 6200, "+", "L1PA4", 4955, 6155, 0, "L1PA4_8", 4.0),
            frag(2, 6400, 7600, "+", "L1PA4", 4955, 6155, 0, "L1PA4_8", 4.1),
        ]
        eng = make_engine(fs)
        calls, parents = eng.solve()
        eng.verify_structural_invariants(calls, parents)
        self.assertEqual(partition_sets(calls, fs), [(1,), (2,)])

    def test_6_old_l1_large_consensus_gap_baseline_splits(self):
        # Old L1PA6 with 1,800 bp internal deletion, directly abutting (raw_gap=0), no TSD
        fs = [
            frag(1, 5000, 6200, "+", "L1PA6", 1000, 2200, 3955, "L1PA4_8", 7.2),
            frag(2, 6200, 8355, "+", "L1PA6", 4000, 6155, 0, "L1PA4_8", 7.4),
        ]
        eng = make_engine(fs, v09_switches=V09Switches())
        calls, parents = eng.solve()
        eng.verify_structural_invariants(calls, parents)
        # In v0.8 baseline, c_gap=1800 > 800 without TSD is split!
        self.assertEqual(partition_sets(calls, fs), [(1,), (2,)])


class TestV09Rules(unittest.TestCase):
    def test_I1a_native_clade_any_rescues_ancestral_subcomponent(self):
        # Unknown-frame L1PA3 inverted arm with ancestral L1MEc_5end subcomponent alongside L1P1_orf2
        fs = [
            frag(1, 5000, 6200, "-", "L1PA3", 1958, 4805, 1516, "L1HS_PA3", 2.4, frame="unknown"),
            frag(2, 6200, 7705, "+", "L1PA3", 4647, 6152, 3, "L1HS_PA3", 2.6, frame="own"),
        ]
        native = {
            1: NativeTips(1783, 4630, frozenset({"L1MEc_5end", "L1P1_orf2", "L1P1_5end"}), False),
            2: NativeTips(4647, 6152, frozenset({"L1P1_orf2", "L1PA3_3end"}), False),
        }
        eng_off = make_engine(fs, native=native, v09_switches=V09Switches())
        c0, _ = eng_off.solve()
        self.assertEqual(partition_sets(c0, fs), [(1,), (2,)])

        eng_on = make_engine(fs, native=native, v09_switches=V09Switches(native_clade_any=True))
        c1, p1 = eng_on.solve()
        eng_on.verify_structural_invariants(c1, p1)
        self.assertEqual(partition_sets(c1, fs), [(1, 2)])

    def test_I1b_cross_age_same_clade_joins_L1P1_and_L1PA4_but_rejects_discordant(self):
        fs = [
            frag(1, 5000, 5600, "-", "L1P1", 4400, 5000, 1155, "L1P_other", 4.1, submodels={"L1P1_orf2"}),
            frag(2, 5600, 6755, "+", "L1PA4", 5010, 6155, 0, "L1PA4_8", 4.3, submodels={"L1PA4_3end"}),
        ]
        native = {
            1: NativeTips(4400, 5000, frozenset({"L1P1_orf2"}), True),
            2: NativeTips(5010, 6155, frozenset({"L1PA4_3end"}), True),
        }
        eng_on = make_engine(fs, native=native, v09_switches=V09Switches(cross_age_same_clade=True))
        c1, p1 = eng_on.solve()
        eng_on.verify_structural_invariants(c1, p1)
        self.assertEqual(partition_sets(c1, fs), [(1, 2)])

        # Discordant divergence (1.5% vs 14.0%) must NOT join!
        fs_bad = [
            frag(1, 5000, 5600, "-", "L1P1", 4400, 5000, 1155, "L1P_other", 1.5, submodels={"L1P1_orf2"}),
            frag(2, 5600, 6755, "+", "L1PA15", 5010, 6155, 0, "L1PA9_17", 14.0, submodels={"L1PA15_3end"}),
        ]
        eng_bad = make_engine(fs_bad, native=native, v09_switches=V09Switches(cross_age_same_clade=True))
        c_bad, _ = eng_bad.solve()
        self.assertEqual(partition_sets(c_bad, fs_bad), [(1,), (2,)])

    def test_I2_inv_junction_microhomology_overlap(self):
        # 18 bp genomic overlap (raw_gap = -18) at twin-priming turnaround
        fs = [
            frag(1, 5000, 5600, "-", "L1PA4", 4400, 5000, 1155, "L1PA4_8", 4.2),
            frag(2, 5582, 6755, "+", "L1PA4", 4985, 6155, 0, "L1PA4_8", 4.0),
        ]
        eng_off = make_engine(fs, v09_switches=V09Switches())
        c0, _ = eng_off.solve()
        self.assertEqual(partition_sets(c0, fs), [(1,), (2,)])

        eng_on = make_engine(fs, v09_switches=V09Switches(inv_junction_overlap_gap=True))
        c1, p1 = eng_on.solve()
        eng_on.verify_structural_invariants(c1, p1)
        self.assertEqual(partition_sets(c1, fs), [(1, 2)])

    def test_I3_inv_turnaround_deletion_and_3frag_wear3(self):
        # 3-fragment 5'-inverted L1 where mid direct piece has wear3=1500, plus 400 bp turnaround deletion
        fs = [
            frag(1, 5000, 5600, "-", "L1PA5", 3000, 3600, 2555, "L1PA4_8", 5.0),
            frag(2, 5600, 6250, "+", "L1PA5", 4000, 4650, 1505, "L1PA4_8", 5.1),
            frag(3, 6252, 7757, "+", "L1PA5", 4652, 6155, 0, "L1PA4_8", 4.9),
        ]
        eng_on = make_engine(fs, v09_switches=V09Switches(inv_junction_delta_and_wear3=True))
        c1, p1 = eng_on.solve()
        eng_on.verify_structural_invariants(c1, p1)
        self.assertEqual(partition_sets(c1, fs), [(1, 2, 3)])

    def test_I4_old_l1_internal_deletion_abutting(self):
        fs = [
            frag(1, 5000, 6200, "+", "L1PA6", 1000, 2200, 3955, "L1PA4_8", 7.2),
            frag(2, 6200, 8355, "+", "L1PA6", 4000, 6155, 0, "L1PA4_8", 7.4),
        ]
        eng_on = make_engine(fs, v09_switches=V09Switches(colinear_internal_deletion=True))
        c1, p1 = eng_on.solve()
        eng_on.verify_structural_invariants(c1, p1)
        self.assertEqual(partition_sets(c1, fs), [(1, 2)])

    def test_I5_advancing_overlap_joins_but_reverse_trap_never_joins(self):
        # Strictly advancing internal overlap (c_gap = -150, d.c_start > u.c_start + 50, d.c_end > u.c_end + 50)
        fs_ok = [
            frag(1, 5000, 5700, "+", "L1PA7", 5100, 5800, 355, "L1PA4_8", 6.0),
            frag(2, 5700, 6205, "+", "L1PA7", 5650, 6155, 0, "L1PA4_8", 6.1),
        ]
        all_on = V09Switches(True, True, True, True, True, True, True, True, True)
        eng_ok = make_engine(fs_ok, v09_switches=all_on)
        c1, p1 = eng_ok.solve()
        eng_ok.verify_structural_invariants(c1, p1)
        self.assertEqual(partition_sets(c1, fs_ok), [(1, 2)])

        # Reverse-order trap must STILL NEVER join even with ALL v0.9 switches ON!
        fs_trap = [
            frag(1, 5000, 6000, "+", "L1PA4", 4000, 5000, 1155, "L1PA4_8", 4.5),
            frag(2, 6000, 7000, "+", "L1PA4", 3000, 4000, 2155, "L1PA4_8", 4.5),
        ]
        eng_trap = make_engine(fs_trap, v09_switches=all_on)
        ct, pt = eng_trap.solve()
        eng_trap.verify_structural_invariants(ct, pt)
        self.assertEqual(partition_sets(ct, fs_trap), [(1,), (2,)])

    def test_I6_same_era_nested_l1_peel(self):
        # L1PA2 (div=2.0) inserted inside L1PA3 (div=2.8) with exact 0 bp host consensus continuity at c=1272
        fs = [
            frag(1, 5000, 6270, "+", "L1PA3", 2, 1272, 4883, "L1HS_PA3", 3.1),
            frag(2, 6270, 6441, "+", "L1PA2", 5982, 6153, 2, "L1HS_PA3", 2.0),
            frag(3, 6441, 11324, "+", "L1PA3", 1272, 6155, 0, "L1HS_PA3", 2.8),
        ]
        eng_on = make_engine(fs, v09_switches=V09Switches(peel_relaxed_same_era=True))
        c1, p1 = eng_on.solve()
        eng_on.verify_structural_invariants(c1, p1)
        self.assertEqual(partition_sets(c1, fs), [(1, 3), (2,)])
        self.assertEqual(p1, {1: 0})

    def test_I7_ancient_unexplained_gap_tightened(self):
        # Ancient 24%-div pair with 350 bp unexplained genomic gap + 450 bp c_gap should be rejected by I7
        fs = [
            frag(1, 5000, 5080, "+", "L1MEc", 4000, 4080, 2000, "L1ME", 24.0),
            frag(2, 5430, 5600, "+", "L1MEc", 4530, 4700, 1400, "L1ME", 24.0),
        ]
        eng_on = make_engine(fs, v09_switches=V09Switches(age_aware_colinear_scoring=True))
        c1, p1 = eng_on.solve()
        eng_on.verify_structural_invariants(c1, p1)
        self.assertEqual(partition_sets(c1, fs), [(1,), (2,)])

    def test_I1a_same_model_frame_shift_and_missing_native_tip_bridge(self):
        # Missing native tip on same-model unknown-frame pair with clean abutting seam
        fs = [
            frag(1, 5000, 6436, "+", "L1PA16", 4124, 5558, 597, "L1PA9_17", 14.0, frame="unknown"),
            frag(2, 6892, 7543, "+", "L1PA16", 5525, 6165, 1, "L1PA9_17", 13.9, frame="reference"),
        ]
        sines = [(6436, 6892, "sine:alu")]
        eng_off = make_engine(fs, sines=sines, v09_switches=V09Switches())
        c0, _ = eng_off.solve()
        self.assertEqual(partition_sets(c0, fs), [(1,), (2,)])

        eng_on = make_engine(fs, sines=sines, v09_switches=V09Switches(native_clade_any=True))
        c1, p1 = eng_on.solve()
        eng_on.verify_structural_invariants(c1, p1)
        self.assertEqual(partition_sets(c1, fs), [(1, 2)])

    def test_I3b_cross_model_turnaround_switch_gating(self):
        # Cross-model L1P1 + L1PA4 with 400 bp turnaround deletion: off -> split, on -> join
        fs = [
            frag(1, 5000, 5500, "-", "L1P1", 3000, 3500, 2655, "L1P_other", 4.1, submodels={"L1P1_orf2"}),
            frag(2, 5500, 7755, "+", "L1PA4", 3900, 6155, 0, "L1PA4_8", 4.2, submodels={"L1PA4_3end"}),
        ]
        native = {
            1: NativeTips(3000, 3500, frozenset({"L1P1_orf2"}), True),
            2: NativeTips(3900, 6155, frozenset({"L1PA4_3end"}), True),
        }
        sw_cons = V09Switches(cross_age_same_clade=True, inv_junction_delta_and_wear3=True,
                              inv_turnaround_cross_model=False)
        c0, _ = make_engine(fs, native=native, v09_switches=sw_cons).solve()
        self.assertEqual(partition_sets(c0, fs), [(1,), (2,)])

        sw_full = V09Switches(cross_age_same_clade=True, inv_junction_delta_and_wear3=True,
                              inv_turnaround_cross_model=True)
        eng1 = make_engine(fs, native=native, v09_switches=sw_full)
        c1, p1 = eng1.solve()
        eng1.verify_structural_invariants(c1, p1)
        self.assertEqual(partition_sets(c1, fs), [(1, 2)])

    def test_I4_negative_overlap_5utr_cpg_and_exact_seam_unmasked_gap(self):
        # 1) -15 bp RM overlap with 900 bp internal deletion must join cleanly
        fs_ov = [
            frag(1, 5000, 8356, "+", "L1PA4", 10, 3444, 2702, "L1PA4_8", 5.5),
            frag(2, 8341, 10118, "+", "L1PA4", 4361, 6140, 15, "L1PA4_8", 4.0),
        ]
        c_ov, _ = make_engine(fs_ov, v09_switches=V09Switches(colinear_internal_deletion=True)).solve()
        self.assertEqual(partition_sets(c_ov, fs_ov), [(1, 2)])

        # 2) Directional 5'-UTR CpG rate heterogeneity (c_gap=1200 > 800, beyond v3):
        # u.div=10.6 > dn.div=5.5 joins; reversed (u.div=5.5 < dn.div=10.6) rejects!
        fs_cpg = [
            frag(1, 5000, 7962, "+", "L1PA7", 0, 2994, 3467, "L1PA4_8", 10.6),
            frag(2, 7955, 9914, "+", "L1PA7", 4194, 6153, 1, "L1PA4_8", 5.5),
        ]
        c_cpg, _ = make_engine(fs_cpg, v09_switches=V09Switches(colinear_internal_deletion=True)).solve()
        self.assertEqual(partition_sets(c_cpg, fs_cpg), [(1, 2)])

        fs_rev_cpg = [
            frag(1, 5000, 7962, "+", "L1PA7", 0, 2994, 3467, "L1PA4_8", 5.5),
            frag(2, 7955, 9914, "+", "L1PA7", 4194, 6153, 1, "L1PA4_8", 10.6),
        ]
        c_rev, _ = make_engine(fs_rev_cpg, v09_switches=V09Switches(colinear_internal_deletion=True)).solve()
        self.assertEqual(partition_sets(c_rev, fs_rev_cpg), [(1,), (2,)])

        # 3) Exact-seam unmasked 200 bp insertion rescue (|c_gap|<=15, min_len>=350)
        fs_gap = [
            frag(1, 5000, 8990, "+", "L1PA5", 1, 4005, 2141, "L1PA4_8", 5.5),
            frag(2, 9186, 11309, "+", "L1PA5", 4001, 6150, 4, "L1PA4_8", 4.0),
        ]
        c_gap, _ = make_engine(fs_gap, v09_switches=V09Switches(colinear_internal_deletion=True)).solve()
        self.assertEqual(partition_sets(c_gap, fs_gap), [(1, 2)])

    def test_regression_no_tsd_colinear_mixed_with_v09_inv(self):
        # Regression test for Round 1 L1Farm=1 bug: full-length L1PA2 must NEVER attach an adjacent
        # fragment via mixed v8_tsd_colinear + v09_inv path!
        fs = [
            frag(1, 5000, 11050, "-", "L1PA2", 0, 6155, 0, "L1HS_PA3", 1.8, five=True),
            frag(2, 11052, 11250, "+", "L1PA2", 5900, 6100, 55, "L1HS_PA3", 2.0),
        ]
        all_on = V09Switches(True, True, True, True, True, True, True, True, True)
        eng = make_engine(fs, v09_switches=all_on)
        calls, parents = eng.solve()
        eng.verify_structural_invariants(calls, parents)
        self.assertEqual(partition_sets(calls, fs), [(1,), (2,)])

    def test_regression_inv_never_joins_two_3prime_ends(self):
        # Regression test for spot-audit bug F_I3a #13 (chr1:342569-342571):
        # A 3'-anchored '-' L1 must NEVER join to a 2-fragment '+' chain that reaches its own 3'-end (wear3=0)!
        fs = [
            frag(1, 5000, 5686, "-", "L1PA7", 5461, 6154, 0, "L1PA4_8", 8.0),
            frag(2, 5687, 7136, "+", "L1PA7", 3197, 4646, 1500, "L1PA4_8", 6.7),
            frag(3, 7196, 8577, "+", "L1PA7", 4768, 6154, 0, "L1PA4_8", 7.7),
        ]
        all_on = V09Switches(True, True, True, True, True, True, True, True, True)
        eng = make_engine(fs, v09_switches=all_on)
        calls, parents = eng.solve()
        eng.verify_structural_invariants(calls, parents)
        self.assertEqual(partition_sets(calls, fs), [(1,), (2, 3)])


if __name__ == "__main__":
    unittest.main(verbosity=2)
