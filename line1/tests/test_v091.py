#!/usr/bin/env python3
"""Unit tests with hand-built RepeatMasker-like toy cases for LINEpedia v0.9.1.

Covers all 6 mandatory baseline toy scenarios plus hand-built positive AND negative
cases for every v0.9.1 mechanism (J1-J6), DfamBridge (I8), and GenomePriors.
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
from dfam_bridge import get_dfam_bridge
from engine_v6 import SUITE as V6_SUITE, IdentityPolicy, JunctionPolicy
from engine_v7 import CONFIGS as V7_CONFIGS, GeometryPolicy, NativePolicy, NativeTips
from engine_v091 import ReconstructorV091
from genome_priors import GenomePriors
from projector import AlignmentPolicy
from rules_v8 import TwinPrimingPolicy, UnknownFrameInvPolicy, V8Switches
from rules_v091 import V091Switches, V09_FULL_SWITCHES
from v5_engine import Annotations, GapPolicy, SUITE as V5_SUITE, V4_SUITE


class FakeGenome:
    def __init__(self, length=40_000, edits=()):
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


def make_engine(fragments, sines=(), genome=None, v091_switches=V091Switches(),
                native=None, annotations=None, priors=None):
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
    return ReconstructorV091(
        "chrToy", list(fragments), list(sines), genome, prefs, V4_SUITE["v4"], bp,
        aligner=None, flags=set(), options=V5_SUITE["v5"], projector=None,
        align_policy=ap, gap_policy=gp, annotations=annotations or Annotations(),
        v6=V6_SUITE["both"], identity_policy=ip, junction_policy=jp,
        switches=V7_CONFIGS["v7"], native=native or {}, native_policy=np_pol,
        geometry_policy=geom, v8_switches=v8_sw, twin_policy=tp_pol,
        unk_inv_policy=uk_pol, v09_switches=V09_FULL_SWITCHES,
        v091_switches=v091_switches, priors=priors,
    )


def partition_sets(calls, frags):
    return sorted([tuple(frags[i].row for i in c.members) for c in calls])


ALL_V091 = V091Switches(True, True, True, True, True, True, True)


class TestBaselineToyScenariosV091(unittest.TestCase):
    """All 6 mandatory baseline toy scenarios must hold under ALL_V091."""

    def test_1_clean_colinear(self):
        fs = [
            frag(1, 5000, 7000, "+", "L1PA4", 1000, 3000, 3155, "L1PA4_8", 4.0),
            frag(2, 7002, 10157, "+", "L1PA4", 3002, 6155, 0, "L1PA4_8", 4.2),
        ]
        eng = make_engine(fs, v091_switches=ALL_V091)
        calls, parents = eng.solve()
        eng.verify_structural_invariants(calls, parents)
        self.assertEqual(partition_sets(calls, fs), [(1, 2)])

    def test_2_five_prime_inverted(self):
        fs = [
            frag(1, 5000, 5600, "-", "L1PA4", 4400, 5000, 1155, "L1PA4_8", 3.8),
            frag(2, 5600, 6755, "+", "L1PA4", 5000, 6155, 0, "L1PA4_8", 4.0),
        ]
        eng = make_engine(fs, v091_switches=ALL_V091)
        calls, parents = eng.solve()
        eng.verify_structural_invariants(calls, parents)
        self.assertEqual(partition_sets(calls, fs), [(1, 2)])

    def test_3_split_by_younger_alu(self):
        fs = [
            frag(1, 5000, 7000, "+", "L1PA4", 1000, 3000, 3155, "L1PA4_8", 4.5),
            frag(2, 7300, 10455, "+", "L1PA4", 3000, 6155, 0, "L1PA4_8", 4.6),
        ]
        sines = [(7000, 7300, "sine:7000-7300")]
        eng = make_engine(fs, sines=sines, v091_switches=ALL_V091)
        calls, parents = eng.solve()
        eng.verify_structural_invariants(calls, parents)
        self.assertEqual(partition_sets(calls, fs), [(1, 2)])

    def test_4_reverse_order_trap_never_joins(self):
        fs = [
            frag(1, 5000, 6000, "+", "L1PA4", 4000, 5000, 1155, "L1PA4_8", 4.5),
            frag(2, 6000, 7000, "+", "L1PA4", 3000, 4000, 2155, "L1PA4_8", 4.5),
        ]
        eng = make_engine(fs, v091_switches=ALL_V091)
        calls, parents = eng.solve()
        eng.verify_structural_invariants(calls, parents)
        self.assertEqual(partition_sets(calls, fs), [(1,), (2,)])

    def test_5_independent_same_subfamily_neighbours(self):
        fs = [
            frag(1, 5000, 6200, "+", "L1PA4", 4955, 6155, 0, "L1PA4_8", 4.0),
            frag(2, 6400, 7600, "+", "L1PA4", 4955, 6155, 0, "L1PA4_8", 4.1),
        ]
        eng = make_engine(fs, v091_switches=ALL_V091)
        calls, parents = eng.solve()
        eng.verify_structural_invariants(calls, parents)
        self.assertEqual(partition_sets(calls, fs), [(1,), (2,)])

    def test_6_old_l1_internal_deletion(self):
        fs = [
            frag(1, 5000, 6200, "+", "L1PA6", 1000, 2200, 3955, "L1PA4_8", 7.2),
            frag(2, 6200, 8355, "+", "L1PA6", 4000, 6155, 0, "L1PA4_8", 7.4),
        ]
        eng = make_engine(fs, v091_switches=ALL_V091)
        calls, parents = eng.solve()
        eng.verify_structural_invariants(calls, parents)
        self.assertEqual(partition_sets(calls, fs), [(1, 2)])


class TestV091Mechanisms(unittest.TestCase):
    def test_J1a_fix_I2_shadowing_3prime_truncated_inv(self):
        # Exact 0bp gap / 0bp delta 3'-truncated inversion (chr1:170136-170137 archetype)
        fs = [
            frag(1, 5000, 5455, "-", "L1P1", 3188, 3643, 2503, "L1P_other", 3.3, submodels={"L1P1_orf2"}),
            frag(2, 5455, 6278, "+", "L1P1", 2365, 3188, 2958, "L1P_other", 2.1, submodels={"L1P1_orf2"}),
        ]
        # In v0.9 (bug present), I2 shadows v09_inv_mid_or_trunc3 and fails terminal.wear3 > 90!
        c_v09, _ = make_engine(fs, v091_switches=V091Switches()).solve()
        self.assertEqual(partition_sets(c_v09, fs), [(1,), (2,)])
        # With J1 bugfix ON, joins cleanly!
        eng = make_engine(fs, v091_switches=V091Switches(fix_v09_bugs=True))
        c1, p1 = eng.solve()
        eng.verify_structural_invariants(c1, p1)
        self.assertEqual(partition_sets(c1, fs), [(1, 2)])

        # Regression test (from E1_J1 spot audit #04/#09 chr15:4046414-4046417):
        # 4-frag inversion where mid direct fragment has wear3 > 90 AND eff_gap = +14 must STILL join!
        fs4 = [
            frag(1, 5000, 5735, "-", "L1PA8", 5431, 6165, 7, "L1PA4_8", 7.8),
            frag(2, 5789, 6254, "-", "L1PA8", 4963, 5427, 745, "L1PA4_8", 6.5),
            frag(3, 6253, 6821, "-", "L1PA8", 3272, 3844, 2302, "L1PA4_8", 5.6),
            frag(4, 6835, 9122, "+", "L1PA8", 1000, 3290, 2848, "L1PA4_8", 7.3),
        ]
        eng4 = make_engine(fs4, v091_switches=V091Switches(fix_v09_bugs=True))
        c4, p4 = eng4.solve()
        eng4.verify_structural_invariants(c4, p4)
        self.assertEqual(partition_sets(c4, fs4), [(1, 2, 3, 4)])

    def test_J1b_pass1_I4_same_model_preserves_nested_child_peeling(self):
        # Nested L1PA2 (row 2) inside L1PA3 host (rows 1 & 3, chr1:305321-305323 archetype)
        fs = [
            frag(1, 5000, 9864, "-", "L1PA3", 1272, 6155, 0, "L1HS_PA3", 2.8),
            frag(2, 9864, 10035, "-", "L1PA2", 5982, 6153, 2, "L1HS_PA3", 1.8),
            frag(3, 10035, 11305, "-", "L1PA3", 9, 1272, 4883, "L1HS_PA3", 4.4),
        ]
        native = {
            1: NativeTips(1272, 6155, frozenset({"L1PA3_3end", "L1P1_orf2"}), False),
            2: NativeTips(5982, 6153, frozenset({"L1PA2_3end"}), True),
            3: NativeTips(9, 1272, frozenset({"L1P1_5end"}), True),
        }
        eng = make_engine(fs, native=native, v091_switches=V091Switches(fix_v09_bugs=True))
        c1, p1 = eng.solve()
        eng.verify_structural_invariants(c1, p1)
        self.assertEqual(partition_sets(c1, fs), [(1, 3), (2,)])

    def test_J2_abutting_wide_turnaround_deletion_and_negative_gapped(self):
        # Abutting (raw_gap=0) delta=2339 primate 5'-inversion (chr1:132902-132903 archetype)
        fs = [
            frag(1, 5000, 6183, "-", "L1P1", 2174, 3378, 2768, "L1P_other", 5.8, submodels={"L1P1_orf2"}),
            frag(2, 6183, 6619, "+", "L1PA6", 5717, 6151, 3, "L1PA4_8", 5.1, submodels={"L1PA6_3end"}),
        ]
        native = {
            1: NativeTips(2174, 3378, frozenset({"L1P1_orf2"}), True),
            2: NativeTips(5717, 6151, frozenset({"L1PA6_3end"}), True),
        }
        c0, _ = make_engine(fs, native=native, v091_switches=V091Switches()).solve()
        self.assertEqual(partition_sets(c0, fs), [(1,), (2,)])

        eng = make_engine(fs, native=native, v091_switches=V091Switches(inv_wide_turnaround=True))
        c1, p1 = eng.solve()
        eng.verify_structural_invariants(c1, p1)
        self.assertEqual(partition_sets(c1, fs), [(1, 2)])

        # Negative control: 100 bp genomic gap MUST NOT join via J2!
        fs_gap = [
            frag(1, 5000, 6183, "-", "L1P1", 2174, 3378, 2768, "L1P_other", 5.8, submodels={"L1P1_orf2"}),
            frag(2, 6283, 6719, "+", "L1PA6", 5717, 6151, 3, "L1PA4_8", 5.1, submodels={"L1PA6_3end"}),
        ]
        c_gap, _ = make_engine(fs_gap, native=native, v091_switches=V091Switches(inv_wide_turnaround=True)).solve()
        self.assertEqual(partition_sets(c_gap, fs_gap), [(1,), (2,)])

        # Negative control 2: two distinct diagnostic *_3end submodels (L1PA6_3end vs L1PA4_3end)
        # must NOT join via J2 wide turnaround del!
        fs_d3 = [
            frag(1, 5000, 8988, "-", "L1PA6", 159, 4139, 2182, "L1PA4_8", 6.7, submodels={"L1PA6_3end"}),
            frag(2, 8988, 9194, "+", "L1PA4", 5942, 6153, 2, "L1PA4_8", 4.4, submodels={"L1PA4_3end"}),
        ]
        nat_d3 = {
            1: NativeTips(159, 4139, frozenset({"L1PA6_3end"}), True),
            2: NativeTips(5942, 6153, frozenset({"L1PA4_3end"}), True),
        }
        c_d3, _ = make_engine(fs_d3, native=nat_d3, v091_switches=ALL_V091).solve()
        self.assertEqual(partition_sets(c_d3, fs_d3), [(1,), (2,)])

    def test_J3_inv_cpg_5utr_and_short_arm_binomial(self):
        # 1) Full-length 6.1 kb L1PA4 5'-inversion with CpG-elevated 5'-UTR (chr3:886068-886069 archetype)
        fs_cpg = [
            frag(1, 5000, 5695, "-", "L1PA4", 1, 696, 5459, "L1PA4_8", 7.6),
            frag(2, 5695, 11168, "+", "L1PA4", 684, 6152, 3, "L1PA4_8", 3.2),
        ]
        c0, _ = make_engine(fs_cpg, v091_switches=V091Switches()).solve()
        self.assertEqual(partition_sets(c0, fs_cpg), [(1,), (2,)])  # Killed by I7b in v0.9!
        eng = make_engine(fs_cpg, v091_switches=V091Switches(inv_cpg_and_short_arm=True))
        c1, p1 = eng.solve()
        eng.verify_structural_invariants(c1, p1)
        self.assertEqual(partition_sets(c1, fs_cpg), [(1, 2)])

        # 2) Short abutting arm (67 bp vs 142 bp, div 6.0 vs 2.8, z_div=1.13; chr1:187297-187298 archetype)
        fs_sh = [
            frag(1, 5000, 5067, "-", "L1PA4", 6084, 6151, 4, "L1PA4_8", 6.0),
            frag(2, 5067, 5209, "+", "L1PA4", 5755, 5900, 255, "L1PA4_8", 2.8),
        ]
        eng_sh = make_engine(fs_sh, v091_switches=V091Switches(inv_cpg_and_short_arm=True))
        c_sh, p_sh = eng_sh.solve()
        eng_sh.verify_structural_invariants(c_sh, p_sh)
        self.assertEqual(partition_sets(c_sh, fs_sh), [(1, 2)])

        # 3) Regression (from E3_J3 spot audit): J3 must NEVER split tight ancient same-model inversions!
        fs_anc = [
            frag(1, 5000, 5150, "-", "L1MA7", 6140, 6290, 1, "L1MA", 16.5),
            frag(2, 5150, 5350, "+", "L1MA7", 5930, 6130, 161, "L1MA", 16.5),
        ]
        c_anc0, _ = make_engine(fs_anc, v091_switches=V091Switches()).solve()
        c_anc1, _ = make_engine(fs_anc, v091_switches=V091Switches(inv_cpg_and_short_arm=True)).solve()
        self.assertEqual(partition_sets(c_anc1, fs_anc), partition_sets(c_anc0, fs_anc))

    def test_J4_dfam_bridge_missing_tip_and_older_primate_13pct(self):
        # 1) Missing native tip on reference-frame partner (chr1:131424-131425 L1HS + L1PA2)
        fs = [
            frag(1, 5000, 7607, "+", "L1HS", 1, 2607, 3416, "L1HS_PA3", 2.5, frame="unknown", submodels={"L1P1_orf2"}),
            frag(2, 7608, 8223, "+", "L1PA2", 5568, 6155, 0, "L1HS_PA3", 2.7, frame="reference", submodels={"L1PA2_3end"}),
        ]
        native = {1: NativeTips(124, 2730, frozenset({"L1HS_5end", "L1P1_orf2"}), False)}  # row 2 missing!
        eng = make_engine(fs, native=native, v091_switches=V091Switches(dfam_bridge_older_primate=True))
        c1, p1 = eng.solve()
        eng.verify_structural_invariants(c1, p1)
        self.assertEqual(partition_sets(c1, fs), [(1, 2)])

        # 2) Older primate 13.9% tight continuous inversion (chr1:389480-389481 L1PA16 + L1P4, delta=8)
        fs_old = [
            frag(1, 5000, 7651, "-", "L1PA16", 3509, 6161, 5, "L1PA9_17", 13.9, submodels={"L1PA16_3end"}),
            frag(2, 7653, 7836, "+", "L1P4", 3309, 3501, 2645, "L1P_other", 13.9, submodels={"L1P4_orf2"}),
        ]
        nat_old = {
            1: NativeTips(3509, 6161, frozenset({"L1PA16_3end", "L1P4_orf2"}), False),
            2: NativeTips(3309, 3501, frozenset({"L1P4_orf2"}), True),
        }
        c_old0, _ = make_engine(fs_old, native=nat_old, v091_switches=V091Switches()).solve()
        self.assertEqual(partition_sets(c_old0, fs_old), [(1,), (2,)])
        eng_old = make_engine(fs_old, native=nat_old, v091_switches=V091Switches(dfam_bridge_older_primate=True))
        c_old1, p_old1 = eng_old.solve()
        eng_old.verify_structural_invariants(c_old1, p_old1)
        self.assertEqual(partition_sets(c_old1, fs_old), [(1, 2)])

    def test_J5_colinear_exact_seam_cross_model_and_micro_overlap_skip(self):
        # 1) Exact-seam unmasked 150bp gap across L1P1 + L1PA4 (chr1:291086-291088 archetype)
        fs = [
            frag(1, 5000, 7479, "+", "L1P1", 1, 2548, 3598, "L1P_other", 5.9, submodels={"L1P1_5end"}),
            frag(2, 7629, 11244, "+", "L1PA4", 2557, 6154, 1, "L1PA4_8", 3.4, submodels={"L1PA4_3end"}),
        ]
        native = {
            1: NativeTips(1, 2548, frozenset({"L1P1_5end", "L1P1_orf2"}), True),
            2: NativeTips(2557, 6154, frozenset({"L1P1_orf2", "L1PA4_3end"}), True),
        }
        eng = make_engine(fs, native=native, v091_switches=V091Switches(colinear_refinements=True))
        c1, p1 = eng.solve()
        eng.verify_structural_invariants(c1, p1)
        self.assertEqual(partition_sets(c1, fs), [(1, 2)])

        # 2) Micro-overlap artifact skip (chr1:375675-375676-375677 archetype)
        fs_mo = [
            frag(1, 5000, 9633, "+", "L1PA3", 0, 4634, 1512, "L1HS_PA3", 3.2),
            frag(2, 9633, 9720, "+", "L1P1", 4547, 4634, 1512, "L1P_other", 1.1, submodels={"L1P1_orf2"}),
            frag(3, 9720, 11345, "+", "L1PA3", 4547, 6154, 1, "L1HS_PA3", 2.5),
        ]
        eng_mo = make_engine(fs_mo, v091_switches=V091Switches(colinear_refinements=True))
        c_mo, p_mo = eng_mo.solve()
        eng_mo.verify_structural_invariants(c_mo, p_mo)
        self.assertIn((1, 3), partition_sets(c_mo, fs_mo))

    def test_J6_genome_priors_adapts_dynamically(self):
        # Synthetic "shifted-genome" with lower divergence & 7000 bp L1 consensus
        syn = [
            frag(i, i * 10000, i * 10000 + 800, "+", "L1Syn", 6200, 7000, 0, "syn",
                 div=3.0 + (i % 100) * 0.15)
            for i in range(1, 601)
        ]
        gp = GenomePriors.from_fragments(syn, source="synthetic_mammal")
        self.assertEqual(gp.consensus_len, 7000)
        self.assertEqual(gp.utr5_tip_max, 350)
        self.assertLess(gp.div_low_ceil, 8.0)

    def test_dfam_bridge_biological_separation(self):
        b = get_dfam_bridge()
        self.assertTrue(b.models_homologous("L1HS", "L1PA2", min_pident=85.0))
        self.assertTrue(b.models_homologous("L1PA16", "L1P4", min_pident=85.0))
        self.assertTrue(b.models_homologous("L1M1", "L1MA3", min_pident=85.0))
        self.assertFalse(b.models_homologous("L1PA3", "L1M4", min_pident=85.0))
        self.assertFalse(b.models_homologous("L1PA2", "L1ME3D", min_pident=85.0))

    def test_J7_nested_wide_inv_child_inside_older_host(self):
        # Nested 5'-inverted L1P1+L1PA6 (rows 2 & 3, delta=2339) inside older L1MA5A host (rows 1 & 4)
        # (chr1:132901-132904 archetype): host peels rows 2 & 3 AND J7 reconstructs child (2, 3)!
        fs = [
            frag(1, 5000, 6524, "+", "L1MA5A", 3825, 5375, 768, "L1MA", 13.3, submodels={"L1M2_orf2"}),
            frag(2, 6521, 7704, "-", "L1P1", 2174, 3378, 2768, "L1P_other", 5.8, submodels={"L1P1_orf2"}),
            frag(3, 7704, 8140, "+", "L1PA6", 5717, 6151, 3, "L1PA4_8", 5.1, submodels={"L1PA6_3end"}),
            frag(4, 8147, 8854, "+", "L1MA5A", 5365, 6085, 212, "L1MA", 12.1, submodels={"L1MA5A_3end"}),
        ]
        native = {
            2: NativeTips(2174, 3378, frozenset({"L1P1_orf2"}), True),
            3: NativeTips(5717, 6151, frozenset({"L1PA6_3end"}), True),
        }
        eng = make_engine(fs, native=native, v091_switches=ALL_V091)
        calls, parents = eng.solve()
        eng.verify_structural_invariants(calls, parents)
        self.assertEqual(partition_sets(calls, fs), [(1, 4), (2, 3)])
        self.assertEqual(parents, {1: 0})

    def test_J5_long_advancing_overlap_own_frame_shift(self):
        # Full-length L1HS+L1PA2 (c_gap=-470, both >=1800bp, advancing by >1300bp on both ends)
        fs = [
            frag(1, 5000, 9227, "-", "L1PA2", 1516, 6153, 2, "L1HS_PA3", 2.1, frame="own", submodels={"L1PA2_3end"}),
            frag(2, 9208, 11069, "-", "L1HS", 129, 1986, 4169, "L1HS_PA3", 1.8, frame="own", submodels={"L1HS_5end"}),
        ]
        native = {
            1: NativeTips(1516, 6153, frozenset({"L1PA2_3end", "L1P1_orf2"}), False),
            2: NativeTips(129, 1986, frozenset({"L1HS_5end", "L1P1_orf2"}), False),
        }
        eng = make_engine(fs, native=native, v091_switches=ALL_V091)
        calls, parents = eng.solve()
        eng.verify_structural_invariants(calls, parents)
        self.assertEqual(partition_sets(calls, fs), [(1, 2)])


if __name__ == "__main__":
    unittest.main(verbosity=2)
