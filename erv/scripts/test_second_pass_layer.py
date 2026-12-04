#!/usr/bin/env python3
"""
Unit tests for TEjoiner-ERV Second-Pass Layer Pilot v0 (`scripts/second_pass_layer.py`).
Covers every module + byte-identity invariance.
"""

import os
import sys
import tempfile
import unittest
import pandas as pd

V05_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if os.path.join(V05_DIR, "scripts") not in sys.path:
    sys.path.insert(0, os.path.join(V05_DIR, "scripts"))

import second_pass_layer as spl


class TestFrameworkAndE3(unittest.TestCase):
    def _make_synthetic_v071(self, d):
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "elements.tsv"), "w") as fh:
            fh.write(
                "element_id\tchrom\tstart\tend\tstrand\tstructure\tfamilies\tn_fragments\t"
                "tier\tscore\tmargin_to_best_alternative\tdemotion_reason\tmember_div_range\tcons_region_effect_flag\n"
            )
            fh.write("E1\tchr21\t1000\t2000\t+\t5LTR-int-3LTR\tLTR1;INT1\t3\tT1\t10.5\t4.2\t\t1.5\tFalse\n")
            fh.write("E2\tchr21\t1400\t1600\t+\tsolo_LTR\tLTRX\t1\tT3\t0.0\t99.0\t\t0.0\tFalse\n")
            fh.write("E3\tchr2\t5000\t6000\t+\tsolo_LTR\tMLT1K\t1\tT3\t0.0\t99.0\t\t0.0\tFalse\n")
        with open(os.path.join(d, "membership.tsv"), "w") as fh:
            fh.write("element_id\tfragment_key\trole\torder_in_element\n")
            fh.write("E1\trm:1\t5LTR\t1\n")
            fh.write("E1\trm:2\tint\t2\n")
            fh.write("E1\trm:3\t3LTR\t3\n")
            fh.write("E2\trm:4\tLTR_unknown\t1\n")
            fh.write("E3\trm:5\tLTR_unknown\t1\n")
        with open(os.path.join(d, "relations.tsv"), "w") as fh:
            fh.write("element_id_a\trelation\telement_id_b\tevidence\n")
            fh.write("E2\tnested_in\tE1\tpeeled:test\n")
            fh.write("E3\ttandem_with\tE3\tsame_family_tandem;gap=10\n")
        with open(os.path.join(d, "alternatives.tsv"), "w") as fh:
            fh.write(
                "locus_id\talternative_id\tprimary_element_id\treason_code\talt_source\t"
                "flagged_term\tflagged_term_value\tpartition\tscore\tdelta_to_best\n"
            )
            fh.write("LOC_chr21_P_000001\tLOC_chr21_P_000001_alt0\t\tdp_kbest\tengine_dp\t\t\t[rm:1:5LTR,rm:2:int,rm:3:3LTR]\t10.5\t0.0\n")
            fh.write("T4_TRACE_E1\tT4_TRACE_E1_alt0\tE1\tmargin\tengine_t4_trace\tmargin\t1.5\t[rm:1:5LTR,rm:2:int,rm:3:3LTR]\t10.5\t0.0\n")
            fh.write("K4_SPLIT_E1E2\tK4_SPLIT_E1E2_v06\tE1;E2\tk4_fix_split\tv06_to_v071\t\t\t[rm:1:5LTR,rm:2:int,rm:3:3LTR]\t10.5\t0.0\n")
            fh.write("LOC_chr2_P_000001\tLOC_chr2_P_000001_alt0\t\tdp_kbest\tengine_dp\t\t\t[rm:5:LTR_unknown]\t0.0\t0.0\n")
            fh.write("T4_TRACE_E3\tT4_TRACE_E3_alt0\tE3\tmargin\tengine_t4_trace\tmargin\t0.5\t[rm:5:LTR_unknown]\t0.0\t0.0\n")

    def test_layer_off_byte_identical_and_excludes_even_chrom(self):
        with tempfile.TemporaryDirectory() as td:
            in_d = os.path.join(td, "in")
            out_off1 = os.path.join(td, "out_off1")
            out_off2 = os.path.join(td, "out_off2")
            self._make_synthetic_v071(in_d)
            res = spl.run_second_pass_layer(
                in_dir=in_d, out_dir=out_off1, chroms=["chr21"],
                second_pass_layer_v0=False, species="human",
            )
            self.assertFalse(res["second_pass_layer_v0"])
            self.assertEqual(res["n_elements_in"], 2)
            self.assertEqual(res["n_actions"], 0)
            # Confirm chr2 was never written
            with open(os.path.join(out_off1, "elements.tsv")) as fh:
                txt = fh.read()
            self.assertNotIn("chr2\t", txt)
            self.assertIn("chr21\t", txt)
            # Confirm all-chrom OFF copy is literally byte-identical to input files
            spl.run_second_pass_layer(
                in_dir=in_d, out_dir=out_off2, chroms=["chr21", "chr2"],
                second_pass_layer_v0=False, species="human",
            )
            for fn in ("elements.tsv", "membership.tsv", "relations.tsv", "alternatives.tsv"):
                self.assertEqual(
                    spl.file_sha256(os.path.join(in_d, fn)),
                    spl.file_sha256(os.path.join(out_off2, fn)),
                    f"Byte mismatch on {fn} when layer OFF",
                )
            df_act = pd.read_csv(os.path.join(out_off1, "layer_actions.tsv"), sep="\t")
            self.assertEqual(len(df_act), 0)
            self.assertEqual(list(df_act.columns), spl.LAYER_ACTION_COLS)

    def test_alternatives_t4_trace_rows_preserved_by_primary_element_id(self):
        with tempfile.TemporaryDirectory() as td:
            in_d = os.path.join(td, "in")
            out_c21 = os.path.join(td, "out_c21")
            self._make_synthetic_v071(in_d)
            spl.run_second_pass_layer(
                in_dir=in_d, out_dir=out_c21, chroms=["chr21"],
                second_pass_layer_v0=False, species="human",
            )
            with open(os.path.join(out_c21, "alternatives.tsv")) as fh:
                atxt = fh.read()
            self.assertIn("T4_TRACE_E1\t", atxt)
            self.assertIn("K4_SPLIT_E1E2\t", atxt)
            self.assertIn("LOC_chr21_P_000001\t", atxt)
            self.assertNotIn("T4_TRACE_E3\t", atxt)
            self.assertNotIn("LOC_chr2_P_000001\t", atxt)

    def test_e3_relabel_preserves_elements_membership_alternatives_bytes(self):
        with tempfile.TemporaryDirectory() as td:
            in_d = os.path.join(td, "in")
            out_e3 = os.path.join(td, "out_e3")
            out_ref = os.path.join(td, "out_ref")
            self._make_synthetic_v071(in_d)
            data = spl.stream_filter_v071_raw(in_d, ["chr21"])
            spl.write_layer_outputs(out_ref, data, actions=[])
            rel_map = {("E2", "E1"): ("recurrent_internal_ltr_like", "peeled:test;e3_key=E3K001;ancestral_shared_tsd=none")}
            spl.write_layer_outputs(
                out_e3, data,
                actions=[spl._make_action_row(action_id="E3_00001", module="E3", action="label", reason_code="recurrent_internal_ltr_like")],
                rel_relabel_map=rel_map,
            )
            for fn in ("elements.tsv", "membership.tsv", "alternatives.tsv"):
                self.assertEqual(
                    spl.file_sha256(os.path.join(out_ref, fn)),
                    spl.file_sha256(os.path.join(out_e3, fn)),
                    f"E3 unexpectedly modified {fn}",
                )
            with open(os.path.join(out_e3, "relations.tsv")) as fh:
                rtxt = fh.read()
            self.assertIn("E2\trecurrent_internal_ltr_like\tE1\tpeeled:test;e3_key=E3K001", rtxt)
            self.assertNotIn("\tnested_in\t", rtxt)

    def test_match_e3_key_tolerance_and_orient(self):
        keys = [
            {"key_id": "E3K001", "host_model": "HERVK14-int", "ltr_model": "MER41C", "rel_orient": "same", "med_cons_pos": 1401.0},
        ]
        self.assertIsNotNone(spl.match_e3_key("HERVK14-int", "MER41C", "same", 1419.5, keys, pos_tol=20.0))
        self.assertIsNone(spl.match_e3_key("HERVK14-int", "MER41C", "same", 1425.0, keys, pos_tol=20.0))
        self.assertIsNone(spl.match_e3_key("HERVK14-int", "MER41C", "opp", 1401.0, keys, pos_tol=20.0))

    def test_alt_locus_chrom_parser(self):
        self.assertEqual(spl._alt_locus_chrom("LOC_chr1_P_000001"), "chr1")
        self.assertEqual(spl._alt_locus_chrom("LOC_chr21_M_004321"), "chr21")
        self.assertEqual(spl._alt_locus_chrom("LOC_chr1_random_P_000001"), "chr1_random")
        self.assertEqual(spl._alt_locus_chrom("bad_id"), "")


class TestModuleF1(unittest.TestCase):
    def _base_kwargs(self):
        return dict(
            m_val=5,
            a_is_complete=False,
            b_is_complete=False,
            h_end_a_outer_tsd=False,
            h_end_b_outer_tsd=False,
            h_end_b_start_le200=False,
            h_end_a_pit_ge75=False,
            h_end_b_pit_ge75=False,
            h_inside_l_own_tsd=False,
            h_inside_l_younger=False,
            h_inside_recurrent=False,
            h_inside_ab_outer_tsd=False,
            join_as_insert_score=2.5,
            f1_mode="correct_flag",
        )

    def test_corrected_peeled_when_younger_or_own_tsd(self):
        kw = self._base_kwargs()
        kw["h_inside_l_younger"] = True
        r = spl.classify_f1_evidence(**kw)
        self.assertEqual(r["action"], "corrected")
        self.assertEqual(r["reason_code"], "layer_corrected_f1")
        self.assertEqual(r["ltr_handling"], "peeled_nested_in")

        kw2 = self._base_kwargs()
        kw2["h_inside_l_own_tsd"] = True
        r2 = spl.classify_f1_evidence(**kw2)
        self.assertEqual(r2["action"], "corrected")
        self.assertEqual(r2["ltr_handling"], "peeled_nested_in")

    def test_corrected_kept_when_recurrent_or_ab_tsd_only(self):
        kw = self._base_kwargs()
        kw["h_inside_recurrent"] = True
        r = spl.classify_f1_evidence(**kw)
        self.assertEqual(r["action"], "corrected")
        self.assertEqual(r["ltr_handling"], "kept_recurrent_internal_ltr_like")

        kw2 = self._base_kwargs()
        kw2["h_inside_ab_outer_tsd"] = True
        r2 = spl.classify_f1_evidence(**kw2)
        self.assertEqual(r2["action"], "corrected")
        self.assertEqual(r2["ltr_handling"], "kept_recurrent_internal_ltr_like")

    def test_untouched_when_seam_nonpositive(self):
        kw = self._base_kwargs()
        kw["h_inside_l_younger"] = True
        kw["join_as_insert_score"] = -0.05
        r = spl.classify_f1_evidence(**kw)
        self.assertEqual(r["action"], "untouched")
        self.assertEqual(r["reason_code"], "f1_seam_nonpositive")

    def test_protection_complete_with_outer_tsd_or_pit75_never_broken(self):
        # Complete with outer TSD vs L own TSD (F1A041 conflict)
        kw = self._base_kwargs()
        kw["a_is_complete"] = True
        kw["h_end_a_outer_tsd"] = True
        kw["h_inside_l_own_tsd"] = True
        r = spl.classify_f1_evidence(**kw)
        self.assertEqual(r["action"], "flagged_with_alternative")
        self.assertEqual(r["reason_code"], "f1_internal_ltr_possible")
        self.assertTrue(r["protected_complete"])

        # Complete T2 with PIT >= 0.75 vs younger L (F1A039)
        kw2 = self._base_kwargs()
        kw2["a_is_complete"] = True
        kw2["h_end_a_pit_ge75"] = True
        kw2["h_inside_l_younger"] = True
        r2 = spl.classify_f1_evidence(**kw2)
        self.assertEqual(r2["action"], "flagged_with_alternative")
        self.assertTrue(r2["protected_complete"])

        # Complete B with outer TSD (F1A010 peeled A inside T1 B)
        kw3 = self._base_kwargs()
        kw3["b_is_complete"] = True
        kw3["h_end_b_outer_tsd"] = True
        kw3["h_inside_l_younger"] = True
        r3 = spl.classify_f1_evidence(**kw3)
        self.assertEqual(r3["action"], "flagged_with_alternative")
        self.assertTrue(r3["protected_complete"])

    def test_continuity_only_flagged_and_h_end_only_untouched(self):
        # Continuity only (e.g. named3 / opp6) -> flagged_with_alternative
        kw = self._base_kwargs()
        r = spl.classify_f1_evidence(**kw)
        self.assertEqual(r["action"], "flagged_with_alternative")
        self.assertEqual(r["detail"], "continuity_only")

        # H_end only -> untouched
        kw2 = self._base_kwargs()
        kw2["h_end_b_start_le200"] = True
        r2 = spl.classify_f1_evidence(**kw2)
        self.assertEqual(r2["action"], "untouched")
        self.assertEqual(r2["reason_code"], "f1_h_end_only")

    def test_flag_only_mode_never_corrects(self):
        kw = self._base_kwargs()
        kw["h_inside_l_younger"] = True
        kw["f1_mode"] = "flag_only"
        r = spl.classify_f1_evidence(**kw)
        self.assertEqual(r["action"], "flagged_with_alternative")
        self.assertEqual(r["reason_code"], "f1_internal_ltr_possible")

    def test_tier_cap_at_t3(self):
        self.assertEqual(spl._cap_tier_at_t3("T1"), "T3")
        self.assertEqual(spl._cap_tier_at_t3("T2"), "T3")
        self.assertEqual(spl._cap_tier_at_t3("T3"), "T3")
        self.assertEqual(spl._cap_tier_at_t3("T4"), "T4")


class TestModuleTandemAndR2(unittest.TestCase):
    def test_tandem_boundary_and_full_structure_predicate(self):
        # Full boundary-consistent a_3LTR tandem -> True
        self.assertTrue(spl.is_full_boundary_tandem(50, 10, "5LTR-int-3LTR", "int-3LTR", "a_3LTR", 2.5, 1.2, "compat", "compat"))
        # Full boundary-consistent b_5LTR tandem -> True
        self.assertTrue(spl.is_full_boundary_tandem(0, 0, "5LTR-int", "5LTR-int-3LTR", "b_5LTR", 3.0, 4.0, "compat", "compat"))
        # Reject wear > 200 (split single provirus!)
        self.assertFalse(spl.is_full_boundary_tandem(201, 0, "5LTR-int-3LTR", "int-3LTR", "a_3LTR", 2.5, 1.2, "compat", "compat"))
        self.assertFalse(spl.is_full_boundary_tandem(0, 250, "5LTR-int", "5LTR-int-3LTR", "b_5LTR", 2.5, 1.2, "compat", "compat"))
        # Reject partial (missing outer LTR on partner B)
        self.assertFalse(spl.is_full_boundary_tandem(0, 0, "5LTR-int-3LTR", "int_only", "a_3LTR", 2.5, 1.2, "compat", "compat"))
        # Reject non-positive seam or nonsib_fallback
        self.assertFalse(spl.is_full_boundary_tandem(0, 0, "5LTR-int-3LTR", "int-3LTR", "a_3LTR", 2.5, -0.1, "compat", "compat"))
        self.assertFalse(spl.is_full_boundary_tandem(0, 0, "5LTR-int-3LTR", "int-3LTR", "a_3LTR", 2.5, 1.2, "nonsib_fallback", "compat"))

    def test_r2_structural_truncation_detector_family_blind(self):
        # Complete with both 5' (>=100bp, >=15%) and 3' (>=100bp, >=15%) truncations
        frags_comp = [
            {"cons_start": 255, "cons_end": 780, "frame_model_len": 780},
            {"cons_start": 1, "cons_end": 5000, "frame_model_len": 5000},
            {"cons_start": 1, "cons_end": 326, "frame_model_len": 780},
        ]
        cat, l5_t, l3_t = spl.detect_r2_structural_truncation("5LTR-int-3LTR", frags_comp, ("5LTR", "int", "3LTR"))
        self.assertEqual(cat, "complete_both_ltr_trunc")
        self.assertEqual(l5_t, 254)
        self.assertEqual(l3_t, 454)

        # Complete with intact 5' LTR -> rejected (None)
        frags_intact = [
            {"cons_start": 1, "cons_end": 780, "frame_model_len": 780},
            {"cons_start": 1, "cons_end": 5000, "frame_model_len": 5000},
            {"cons_start": 1, "cons_end": 326, "frame_model_len": 780},
        ]
        cat2, _, _ = spl.detect_r2_structural_truncation("5LTR-int-3LTR", frags_intact, ("5LTR", "int", "3LTR"))
        self.assertIsNone(cat2)

        # Partial int-3LTR with 3' truncation >= 100 bp & >= 15% -> accepted
        frags_part = [
            {"cons_start": 1000, "cons_end": 5000, "frame_model_len": 5000},
            {"cons_start": 1, "cons_end": 326, "frame_model_len": 780},
        ]
        cat3, l5_t3, l3_t3 = spl.detect_r2_structural_truncation("int-3LTR", frags_part, ("int", "3LTR"))
        self.assertEqual(cat3, "partial_int_3ltr_trunc")
        self.assertEqual(l5_t3, 0)
        self.assertEqual(l3_t3, 454)

    def test_r2_detector_source_contains_zero_family_names(self):
        import inspect
        src = inspect.getsource(spl.detect_r2_structural_truncation) + inspect.getsource(spl.run_module_r2)
        for forbidden in ("HERV17", "LTR17", "HERV-W", "HUERS", "LTR8"):
            self.assertNotIn(forbidden, src)


if __name__ == "__main__":
    unittest.main()
