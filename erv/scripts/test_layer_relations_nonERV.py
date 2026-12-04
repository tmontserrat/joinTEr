#!/usr/bin/env python3
"""
Unit, determinism, and contract verification tests for `scripts/layer_relations_nonERV.py`.
"""

import os
import sys
import tempfile
import unittest
import pandas as pd

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS_DIR = os.path.join(REPO_DIR, "scripts")
if SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, SCRIPTS_DIR)

import layer_relations_nonERV as layer


class TestLayerRelationsNonERV(unittest.TestCase):
    def test_class_buckets_human(self):
        self.assertEqual(layer.child_class_bucket("SINE/Alu", "human"), "Alu")
        self.assertEqual(layer.child_class_bucket("LINE/L1", "human"), "L1")
        self.assertEqual(layer.child_class_bucket("Retroposon/SVA", "human"), "SVA")
        self.assertEqual(layer.child_class_bucket("DNA/hAT-Charlie", "human"), "other")
        self.assertEqual(layer.child_class_bucket("SINE/MIR", "human"), "other")
        self.assertEqual(layer.child_class_bucket("LINE/L2", "human"), "other")

    def test_class_buckets_mouse(self):
        self.assertEqual(layer.child_class_bucket("SINE/B2", "mouse"), "SINE_B")
        self.assertEqual(layer.child_class_bucket("LINE/L1", "mouse"), "L1")
        self.assertEqual(layer.child_class_bucket("LTR/Gypsy", "mouse"), "nonERV_LTR")
        self.assertEqual(layer.child_class_bucket("DNA/TcMar-Tigger", "mouse"), "other")

    def test_has_exact_own_tsd_sine_and_dna(self):
        # Construct a synthetic sequence with genuinely distinct left/right flanks
        flank_l = "GCTACCGAACGTTCGATAGCCAATCGATG"
        tsd7 = "AAGCTCG"
        body = "CCGGTTAACGGTTAACGGTTAACGGTTAACGGTTAA"
        flank_r = "TTGCAGTCCTAGGCTTAACGGAACCTGGT"
        seq = flank_l + tsd7 + body + tsd7 + flank_r
        # 1-based inclusive coordinates of `body`
        start_1b = len(flank_l) + len(tsd7) + 1
        end_1b = start_1b + len(body) - 1
        self.assertTrue(layer.has_exact_own_tsd(seq, start_1b, end_1b, "SINE"))

        # Without a matching TSD (distinct flanking 7-mers), must return False
        seq_no_tsd = flank_l + "TGCATGC" + body + "CGTAAGT" + flank_r
        self.assertFalse(layer.has_exact_own_tsd(seq_no_tsd, start_1b, end_1b, "SINE"))

        # Low-complexity homopolymer flank must be rejected
        seq_poly_a = flank_l + "AAAAAAA" + body + "AAAAAAA" + flank_r
        self.assertFalse(layer.has_exact_own_tsd(seq_poly_a, start_1b, end_1b, "SINE"))

        # 4 bp TSD for DNA transposon
        tsd4 = "CAGT"
        seq_dna = flank_l + tsd4 + body + tsd4 + flank_r
        s_dna = len(flank_l) + len(tsd4) + 1
        e_dna = s_dna + len(body) - 1
        self.assertTrue(layer.has_exact_own_tsd(seq_dna, s_dna, e_dna, "DNA"))

    def test_mouse_chrom_guard_rejects_chr4(self):
        cfg = layer.default_paths_for_species("mouse")
        with tempfile.TemporaryDirectory(prefix="test_mm_bad_") as td:
            with self.assertRaises(AssertionError):
                layer.annotate_non_erv_relations(
                    species="mouse",
                    in_dir=cfg["in_dir"],
                    out_dir=td,
                    rm_path=cfg["rm_path"],
                    erv_pkl_path=cfg["erv_pkl"],
                    ev_tsv_path=cfg["ev_tsv"],
                    params_path=cfg["params"],
                    fasta_path=cfg["fasta"],
                    chroms=["chr1", "chr4"],
                )

    def test_determinism_chr22_and_byte_identity(self):
        cfg = layer.default_paths_for_species("human")
        required = [cfg["in_dir"], cfg["rm_path"], cfg["erv_pkl"], cfg["ev_tsv"], cfg["params"], cfg["fasta"]]
        if not all(os.path.exists(p) for p in required):
            self.skipTest("Optional integration check skipped: local GRCh38 data / out_v08 not present.")
        with tempfile.TemporaryDirectory(prefix="test_det_chr22_") as td:
            d1 = os.path.join(td, "run1")
            d2 = os.path.join(td, "run2")
            s1 = layer.annotate_non_erv_relations(
                species="human",
                in_dir=cfg["in_dir"],
                out_dir=d1,
                rm_path=cfg["rm_path"],
                erv_pkl_path=cfg["erv_pkl"],
                ev_tsv_path=cfg["ev_tsv"],
                params_path=cfg["params"],
                fasta_path=cfg["fasta"],
                chroms=["chr22"],
            )
            s2 = layer.annotate_non_erv_relations(
                species="human",
                in_dir=cfg["in_dir"],
                out_dir=d2,
                rm_path=cfg["rm_path"],
                erv_pkl_path=cfg["erv_pkl"],
                ev_tsv_path=cfg["ev_tsv"],
                params_path=cfg["params"],
                fasta_path=cfg["fasta"],
                chroms=["chr22"],
            )
            self.assertEqual(s1["new_relations_nonERV_rows"], s2["new_relations_nonERV_rows"])
            for fn in ("relations_nonERV.tsv", "relations_all.tsv"):
                h1 = layer.sha256_file(os.path.join(d1, fn))
                h2 = layer.sha256_file(os.path.join(d2, fn))
                self.assertEqual(h1, h2, f"Non-deterministic output on chr22/{fn}")
            self.assertTrue(s1["checks"]["frozen_v08_byte_identical"])
            self.assertTrue(s1["checks"]["relations_all_prefix_byte_identical_to_orig"])
            self.assertTrue(s1["checks"]["geometry_and_membership_all_pass"])

    def test_production_outputs_exist_and_valid(self):
        out_h = os.path.join(REPO_DIR, "out_v08_relations_layer")
        if not os.path.isdir(out_h):
            self.skipTest("Optional integration check skipped: pre-built out_v08_relations_layer/ not present.")
        for fn in ("relations_nonERV.tsv", "relations_all.tsv", "manifest.tsv", "outputs.sha256", "summary.json"):
            self.assertTrue(os.path.exists(os.path.join(out_h, fn)), f"Missing {fn}")
        df_ne = pd.read_csv(os.path.join(out_h, "relations_nonERV.tsv"), sep="\t", nrows=50)
        self.assertEqual(list(df_ne.columns), ["element_id_a", "relation", "element_id_b", "evidence"])
        self.assertTrue((df_ne["relation"] == "nested_in").all())


if __name__ == "__main__":
    unittest.main()
