#!/usr/bin/env python3
"""Self-contained unit tests for the joinTEr v0.8 LINE-1 (LINEpedia v8) engine."""

import json
from pathlib import Path
import sys
import unittest

LINE1_DIR = Path(__file__).resolve().parent
for p in (
    LINE1_DIR / "v8",
    LINE1_DIR / "v7",
    LINE1_DIR / "v6/blind_benchmark",
    LINE1_DIR / "v6",
    LINE1_DIR / "v5",
    LINE1_DIR / "v4",
    LINE1_DIR,
):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import reconstruct as v3
from rules_v8 import (
    TwinPrimingPolicy,
    UnknownFrameInvPolicy,
    V8Switches,
    twin_priming_turns,
)
from engine_v8 import Reconstructor


class TestLine1V8Engine(unittest.TestCase):
    def test_v8_policy_json_and_switches(self):
        policy_path = LINE1_DIR / "v8/v8_policy.json"
        self.assertTrue(policy_path.is_file())
        policy = json.loads(policy_path.read_text())
        self.assertFalse(policy["rm_id_used"])
        self.assertFalse(policy["primate_data_in_calibration"])
        switches = V8Switches(**policy["default_switches"])
        self.assertTrue(switches.any_enabled())
        self.assertTrue(switches.tsd_mismatch_inversion)
        self.assertTrue(switches.twin_priming_geometry)
        self.assertTrue(switches.utr3_tip_rescue)
        self.assertTrue(switches.tsd_colinear_rescue)
        self.assertTrue(switches.near3_inversion)
        self.assertTrue(switches.anchored_unknown_frame_inversion)

    def test_v8_switches_default_off(self):
        sw = V8Switches()
        self.assertFalse(sw.any_enabled())

    def test_reverse_complement_and_fragment_dataclass(self):
        self.assertEqual(v3.reverse_complement("ACGTN"), "NACGT")
        f = v3.Fragment(
            row=1, start=1000, end=2000, strand="+", model="L1PA2",
            submodels=frozenset({"L1PA2_3end"}), c_start=4500, c_end=5500,
            wear3=500, age="L1PA", div=3.2, five=False, rm_id="",
            frame="L1PA2", repeat_score=8000,
        )
        self.assertEqual(f.rm_id, "")
        self.assertEqual(f.length, 1000)

    def test_unknown_frame_inv_policy_gate(self):
        policy = json.loads((LINE1_DIR / "v8/v8_policy.json").read_text())
        uk = UnknownFrameInvPolicy(**policy["unk_inv"])

        class _Hit:
            def __init__(self, gain, coverage, identity, expected_identity):
                self.gain = gain
                self.coverage = coverage
                self.identity = identity
                self.expected_identity = expected_identity

        self.assertTrue(uk.accepts(_Hit(gain=1.2, coverage=0.90, identity=0.85, expected_identity=0.88)))
        self.assertFalse(uk.accepts(_Hit(gain=0.4, coverage=0.90, identity=0.85, expected_identity=0.88)))
        self.assertFalse(uk.accepts(_Hit(gain=1.2, coverage=0.70, identity=0.85, expected_identity=0.88)))
        self.assertFalse(uk.accepts(_Hit(gain=1.2, coverage=0.90, identity=0.60, expected_identity=0.88)))

    def test_twin_priming_policy_loaded(self):
        policy = json.loads((LINE1_DIR / "v8/v8_policy.json").read_text())
        tp = TwinPrimingPolicy(**policy["twin_priming"])
        self.assertTrue(tp.enabled)
        self.assertGreater(tp.z_div_max, 0.0)
        self.assertIsNotNone(Reconstructor)
        self.assertTrue(callable(twin_priming_turns))


if __name__ == "__main__":
    unittest.main()
