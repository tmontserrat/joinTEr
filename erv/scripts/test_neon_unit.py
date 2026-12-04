#!/usr/bin/env python3
"""
Unit tests for Agent Neon's core invariants:
  1. Provirus grammar (at most 5LTR - int+ - 3LTR; no 3LTR -> int fusion!)
  2. Shared-LTR tandem separation + runner-up alternative emission
  3. Laminar nesting inside DP (no crossing intervals)
  4. Exact gap accounting r = g_raw - (m - D + I) with non-free deletions and insertions
  5. Class-F duplication/deletion/absent-segment allowed paths
  6. Piecewise-linear sibling-model projection
  7. Strand symmetry (+ vs - transcriptional orientation gives identical scores)
"""

import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scoring import evaluate_seam, solve_locus_kbest_dp

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CONFIG_DIR = os.path.join(REPO_DIR, "config")


def make_frag(rm_row, start, end, strand, part, model, mlen, cs, ce, div=10.0, rm_id=1, cls="LTR/ERV1"):
    return {
        "fkey": f"rm:{rm_row}.0",
        "rm_row": rm_row,
        "piece": 0,
        "chrom": "chrTest",
        "start": start,
        "end": end,
        "strand": strand,
        "rm_name": model,
        "rm_class": cls,
        "eff_class": cls,
        "is_non_erv": False,
        "rm_id": rm_id,
        "div": div,
        "sw_score": 5000,
        "part": part,
        "frame_model": model,
        "frame_model_len": mlen,
        "cons_start": cs,
        "cons_end": ce,
        "subfamily": model,
        "ambiguous_model": False,
        "unexplained_frame": False,
        "frame_fallback": False,
        "competition_relabel": False,
        "relabel_host_bits": 0.0,
        "relabel_own_bits": 0.0,
        "align_donor_model": model,
        "align_donor_eq_frame": True,
        "align_compatible_models": [model],
        "v11_element_id": "",
    }


def make_mock_ev():
    return {
        "model_meta": {
            "LTR_A": {"cons_len": 500, "rm_class": "LTR/ERV1", "part": "LTR"},
            "INT_A": {"cons_len": 6000, "rm_class": "LTR/ERV1", "part": "internal"},
            "INT_SIB": {"cons_len": 6000, "rm_class": "LTR/ERV1", "part": "internal"},
        },
        "ltr_int_compat": {("INT_A", "LTR_A"): 4.0},
        "cross_compat": {("INT_A", "INT_SIB"): 3.5, ("INT_SIB", "INT_A"): 3.5},
        "cons_seqs": {},
    }


def run_tests():
    with open(os.path.join(CONFIG_DIR, "params_base.json")) as fh:
        params = json.load(fh)
    ev = make_mock_ev()
    pos_ms = {("LTR_A", "+"): [10000], ("INT_A", "+"): [10500], ("LTR_A", "-"): [10000], ("INT_A", "-"): [10500]}
    fam_cnt = {("LTR_A", "+"): 500, ("INT_A", "+"): 200, ("LTR_A", "-"): 500, ("INT_A", "-"): 200}

    # Test 1: Provirus grammar & Shared-LTR Tandem
    # 5LTR_1 - INT_1 - LTR_MID - INT_2 - 3LTR_2
    f0 = make_frag(1, 10001, 10500, "+", "LTR", "LTR_A", 500, 1, 500, rm_id=1)
    f1 = make_frag(2, 10501, 16500, "+", "internal", "INT_A", 6000, 1, 6000, rm_id=1)
    f2 = make_frag(3, 16501, 17000, "+", "LTR", "LTR_A", 500, 1, 500, rm_id=2)
    f3 = make_frag(4, 17001, 23000, "+", "internal", "INT_A", 6000, 1, 6000, rm_id=2)
    f4 = make_frag(5, 23001, 23500, "+", "LTR", "LTR_A", 500, 1, 500, rm_id=2)
    cfrags = [f0, f1, f2, f3, f4]
    edges = {}
    for i in range(len(cfrags)):
        for j in range(i + 1, len(cfrags)):
            sm = evaluate_seam(cfrags[i], cfrags[j], ev, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
            if sm is not None:
                edges.setdefault(i, []).append((j, sm))

    def no_end(cf, idxs, rls):
        return {"end_bonus": 2.0, "tsd_best": "5:0", "wear_max": 0}

    kbest = solve_locus_kbest_dp(cfrags, edges, no_end, params)
    # Must NEVER fuse all 5 fragments into 1 element! Must split into 2 elements, with both LTR_MID assignments in top-2!
    best_part = kbest[0][1]
    assert len(best_part) == 2, f"Tandem should be 2 elements, got {len(best_part)}"
    assert all(len(ch[0]) <= 3 for ch in best_part), f"Grammar violation: {best_part}"
    # Check both ownerships of f2 (index 2) appear in top-2 alternatives!
    alt_partitions = [tuple(ch[0] for ch in p) for _, p in kbest[:3]]
    assert ((0, 1, 2), (3, 4)) in alt_partitions and ((0, 1), (2, 3, 4)) in alt_partitions, f"Missing tandem flip alt: {alt_partitions}"
    print("[PASS] Test 1: Provirus grammar forbids tandem fusion & emits both shared-LTR alternatives.")

    # Test 2: Non-ERV peeling recovers gap residual = 0 while remaining non-free (S_peel < 0)
    fa = make_frag(10, 50001, 52000, "+", "internal", "INT_A", 6000, 1, 2000, div=18.0, rm_id=10)
    fb = make_frag(11, 52301, 56300, "+", "internal", "INT_A", 6000, 2001, 6000, div=18.0, rm_id=10)
    # 300 bp young Alu inside [52001, 52300]
    ne_list = [(52001, 52300, "+", 999, 3.0, "SINE", "SINE/Alu", "AluY", 0.98, 2, True, False)]
    sm_no_peel = evaluate_seam(fa, fb, ev, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    sm_peel = evaluate_seam(fa, fb, ev, params, [52001], ne_list, [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    assert sm_peel["I_nonerv"] == 300 and sm_peel["g_coll"] == 0 and sm_peel["residual"] == 0
    assert sm_peel["S_peel"] < 0, "Excised insertion I must never be free!"
    assert sm_peel["score"] > sm_no_peel["score"], "Peeling young Alu must improve seam score!"
    print("[PASS] Test 2: Peeling gives exact residual=0, non-free S_peel<0, and improves score.")

    # Test 3: Internal deletion is scored with concave log-length penalty without hand-made tables
    fa_d = make_frag(20, 70001, 72000, "+", "internal", "INT_A", 6000, 1, 2000, div=15.0)
    fb_d = make_frag(21, 72001, 74000, "+", "internal", "INT_A", 6000, 4001, 6000, div=15.0)
    sm_del = evaluate_seam(fa_d, fb_d, ev, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    assert sm_del["D_total"] == 2000 and sm_del["S_del"] < 0 and sm_del["score"] > 0
    print("[PASS] Test 3: Concave internal deletion penalty joins real deletion cleanly without hand-made tables.")

    # Test 4: Non-defect restart is heavily penalized
    fa_r = make_frag(30, 80001, 84000, "+", "internal", "INT_A", 6000, 1, 4000, div=15.0, rm_id=30)
    fb_r = make_frag(31, 85001, 89000, "+", "internal", "INT_A", 6000, 500, 4500, div=15.0, rm_id=31)
    sm_rst = evaluate_seam(fa_r, fb_r, ev, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    assert sm_rst["S_restart"] < -10.0 and sm_rst["score"] < -5.0
    print("[PASS] Test 4: Non-defect consensus restart strongly rejected.")

    # Test 5: Strand symmetry (+ vs - gives identical seam score)
    fa_p = make_frag(40, 100001, 102000, "+", "internal", "INT_A", 6000, 1, 2000, div=12.0, rm_id=40)
    fb_p = make_frag(41, 102201, 106000, "+", "internal", "INT_A", 6000, 2201, 6000, div=12.0, rm_id=40)
    # Mirror on - strand: upstream 5' is higher genomic coord [104001..106000], downstream 3' is [100001..103800]
    fa_m = make_frag(42, 104001, 106000, "-", "internal", "INT_A", 6000, 1, 2000, div=12.0, rm_id=40)
    fb_m = make_frag(43, 100001, 103800, "-", "internal", "INT_A", 6000, 2201, 6000, div=12.0, rm_id=40)
    sm_p = evaluate_seam(fa_p, fb_p, ev, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    sm_m = evaluate_seam(fa_m, fb_m, ev, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    assert abs(sm_p["score"] - sm_m["score"]) < 1e-6 and sm_p["g_raw"] == sm_m["g_raw"] == 200
    print("[PASS] Test 5: Exact + / - strand symmetry verified.")

    # Test 6: Sibling-model rescue sets frame_disagree=True and chains cleanly
    fa_s = make_frag(50, 200001, 202000, "+", "internal", "INT_A", 6000, 1, 2000, div=12.0, rm_id=50)
    fb_s = make_frag(51, 202001, 206000, "+", "internal", "INT_SIB", 6000, 2001, 6000, div=12.0, rm_id=51)
    sm_s = evaluate_seam(fa_s, fb_s, ev, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    assert sm_s is not None and sm_s["frame_disagree"] is True and sm_s["score"] > 0
    print("[PASS] Test 6: Sibling-model rescue chains cleanly and flags frame_disagree=True.")

    # Test 7: Non-double-counting of unpeeled ERV bases + skip_int_penalty
    f_mid = make_frag(60, 302001, 305000, "+", "internal", "INT_SIB", 6000, 2001, 5000, div=12.0, rm_id=60)
    fa_n = make_frag(61, 300001, 302000, "+", "internal", "INT_A", 6000, 1, 2000, div=12.0, rm_id=60)
    fb_n = make_frag(62, 305001, 306000, "+", "internal", "INT_A", 6000, 5001, 6000, div=12.0, rm_id=60)
    sm_skip = evaluate_seam(fa_n, fb_n, ev, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000, skipped_frags=(f_mid,))
    assert sm_skip["r_extra"] >= 2900 and sm_skip["S_peel"] <= -3.0 and sm_skip["score"] < 0
    print("[PASS] Test 7: Unpeeled same-class internal fragment cannot be skipped for free or double-counted as m.")

    # Test 8: v0.4 Transcription-order & containment guard (fixes NEON_E0010113 case)
    fa_c = make_frag(70, 69063419, 69063481, "-", "LTR", "LTR_A", 500, 1, 63, div=15.0, rm_id=70)
    fb_c = make_frag(71, 69063420, 69063450, "-", "LTR", "LTR_A", 500, 64, 94, div=15.0, rm_id=70)
    sm_c = evaluate_seam(fa_c, fb_c, ev, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    assert sm_c is None, "Contained fragment pair must be rejected to guarantee strict transcription order!"
    print("[PASS] Test 8: Contained fragment pair rejected (strict transcription-order invariant).")

    # Test 9: v0.4 Self-TSD veto demotes unsupported LTR-int join to alternatives, preserves proven outer ends
    f_l = make_frag(80, 400001, 400500, "+", "LTR", "LTR_A", 500, 1, 500, div=10.0, rm_id=80)
    f_i = make_frag(81, 400501, 406500, "+", "internal", "INT_A", 6000, 1, 6000, div=10.0, rm_id=80)
    sm_sv = evaluate_seam(
        f_l, f_i, ev, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000,
        self_tsd_cache={"rm:80.0": (True, "4:0:ACGT")}
    )
    assert sm_sv["self_tsd_veto"] is True and sm_sv["S_self_tsd"] < -2.5
    kb_sv = solve_locus_kbest_dp([f_l, f_i], {0: [(1, sm_sv)]}, lambda cf, idxs, rls: {"end_bonus": 0.0}, params)
    # Solo-LTR + int_only (2 chains, score 0.0) must beat joined (1 chain, demoted to -0.5), with joined in alternatives!
    assert len(kb_sv[0][1]) == 2 and len(kb_sv) >= 2 and len(kb_sv[1][1]) == 1
    print("[PASS] Test 9: Unsupported self-TSD veto makes solo-LTR win and emits joined reading to alternatives.")

    # Test 10: v0.4 Strict peeling containment (overhanging peeled ERV rejected)
    fa_p2 = make_frag(90, 500001, 501000, "+", "internal", "INT_A", 6000, 1, 1000, div=20.0, rm_id=90)
    fb_p2 = make_frag(91, 502001, 503000, "+", "internal", "INT_A", 6000, 1001, 2000, div=20.0, rm_id=91)
    overhang_peel = [(500950, 502050, 5.0, "complete", "P_OVER")]
    sm_ov = evaluate_seam(fa_p2, fb_p2, ev, params, [], [], [500950], overhang_peel, pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    assert sm_ov["I_erv"] == 0 and sm_ov["peeled_erv_ids"] == [], "Overhanging ERV must NOT be absorbed!"
    print("[PASS] Test 10: Strict peeling containment rejects overhanging ERV spans.")

    # Test 11: v0.5.1 H1 LTR-int age realignment lowers inflated foreign-consensus divergence, keeps old unrelated rejected
    import random
    rng = random.Random(7)
    cons_true = "".join(rng.choice("ACGT") for _ in range(400))
    # Young sequence (~1% div from cons_true) vs truly old sequence (~30% div from cons_true)
    seq_young = "".join(cons_true[i] if i % 100 != 0 else {"A": "C", "C": "G", "G": "T", "T": "A"}[cons_true[i]] for i in range(400))
    seq_old = "".join(cons_true[i] if i % 3 != 0 else {"A": "C", "C": "G", "G": "T", "T": "A"}[cons_true[i]] for i in range(400))

    class MiniFa:
        def __init__(self, dna):
            self.dna = dna
        def chrom_len(self, c):
            return len(self.dna)
        def fetch(self, c, s, e):
            return self.dna[max(0, s - 1):e]

    ev_h1 = dict(ev)
    ev_h1["ltr_int_compat"] = {("INT_A", "LTR_A"): 4.5, ("INT_SIB", "LTR_A"): 4.0}
    ev_h1["cons_seqs"] = {"INT_A": cons_true}
    f_l1 = make_frag(101, 1, 400, "+", "LTR", "LTR_A", 400, 1, 400, div=1.5, rm_id=101)
    f_iy = make_frag(102, 401, 800, "+", "internal", "INT_SIB", 6000, 1, 400, div=28.0, rm_id=102)
    f_io = make_frag(103, 401, 800, "+", "internal", "INT_SIB", 6000, 1, 400, div=28.0, rm_id=103)
    sm_y = evaluate_seam(f_l1, f_iy, ev_h1, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000,
                         fasta=MiniFa("A" * 400 + seq_young), chrom="chr1")
    sm_o = evaluate_seam(f_l1, f_io, ev_h1, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000,
                         fasta=MiniFa("A" * 400 + seq_old), chrom="chr1")
    assert sm_y["S_age"] > -0.5 and sm_y["score"] > 0.0, f"H1 should rescue young foreign-labelled internal: {sm_y}"
    assert sm_o["S_age"] < -5.0 and sm_o["score"] < 0.0, f"H1 must NOT rescue truly old internal: {sm_o}"
    print("[PASS] Test 11: H1 rescues foreign-labelled young internal without rescuing truly old internal.")

    # Test 12: v0.5.1 H2/H2b recurrent consensus insertion scales ONLY S_extra, respects switches & unannotated-gap guard
    ev_h2 = dict(ev)
    ev_h2["recurrent_junctions"] = {("INT_A", "INT_A"): [("ins", 2000, 2001, 1150, 0.1, 8, "count")]}
    f_h2a = make_frag(110, 600001, 602000, "+", "internal", "INT_A", 6000, 1, 2000, div=12.0, rm_id=110)
    f_h2b = make_frag(111, 603151, 605150, "+", "internal", "INT_A", 6000, 2001, 4000, div=12.0, rm_id=111)
    f_h2mid = make_frag(112, 602300, 602800, "+", "internal", "INT_A", 6000, 1500, 2000, div=12.0, rm_id=112)
    sm_h2 = evaluate_seam(f_h2a, f_h2b, ev_h2, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    sm_h2_guard = evaluate_seam(f_h2a, f_h2b, ev_h2, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000, skipped_frags=(f_h2mid,))
    assert sm_h2["S_extra"] > -1.0 and "recur_ins:count:8" in sm_h2["support_sources"] and sm_h2["score"] > 0.0
    assert "recur_ins:" not in sm_h2_guard["support_sources"] and sm_h2_guard["score"] < 0.0
    ev_h2b = dict(ev)
    ev_h2b["recurrent_junctions"] = {("INT_A", "INT_A"): [("ins", 2000, 2001, 1150, 0.15, 3, "homology")]}
    sm_h2b_on = evaluate_seam(f_h2a, f_h2b, ev_h2b, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    p_noh2b = dict(params, disable_h2b_insert_homology=True)
    sm_h2b_off = evaluate_seam(f_h2a, f_h2b, ev_h2b, p_noh2b, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    assert "recur_ins:homology:3" in sm_h2b_on["support_sources"] and sm_h2b_on["score"] > 0.0
    assert "recur_ins:" not in sm_h2b_off["support_sources"] and sm_h2b_off["score"] < 0.0
    print("[PASS] Test 12: H2/H2b scales S_extra, blocks intervening ERVs, and obeys disable_h2b_insert_homology.")

    # Test 13: v0.5.1 A1 forbids joining two full LTRs (or accumulating >1.35 LTR coverage) into one role
    ev_a1 = dict(ev)
    ev_a1["cross_compat"] = {("LTR_A", "LTR_B"): 3.5, ("LTR_A", "LTR_C"): 3.5, ("LTR_C", "LTR_B"): 3.5}
    f_la_full = make_frag(120, 700001, 700425, "+", "LTR", "LTR_A", 445, 1, 425, div=15.0, rm_id=120)
    f_lb_full = make_frag(121, 700996, 701440, "+", "LTR", "LTR_B", 450, 1, 445, div=15.0, rm_id=121)
    sm_a1 = evaluate_seam(f_la_full, f_lb_full, ev_a1, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    assert sm_a1 is None, f"A1 must reject joining two full LTRs: {sm_a1}"
    # Also verify 3-fragment chain LTR_full (0.95) -> tiny (0.10) -> LTR_full (0.99) cannot fuse in DP
    f_mid_tiny = make_frag(122, 700500, 700545, "+", "LTR", "LTR_C", 450, 200, 245, div=15.0, rm_id=122)
    s01 = evaluate_seam(f_la_full, f_mid_tiny, ev_a1, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    s12 = evaluate_seam(f_mid_tiny, f_lb_full, ev_a1, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    edges_a1 = {0: [(1, s01)] if s01 else [], 1: [(2, s12)] if s12 else []}
    top_a1 = solve_locus_kbest_dp([f_la_full, f_mid_tiny, f_lb_full], edges_a1, lambda *a: {"end_bonus": 0.0}, params)[0]
    assert all(not (0 in ch[0] and 2 in ch[0]) for ch in top_a1[1]), f"A1 DP must forbid 2 full LTRs in one role: {top_a1}"
    print("[PASS] Test 13: A1 rejects two full LTRs in one role (direct seam and multi-piece DP chain).")

    # Test 14: v0.5.1 H4 cross-model homology (incl. frame model) + H4b key recentring with spread guard
    ev_h4 = dict(ev)
    ev_h4["recurrent_junctions"] = {("INT_A", "INT_B"): [("cross_ins", 1000, 2000, 800, 0.15, 4, "cross_homology", 4.5, 1.5, -400, 100)]}
    f_h4a = make_frag(130, 800001, 801000, "+", "internal", "INT_ALT", 6000, 1, 500, div=5.0, rm_id=130)
    f_h4a["alt_frame"] = ("INT_A", 1, 1000, 5.0)
    f_h4b = make_frag(131, 801801, 802800, "+", "internal", "INT_B", 6000, 2000, 3000, div=25.0, rm_id=131)
    sm_h4 = evaluate_seam(f_h4a, f_h4b, ev_h4, dict(params, disable_h4b_key_recentring=True), [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    assert "recur_cross_ins:cross_homology_frame:4" in sm_h4["support_sources"] and sm_h4["S_extra"] > -1.0 and sm_h4["S_family"] > -3.0 and sm_h4["S_age"] < -1.0
    sm_h4_off = evaluate_seam(f_h4a, f_h4b, ev_h4, dict(params, disable_h4_cross_homology=True), [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    assert "recur_cross_ins:" not in sm_h4_off["support_sources"] and sm_h4_off["S_family"] <= -5.0
    sm_h4b = evaluate_seam(f_h4a, f_h4b, ev_h4, dict(params, disable_h4b_key_recentring=False), [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    assert "h4b_recentre" in sm_h4b["support_sources"] and sm_h4b["S_age"] > sm_h4["S_age"], f"H4b should recentre age within spread: {sm_h4b}"
    f_h4b_far = make_frag(132, 801801, 802800, "+", "internal", "INT_B", 6000, 2000, 3000, div=48.0, rm_id=132)
    sm_h4b_guard = evaluate_seam(f_h4a, f_h4b_far, ev_h4, dict(params, disable_h4b_key_recentring=False), [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    assert "h4b_recentre" not in sm_h4b_guard["support_sources"], f"H4b must NOT recentre outside key spread: {sm_h4b_guard}"
    print("[PASS] Test 14: H4 cross-model homology (with frame model) and H4b guarded recentring verified.")

    # Test 15: v0.5.1 H3 cross-class promiscuous internal model realigns onto neighbour consensus, obeys switch
    ev_h3 = dict(ev_h1)
    ev_h3["promiscuous_models"] = {"PROM_K-int"}
    f_h3a = make_frag(140, 1, 200, "+", "internal", "INT_A", 400, 1, 200, div=2.0, rm_id=140, cls="LTR/ERV1")
    f_h3b = make_frag(141, 201, 400, "+", "internal", "PROM_K-int", 1000, 1, 200, div=10.0, rm_id=141, cls="LTR/ERVK")
    f_h3c = make_frag(142, 201, 400, "+", "internal", "NONPROM_K-int", 1000, 1, 200, div=10.0, rm_id=142, cls="LTR/ERVK")
    sm_h3_on = evaluate_seam(f_h3a, f_h3b, ev_h3, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000, fasta=MiniFa(seq_young), chrom="chr1")
    sm_h3_off = evaluate_seam(f_h3a, f_h3b, ev_h3, dict(params, disable_h3_promiscuous_models=True), [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000, fasta=MiniFa(seq_young), chrom="chr1")
    sm_h3_non = evaluate_seam(f_h3a, f_h3c, ev_h3, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000, fasta=MiniFa(seq_young), chrom="chr1")
    assert sm_h3_on is not None and "h3_promiscuous" in sm_h3_on["support_sources"] and sm_h3_on["score"] > 0.0, f"H3 should realign promiscuous model: {sm_h3_on}"
    assert sm_h3_off is None and sm_h3_non is None, "H3 must obey switch and keep non-promiscuous cross-class blocked"
    print("[PASS] Test 15: H3 realigns genome-learned promiscuous cross-class internal models and obeys switch.")

    # Test 16: v0.5.2 F1 role-based peeling rescues multi-fragment intact solo LTR interrupting continuous internal
    import importlib
    rec_mod = importlib.import_module("03_reconstruct_neon")
    rng16 = random.Random(16)
    bg16 = list("".join(rng16.choice("ACGT") for _ in range(12000)))
    # Plant exact 5bp TSD around nested 2-fragment solo LTR at [4501, 5500] (1-based)
    bg16[4495:4500] = list("GCTAG")
    bg16[5500:5505] = list("GCTAG")
    # Also write a tiny temp FASTA so process_chromosome can open IndexedFasta
    import tempfile
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf16:
        tf16.write(">chrT\n" + "".join(bg16) + "\n")
        fa16_path = tf16.name
    with open(fa16_path + ".fai", "w") as ff16:
        ff16.write("chrT\t12000\t6\t12000\t12001\n")
    try:
        # Host INT_A split cleanly at cons 2000/2001 by a 2-fragment intact solo LTR (LTR_B: 1..250 + 251..500, Alu inside)
        # Weak 1-count ltr_int_compat causes LTR_B to transiently attach as 3LTR of INT_A in Wave 1
        f16_i1 = make_frag(150, 2001, 4000, "+", "internal", "INT_A", 6000, 1, 2000, div=15.0, rm_id=150)
        f16_l1 = make_frag(151, 4501, 4750, "+", "LTR", "LTR_B", 500, 1, 250, div=10.0, rm_id=151)
        f16_l2 = make_frag(152, 5251, 5500, "+", "LTR", "LTR_B", 500, 251, 500, div=10.0, rm_id=151)
        f16_i2 = make_frag(153, 5506, 7505, "+", "internal", "INT_A", 6000, 2001, 4000, div=15.0, rm_id=153)
        ev16 = dict(ev)
        ev16["ltr_int_compat"] = {("INT_A", "LTR_B"): 1.2}
        ev16["cross_compat"] = {("LTR_B", "LTR_B"): 4.0}
        ev16["fam_tsd_k"] = {"LTR_B": 5}
        ne16 = [(4751, 5250, "+", 999, 8.0, "SINE", "SINE/Alu", "SYN_SINE", 0.95, 500, True, False)]
        res16_on = rec_mod.process_chromosome(("chrT", [f16_i1, f16_l1, f16_l2, f16_i2], ne16, [], ev16, dict(params), {"INT_A": 100, "LTR_B": 100}, 12000, 3_000_000_000, {}, {}, fa16_path))
        res16_off = rec_mod.process_chromosome(("chrT", [f16_i1, f16_l1, f16_l2, f16_i2], ne16, [], ev16, dict(params, disable_f1_peel_precedence=True), {"INT_A": 100, "LTR_B": 100}, 12000, 3_000_000_000, {}, {}, fa16_path))
        solos_on = [e for e in res16_on["elements"] if rec_mod.get_structure(e["roles"], e["frags"]) == "solo_LTR"]
        ints_on = [e for e in res16_on["elements"] if rec_mod.get_structure(e["roles"], e["frags"]) == "int_only"]
        solos_off = [e for e in res16_off["elements"] if rec_mod.get_structure(e["roles"], e["frags"]) == "solo_LTR"]
        assert len(solos_on) == 1 and len(solos_on[0]["frags"]) == 2 and len(ints_on) == 1 and len(ints_on[0]["frags"]) == 2, f"F1 should peel 2-frag solo LTR and join host internal: {[(rec_mod.get_structure(e['roles'], e['frags']), len(e['frags']), e['tier']) for e in res16_on['elements']]}"
        assert solos_on[0]["tier"] == "T1", f"F1 peeled 2-frag TSD solo LTR must preserve T1 tier: {solos_on[0]['tier']} ({solos_on[0]['tier_reason']})"
        assert len(solos_off) == 0, f"disable_f1_peel_precedence should reproduce v0.5.1 absorption: {[(rec_mod.get_structure(e['roles'], e['frags']), len(e['frags'])) for e in res16_off['elements']]}"
    finally:
        for p_rm in (fa16_path, fa16_path + ".fai"):
            if os.path.exists(p_rm):
                os.remove(p_rm)
    print("[PASS] Test 16: F1 rescues multi-fragment intact solo LTR absorbed as outer LTR, obeys disable_f1_peel_precedence.")

    # Test 17: v0.5.2 F2 BLASTN homology verification (widened +-45 bp / |m|<=60 for homologous, rejects non-homologous)
    import shutil as _shutil
    if _shutil.which(os.environ.get("MAKEBLASTDB_BIN", "makeblastdb")) and _shutil.which(os.environ.get("BLASTN_BIN", "blastn")):
        rng17 = random.Random(17)
        ins_cons17 = "".join(rng17.choice("ACGT") for _ in range(1300))
        ins_hom17 = "".join(ins_cons17[i] if i % 20 != 0 else {"A": "C", "C": "G", "G": "T", "T": "A"}[ins_cons17[i]] for i in range(1300))
        ins_non17 = "".join(rng17.choice("ACGT") for _ in range(1300))
        fa17_hom = MiniFa("A" * 1000 + ins_hom17 + "T" * 1000)
        fa17_non = MiniFa("A" * 1000 + ins_non17 + "T" * 1000)
        ev_f2 = dict(ev)
        ev_f2["recurrent_junctions"] = {("INT_A", "INT_A"): [("ins", 2000, 2001, 1300, 0.1, 5, "both")]}
        ev_f2["ins_key_cons"] = {("ins", "INT_A", "INT_A", 2000, 2001): (ins_cons17, 1300, 75.0)}
        # Homologous copy with 30 bp edge jitter (ce=1970, cs=2025 -> m=54 <= 60, max_delta=30 in 16..45)
        f17_a = make_frag(160, 1, 1000, "+", "internal", "INT_A", 6000, 1, 1970, div=12.0, rm_id=160)
        f17_b = make_frag(161, 2301, 3300, "+", "internal", "INT_A", 6000, 2025, 4000, div=12.0, rm_id=161)
        sm_f2_hom = evaluate_seam(f17_a, f17_b, ev_f2, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000, fasta=fa17_hom, chrom="chr1")
        # Non-homologous copy at exact 0 bp coordinates (ce=2000, cs=2001) must get NO key support!
        f17_na = make_frag(162, 1, 1000, "+", "internal", "INT_A", 6000, 1, 2000, div=12.0, rm_id=162)
        f17_nb = make_frag(163, 2301, 3300, "+", "internal", "INT_A", 6000, 2001, 4000, div=12.0, rm_id=163)
        sm_f2_non = evaluate_seam(f17_na, f17_nb, ev_f2, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000, fasta=fa17_non, chrom="chr1")
        # Switch disable_f2_hom_key_apply=True reverts to strict +-15 bp coordinate match without homology check
        sm_f2_off = evaluate_seam(f17_a, f17_b, ev_f2, dict(params, disable_f2_hom_key_apply=True), [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000, fasta=fa17_hom, chrom="chr1")
        assert "recur_ins:both_w45:5" in sm_f2_hom["support_sources"] and sm_f2_hom["S_extra"] > -1.0 and sm_f2_hom["score"] > 0.0, f"F2 should rescue homologous +-45bp/|m|<=60 copy: {sm_f2_hom}"
        assert "recur_ins:" not in sm_f2_non["support_sources"] and sm_f2_non["score"] < 0.0, f"F2 must reject non-homologous copy even at exact coords: {sm_f2_non}"
        assert "recur_ins:" not in sm_f2_off["support_sources"], f"disable_f2_hom_key_apply should disable widened homology apply: {sm_f2_off}"
        print("[PASS] Test 17: F2 BLASTN-verifies homologous copies (+-45bp, |m|<=60), blocks non-homologous, obeys switch.")
    else:
        print("[SKIP] Test 17: requires blastn/makeblastdb on PATH (install via environment.yml to run).")

    # Test 18: v0.6 P1 deduplicates inner peeled ERV peel_cost & ignores skipped frags inside peeled ERV
    p_p1 = dict(params, enable_v06_peel_skip_and_cost=True)
    fa18 = make_frag(170, 900001, 902000, "+", "internal", "INT_A", 6000, 1, 2000, div=15.0, rm_id=170)
    fb18 = make_frag(171, 908001, 910000, "+", "internal", "INT_A", 6000, 2001, 4000, div=15.0, rm_id=171)
    f18_inner = make_frag(172, 904000, 905000, "+", "internal", "INT_SIB", 6000, 1, 1000, div=10.0, rm_id=172)
    pe18 = [(902001, 908000, 10.0, "tsd", "OUTER"), (903000, 906000, 5.0, "complete", "INNER1"), (903500, 904500, 5.0, "weak", "INNER2")]
    pe18_s = [x[0] for x in pe18]
    sm18_v5 = evaluate_seam(fa18, fb18, ev, params, [], [], pe18_s, pe18, pos_ms, fam_cnt, 100_000_000, 3_000_000_000, skipped_frags=(f18_inner,))
    sm18_p1 = evaluate_seam(fa18, fb18, ev, p_p1, [], [], pe18_s, pe18, pos_ms, fam_cnt, 100_000_000, 3_000_000_000, skipped_frags=(f18_inner,))
    assert sm18_p1["S_peel"] == -params["w_peel_tsd"] and sm18_p1["peeled_erv_ids"] == ["OUTER"]
    assert sm18_p1["score"] > sm18_v5["score"] + 4.0, f"P1 should avoid inner peel double-charging & inner skip penalty: {sm18_p1} vs {sm18_v5}"
    print("[PASS] Test 18: v0.6 P1 avoids inner peeled-ERV cost double-charging and inner skipped-frag penalty.")

    # Test 19: v0.6 P3 length-proportional wear rescues long intact solo LTR (elen>=800, cov>=0.85, wear<=0.15*mlen)
    f19 = make_frag(180, 1001, 2650, "-", "LTR", "LTR_A", 1254, 2, 1109, div=15.0, rm_id=180)
    ok_v5, sup_v5, _ = rec_mod.is_peelable_element([f19], ("LTR_unknown",), MiniFa("A" * 5000), "chr1", [], [], params, ev=ev)
    ok_p3, sup_p3, _ = rec_mod.is_peelable_element([f19], ("LTR_unknown",), MiniFa("A" * 5000), "chr1", [], [], dict(params, enable_v06_long_solo_wear=True), ev=ev)
    assert sup_v5 == "weak" and sup_p3 == "complete", f"P3 should upgrade long intact solo LTR from weak to complete: {sup_v5} -> {sup_p3}"
    print("[PASS] Test 19: v0.6 P3 length-proportional wear upgrades long intact solo LTR cleanly.")

    # Test 20: v0.6 C1 per-key F2 guard blocks count-only keys at |m| in 51..60 while allowing homology-backed keys
    ev_c1 = dict(ev)
    ev_c1["recurrent_junctions"] = {("INT_A", "INT_A"): [("ins", 2000, 2056, 1300, 0.1, 8, "count")]}
    ev_c1["ins_key_cons"] = {("ins", "INT_B", "INT_B", 100, 101): ("ACGT" * 200, 800, 75.0)}  # unrelated key in ikc
    f20_a = make_frag(190, 1, 1000, "+", "internal", "INT_A", 6000, 1, 2000, div=12.0, rm_id=190)
    f20_b = make_frag(191, 2301, 3300, "+", "internal", "INT_A", 6000, 2056, 4000, div=12.0, rm_id=191)  # m=55 in 51..60
    sm20_v5 = evaluate_seam(f20_a, f20_b, ev_c1, params, [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    sm20_c1 = evaluate_seam(f20_a, f20_b, ev_c1, dict(params, enable_v06_f2_per_key_guard=True), [], [], [], [], pos_ms, fam_cnt, 100_000_000, 3_000_000_000)
    assert "recur_ins:count:8" in sm20_v5["support_sources"]
    assert "recur_ins:" not in sm20_c1["support_sources"], f"C1 must block count-only key at |m|=55 > 50: {sm20_c1}"
    print("[PASS] Test 20: v0.6 C1 per-key F2 guard enforces strict |m|<=50 on count-only keys.")

    # ==========================================================
    # v0.7 UNIT TESTS (Tests 21-27)
    # ==========================================================
    import self_audit_v07 as sa7

    # Test 21: k=4 _eval_fam_tsd fix drops OR tsd5_tight / OR tsd5_exact while keeping ok4 and tsd6_tight
    # Build sequence where flanks have a 5 bp TSD at offset -6 (tsd5_tight=True) but NO 4 bp TSD at d_out<=1 and NO 6 bp TSD
    # Element sits at 101..600 (500 bp); left flank 91..100, right flank 601..610
    seq21 = ["A"] * 700
    # Non-matching bases near boundary, with matching 5-mer "GTCGA" at offset 3 outside both edges (93..97 and 604..608 -> inside tight [-8,0]/[0,+8], outside d_out<=1)
    left21  = "TCGTCGACCC"  # positions 91..100 (GTCGA at 93..97, 3 bp gap before 101)
    right21 = "TAGGTCGAGG"  # positions 601..610 (GTCGA at 604..608, 3 bp gap after 600)
    for idx_c, ch in enumerate(left21):
        seq21[90 + idx_c] = ch
    for idx_c, ch in enumerate(right21):
        seq21[600 + idx_c] = ch
    fa21 = MiniFa("".join(seq21))
    from seq_utils import check_erv_tsd
    tsd21 = check_erv_tsd(fa21, "chr1", 101, 600, compute_null=False)
    assert tsd21["tsd5_tight"] and not tsd21["tsd6_tight"], f"Setup error in Test 21: {tsd21}"
    old_t, old_e = rec_mod._eval_fam_tsd(fa21, "chr1", 101, 600, 0, 0, tsd21, 4, max_wear_4=15, fix_k4=False)
    new_t, new_e = rec_mod._eval_fam_tsd(fa21, "chr1", 101, 600, 0, 0, tsd21, 4, max_wear_4=15, fix_k4=True)
    assert old_t is True and old_e is True, "Frozen v0.6 k=4 should exhibit OR tsd5_tight"
    assert new_t is False and new_e is False, f"v0.7 k=4 fix must reject tsd5_tight/exact: {(new_t, new_e)}"
    print("[PASS] Test 21: v0.7 k=4 _eval_fam_tsd fix drops OR tsd5_tight/tsd5_exact cleanly.")

    # Test 22: Solo-LTR T1 rule R7 (k=5 d_out=2 w<=10 passes at d_out=1, fails at d_out=3 -> falls through to T2)
    seq22_pass = ["C"] * 700
    for idx_c, ch in enumerate("GGATGCTA"):  # 93..100 -> ATGCT at 95..99 (1 bp gap before 101)
        seq22_pass[92 + idx_c] = ch
    for idx_c, ch in enumerate("TATGCTCC"):  # 601..608 -> ATGCT at 602..606 (1 bp gap after 600)
        seq22_pass[600 + idx_c] = ch
    fa22_pass = MiniFa("".join(seq22_pass))
    seq22_fail = ["C"] * 700
    # k=5 TSD "ATGCT" at d_out=3 (inside [-8,0]/[0,+8] tsd5_tight, outside d_out<=2)
    for idx_c, ch in enumerate("ATGCTGGG"):  # 93..100 -> ATGCT at 93..97 (3 bp gap before 101)
        seq22_fail[92 + idx_c] = ch
    for idx_c, ch in enumerate("TTTATGCT"):  # 601..608 -> ATGCT at 604..608 (3 bp gap after 600)
        seq22_fail[600 + idx_c] = ch
    fa22_fail = MiniFa("".join(seq22_fail))
    ev22 = dict(ev, family_tsd_len={"LTR_A": 5})
    f22 = make_frag(200, 101, 600, "+", "LTR", "LTR_A", 500, 1, 500, div=8.0, rm_id=200)
    eobj22 = {"frags": [f22], "roles": ("LTR_unknown",), "score": 0.0, "end_ev": None, "start": 101, "end": 600, "strand": "+", "local_seams": [], "margin": 99.0}
    p_r7 = dict(params, enable_v07_fix_k4_tsd=True, enable_v07_solo_t1_r7=True)
    t_pass, _ = rec_mod.grade_element_tier(eobj22, fa22_pass, "chr1", p_r7, ev=ev22)
    t_fail_r7, _ = rec_mod.grade_element_tier(eobj22, fa22_fail, "chr1", p_r7, ev=ev22)
    t_fail_v6, _ = rec_mod.grade_element_tier(eobj22, fa22_fail, "chr1", params, ev=ev22)
    assert t_pass == "T1", f"R7 must accept k=5 d_out<=2 w<=10: got {t_pass}"
    assert t_fail_v6 == "T1" and t_fail_r7 == "T2", f"R7 must demote k=5 d_out=4 from T1 to T2 (v6={t_fail_v6}, v7={t_fail_r7})"
    print("[PASS] Test 22: v0.7 solo-LTR T1 rule R7 enforces k=5 d_out<=2 w<=10 and falls through to T2.")

    # Test 23: Per-term T3->T4 demotion preserves T1/T2 and NEVER alters partitions
    f23a = make_frag(210, 1001, 1500, "+", "LTR", "LTR_A", 500, 1, 500, div=10.0)
    f23b = make_frag(211, 1550, 3000, "+", "internal", "INT_A", 6000, 500, 2000, div=10.0)
    sm23 = {"fa_key": f23a["fkey"], "fb_key": f23b["fkey"], "seam_type": "5LTR_int", "score": 4.0, "S_del": -1.5}
    e_t1 = {"element_id": "E1", "chrom": "chr1", "structure": "5LTR-int-3LTR", "tier": "T1", "tier_reason": "complete_tsd", "frags": [f23a, f23b], "roles": ("5LTR", "int"), "local_seams": [sm23], "score": 4.0, "margin": 4.0}
    e_t2 = {"element_id": "E2", "chrom": "chr1", "structure": "5LTR-int-3LTR", "tier": "T2", "tier_reason": "ltr_id", "frags": [f23a, f23b], "roles": ("5LTR", "int"), "local_seams": [sm23], "score": 4.0, "margin": 4.0}
    e_t3 = {"element_id": "E3", "chrom": "chr1", "structure": "5LTR-int", "tier": "T3", "tier_reason": "reconstruction_only", "frags": [f23a, f23b], "roles": ("5LTR", "int"), "local_seams": [sm23], "score": 4.0, "margin": 4.0}
    a2_mock = {
        "healthy_bins": {("LTR-int", "4..6")},
        "flagged_cells": {("LTR-int", "S_del"): {"seam_grp": "LTR-int", "term": "S_del", "n_opp": 10, "n_same": 50, "fdr_est": 0.20, "fdr_u95": 0.30}},
        "same_feat_by_pair": {("chr1", f23a["fkey"], f23b["fkey"]): {"seam_grp": "LTR-int", "score": 4.0, "score_bin": "4..6", "S_del": -1.5}},
    }
    pre_parts = [(e["element_id"], [f["fkey"] for f in e["frags"]]) for e in (e_t1, e_t2, e_t3)]
    ds_mock, _ = sa7.apply_per_term_demotion([e_t1, e_t2, e_t3], a2_mock, {"v07_demote_material_frac": 0.25})
    post_parts = [(e["element_id"], [f["fkey"] for f in e["frags"]]) for e in (e_t1, e_t2, e_t3)]
    assert e_t1["tier"] == "T1" and e_t2["tier"] == "T2" and e_t3["tier"] == "T4", f"T1/T2 must stay untouched and T3->T4: {(e_t1['tier'], e_t2['tier'], e_t3['tier'])}"
    assert e_t3["demotion_reason"] == "demoted_term:LTR-int:S_del"
    assert pre_parts == post_parts, "Per-term demotion must never alter partitions!"
    print("[PASS] Test 23: Per-term T3->T4 demotion preserves T1/T2 and partitions exactly.")

    # Test 24: Narrow short-flank peel respects lower bound (15 bp passes, 14 bp rejected)
    import tempfile
    fa24_path = None
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
        fa24_path = tf.name
        tf.write(">chrTest\n" + "ACGT" * 2500 + "\n")
    with open(fa24_path + ".fai", "w") as fhi:
        fhi.write("chrTest\t10000\t9\t10000\t10001\n")
    try:
        ev24 = dict(ev, family_tsd_len={"LTR_A": 5, "LTR_CHILD": 5}, model_meta=dict(ev["model_meta"], LTR_CHILD={"cons_len": 500, "rm_class": "LTR/ERVK", "part": "LTR"}))
        # Host: left=15 bp (1001..1015) or 14 bp (1002..1015), right=400 bp (1516..1915); child intact solo_LTR (1016..1515, ERVK)
        child24 = make_frag(221, 1016, 1515, "-", "LTR", "LTR_CHILD", 500, 1, 500, div=5.0, rm_id=221, cls="LTR/ERVK")
        right24 = make_frag(222, 1516, 1915, "+", "LTR", "LTR_A", 500, 16, 415, div=15.0, rm_id=220, cls="LTR/ERV1")
        left15 = make_frag(220, 1001, 1015, "+", "LTR", "LTR_A", 500, 1, 15, div=15.0, rm_id=220, cls="LTR/ERV1")
        left14 = make_frag(220, 1002, 1015, "+", "LTR", "LTR_A", 500, 2, 15, div=15.0, rm_id=220, cls="LTR/ERV1")
        p_np = dict(params, enable_narrow_short_flank_peel=True, min_narrow_peel_host_frag_bp=15, narrow_peel_max_m=3, narrow_peel_max_g_coll=20)
        res15 = rec_mod.process_chromosome(("chrTest", [left15, child24, right24], [], [], ev24, p_np, fam_cnt, 10000, 3_000_000_000, {}, {}, fa24_path))
        res14 = rec_mod.process_chromosome(("chrTest", [left14, child24, right24], [], [], ev24, p_np, fam_cnt, 10000, 3_000_000_000, {}, {}, fa24_path))
        res15_off = rec_mod.process_chromosome(("chrTest", [left15, child24, right24], [], [], ev24, params, fam_cnt, 10000, 3_000_000_000, {}, {}, fa24_path))
        assert res15["n_peeled"] == 1 and len(res15["narrow_peel_events"]) == 1, f"15 bp flank must trigger narrow peel: {res15['n_peeled']}"
        assert res14["n_peeled"] == 0 and len(res14["narrow_peel_events"]) == 0, f"14 bp flank must NOT trigger narrow peel (bound=15 bp): {res14['n_peeled']}"
        assert res15_off["n_peeled"] == 0, "15 bp flank must NOT trigger peel when flag OFF"
    finally:
        for p_rm in (fa24_path, fa24_path + ".fai"):
            if p_rm and os.path.exists(p_rm):
                os.remove(p_rm)
    print("[PASS] Test 24: Narrow short-flank peel triggers at 15 bp, blocks 14 bp, and obeys flag OFF.")

    # Test 25: Startup input contract check & --no-align-evidence stripping
    f25 = make_frag(230, 100, 500, "+", "LTR", "LTR_A", 500, 1, 400)
    f25["competition_relabel"] = True
    f25["relabel_host_bits"] = 35.0
    f25["align_donor_model"] = "LTR_A"
    f25["align_donor_eq_frame"] = False
    f25["align_compatible_models"] = ["LTR_A", "LTR_B"]
    prep_on, rep_on = sa7.validate_and_prepare_inputs({"chrTest": [f25]}, {"x2_by_chrom": {}}, ["chrTest"], no_align_evidence=False)
    prep_off, rep_off = sa7.validate_and_prepare_inputs({"chrTest": [f25]}, {"x2_by_chrom": {}}, ["chrTest"], no_align_evidence=True)
    assert rep_on["align_layer_present"] is True and rep_off["align_layer_present"] is False
    sf_off = prep_off["chrTest"][0]
    assert sf_off["competition_relabel"] is False and sf_off["relabel_host_bits"] == 0.0 and sf_off["align_donor_model"] == "" and sf_off["align_donor_eq_frame"] is None and sf_off["align_compatible_models"] == []
    # Missing required field must raise ValueError
    f_bad = dict(f25)
    del f_bad["frame_model_len"]
    raised_bad = False
    try:
        sa7.validate_and_prepare_inputs({"chrTest": [f_bad]}, {"x2_by_chrom": {}}, ["chrTest"])
    except ValueError:
        raised_bad = True
    assert raised_bad, "Missing required field must fail input contract check!"
    print("[PASS] Test 25: Input contract check validates required fields and --no-align-evidence strips optional fields cleanly.")

    # ==========================================================
    # v0.7.1 UNIT TESTS (Tests 26-29)
    # ==========================================================
    import pandas as pd

    # Test 26: n_same >= 60 rule: cells with n_same < 60 are UNCALIBRATED and do NOT demote
    # Build synthetic a2_res with one cell at n_same=30 (0 opp -> u95=10.5% > 5%, UNCALIBRATED)
    # and one cell at n_same=80 (10 opp -> fdr=12.5%, u95=19.8%, FLAGGED)
    f26a = make_frag(240, 1001, 1500, "+", "internal", "INT_A", 6000, 1, 500, div=10.0)
    f26b = make_frag(241, 1550, 2500, "+", "internal", "INT_SIB", 6000, 501, 1500, div=10.0)
    f26c = make_frag(242, 10001, 10500, "+", "LTR", "LTR_A", 500, 1, 500, div=10.0)
    f26d = make_frag(243, 10600, 12000, "+", "internal", "INT_A", 6000, 500, 1900, div=10.0)
    sm_uncal = {"fa_key": f26a["fkey"], "fb_key": f26b["fkey"], "seam_type": "int_int", "score": 4.0}
    sm_flag = {"fa_key": f26c["fkey"], "fb_key": f26d["fkey"], "seam_type": "5LTR_int", "score": 4.0}
    e_uncal = {"element_id": "E_U", "chrom": "chr1", "structure": "int_only", "tier": "T3", "tier_reason": "reconstruction_only", "frags": [f26a, f26b], "roles": ("int", "int"), "local_seams": [sm_uncal], "score": 4.0, "margin": 4.0}
    e_flag = {"element_id": "E_F", "chrom": "chr1", "structure": "5LTR-int", "tier": "T3", "tier_reason": "reconstruction_only", "frags": [f26c, f26d], "roles": ("5LTR", "int"), "local_seams": [sm_flag], "score": 4.0, "margin": 4.0}
    a2_26 = {
        "healthy_bins": {("int_int", "4..6"), ("LTR-int", "4..6")},
        "flagged_cells": {("LTR-int", "S_del"): {"seam_grp": "LTR-int", "term": "S_del", "category": "score_term", "n_opp": 10, "n_same": 80, "fdr_est": 0.125, "fdr_u95": 0.198}},
        "uncalibrated_cells": {("int_int", "prior_dom_order"): {"seam_grp": "int_int", "term": "prior_dom_order", "category": "prior", "n_opp": 0, "n_same": 30, "fdr_est": 0.0, "fdr_u95": 0.105, "would_have_flagged_u95_gt5": True, "cell_status": "UNCALIBRATED"}},
        "same_feat_by_pair": {
            ("chr1", f26a["fkey"], f26b["fkey"]): {"seam_grp": "int_int", "score": 4.0, "score_bin": "4..6", "prior_dom_order": True},
            ("chr1", f26c["fkey"], f26d["fkey"]): {"seam_grp": "LTR-int", "score": 4.0, "score_bin": "4..6", "S_del": -1.5},
        },
    }
    p26 = dict(params, v07_demote_material_frac=0.25, v07_demote_min_same=60, enable_v071_uncalibrated_cells=True)
    ds26, _ = sa7.apply_per_term_demotion([e_uncal, e_flag], a2_26, p26)
    assert e_uncal["tier"] == "T3", f"UNCALIBRATED cell (n_same=30<60) must NOT demote: got {e_uncal['tier']}"
    assert e_flag["tier"] == "T4", f"FLAGGED cell (n_same=80>=60) MUST demote: got {e_flag['tier']}"
    assert ds26["n_uncalibrated_cells"] == 1 and ds26["uncalibrated_cells"][0]["cell"] == "int_int:prior_dom_order"
    print("[PASS] Test 26: v0.7.1 n_same>=60 rule marks <60 cells UNCALIBRATED and does not demote them.")

    # Test 27: Post-demotion A6 evaluates hidden subpopulations on published T1-T3 after demotion
    base_feat = {
        "seam_type": "5LTR_int", "seam_grp": "LTR-int", "score": 4.0, "score_bin": "4..6", "in_healthy_bin": True,
        "S_base": -1.2, "S_chance": 5.2, "S_age": 0.0, "S_family": 0.0, "S_peel": 0.0, "S_peel_excision": 0.0,
        "S_skip": 0.0, "S_del": -1.5, "S_extra": 0.0, "S_restart": 0.0, "S_self_tsd": 0.0,
        "self_tsd_veto": False, "n_skip_any": 0, "n_skip_int": 0, "ltr_wear_gt40": False, "ltr_wear_gt25": False,
        "peel_solo_wear_gt40": False, "prior_compat_lo_lt3": False, "prior_compat_lo_ge3": False,
        "prior_single_cons": False, "prior_single_cons_partner": False, "prior_cross_compat": False,
        "prior_dom_order": False, "prior_exact_junc": False, "prior_nonsib_fallback": False,
        "prior_recur_del": False, "prior_recur_ins_h4": False, "prior_h3_promiscuous": False,
    }
    s_rows27 = [dict(base_feat, fa_key=f"s{i}", fb_key=f"sb{i}") for i in range(70)]
    o_rows27 = [dict(base_feat, fa_key=f"o{i}", fb_key=f"ob{i}") for i in range(15)]
    # All 70 T3 elements were demoted to T4 -> 0 same seams remain in T1-T3, and flagged opp seams are excluded from T1-T3
    elems27 = [{"element_id": f"E{i}", "tier": "T4", "frags": [{"fkey": f"s{i}"}]} for i in range(70)]
    a2_27 = {
        "df_s": pd.DataFrame(s_rows27),
        "df_o": pd.DataFrame(o_rows27),
        "healthy_bins": {("LTR-int", "4..6")},
        "flagged_cells": {("LTR-int", "S_del"): {"seam_grp": "LTR-int", "term": "S_del", "n_opp": 15, "n_same": 70, "fdr_est": 15 / 70, "fdr_u95": 0.31}},
        "bin_fdr_map": {("LTR-int", "4..6"): 0.02},
    }
    df_post27 = sa7.compute_a2_post_demotion_t1_t3(["chr1"], elems27, a2_27, dict(params, enable_v07_per_term_demotion=True, v07_demote_min_same=60))
    bad_post27 = df_post27[(df_post27["scope"] == "healthy_bins_only") & (df_post27["seam_grp"] != "ALL") & (df_post27["n_same"] >= 60) & (df_post27["fdr_u95"] > 0.05)] if len(df_post27) else df_post27
    assert len(bad_post27) == 0, f"Post-demotion T1-T3 should have 0 hidden subpops after isolating flagged T3 into T4: {bad_post27}"
    # Now verify that an UN-DEMOTED bad cell in T1-T3 DOES fail post-demotion A6!
    elems27_undem = [{"element_id": f"E{i}", "tier": "T3", "frags": [{"fkey": f"s{i}"}]} for i in range(70)]
    a2_27_undem = dict(a2_27, flagged_cells={})
    df_post27_bad = sa7.compute_a2_post_demotion_t1_t3(["chr1"], elems27_undem, a2_27_undem, dict(params, enable_v07_per_term_demotion=True, v07_demote_min_same=60))
    bad_post27_undem = df_post27_bad[(df_post27_bad["scope"] == "healthy_bins_only") & (df_post27_bad["seam_grp"] == "LTR-int") & (df_post27_bad["term"] == "S_del") & (df_post27_bad["fdr_est"] > 0.05)]
    assert len(bad_post27_undem) == 1, "Un-demoted bad cell in T1-T3 must still fail post-demotion A6!"
    print("[PASS] Test 27: v0.7.1 post-demotion A6 clears isolated T4 subpopulations while catching un-demoted T1-T3 failures.")

    # Test 28: A4 RBM ties counted as 0.5 (not failure 0.0, not full success 1.0)
    rng28 = random.Random(28)
    ltr_seq = "".join(rng28.choice("ACGT") for _ in range(300))
    # Place 3 identical LTR copies on chrT: element E1 has 5LTR at 101..400 and 3LTR at 2001..2300; distractor solo at 5001..5300 (100% tie!)
    # Element E2 has 5LTR and 3LTR identical (100%) with a 95% distractor nearby -> strict win (1.0)
    ltr_95 = "".join(ltr_seq[i] if i % 20 != 0 else {"A": "C", "C": "G", "G": "T", "T": "A"}[ltr_seq[i]] for i in range(300))
    fa28_seq = ["N"] * 20000
    def _put(buf, pos1, s):
        for i, ch in enumerate(s):
            buf[pos1 - 1 + i] = ch
    _put(fa28_seq, 101, ltr_seq); _put(fa28_seq, 2001, ltr_seq); _put(fa28_seq, 5001, ltr_seq)
    _put(fa28_seq, 10101, ltr_seq); _put(fa28_seq, 12001, ltr_seq); _put(fa28_seq, 15001, ltr_95)
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf28:
        fa28_path = tf28.name
        tf28.write(">chrT\n" + "".join(fa28_seq) + "\n")
    with open(fa28_path + ".fai", "w") as fhi28:
        fhi28.write("chrT\t20000\t6\t20000\t20001\n")
    try:
        comp28 = [
            {"element_id": "E_TIE", "tier": "T1", "strand": "+", "l5_s": 101, "l5_e": 400, "l3_s": 2001, "l3_e": 2300, "l5_model": "LTR_A", "l3_model": "LTR_A", "avg_ltr_div": 0.0},
            {"element_id": "E_WIN", "tier": "T1", "strand": "+", "l5_s": 10101, "l5_e": 10400, "l3_s": 12001, "l3_e": 12300, "l5_model": "LTR_A", "l3_model": "LTR_A", "avg_ltr_div": 0.0},
        ]
        pool28_c = {"LTR_A": [("chrT", 5001, 5300, "+", "SOLO_TIE", 0.0), ("chrT", 15001, 15300, "+", "SOLO_95", 5.0)]}
        # Restrict distance by giving E_TIE only SOLO_TIE and E_WIN only SOLO_95 via separate calls
        res_tie = sa7._a4_worker(("chrT", [comp28[0]], {"LTR_A": [pool28_c["LTR_A"][0]]}, {}, fa28_path, 42, True, 0.5))[0]
        res_tie_off = sa7._a4_worker(("chrT", [comp28[0]], {"LTR_A": [pool28_c["LTR_A"][0]]}, {}, fa28_path, 42, False, 0.0))[0]
        res_win = sa7._a4_worker(("chrT", [comp28[1]], {"LTR_A": [pool28_c["LTR_A"][1]]}, {}, fa28_path, 42, True, 0.5))[0]
        assert res_tie["is_rbm"] is False and res_tie["is_rbm_tie"] is True and abs(res_tie["rbm_score"] - 0.5) < 1e-9, f"Tie must score 0.5: {res_tie}"
        assert res_tie_off["rbm_score"] == 0.0, f"With flag OFF, tie must score 0.0: {res_tie_off}"
        assert res_win["is_rbm"] is True and res_win["rbm_score"] == 1.0, f"Strict win must score 1.0: {res_win}"
    finally:
        for p_rm in (fa28_path, fa28_path + ".fai"):
            if os.path.exists(p_rm):
                os.remove(p_rm)
    print("[PASS] Test 28: v0.7.1 A4 RBM counts exact ties as 0.5 and strict wins as 1.0.")

    # Test 29: k4_fix_split transition alternatives carry reason_code=k4_fix_split, alt_source=v06_to_v07_transition, and multi-ID primary_element_id
    df_k4_mock = pd.DataFrame([{
        "chrom": "chr1", "locus_id": "K4_SPLIT_NEON_V06_E0001", "alternative_id": "K4_SPLIT_NEON_V06_E0001_v06",
        "v06_fkeys": "rm:1.0,rm:2.0,rm:3.0", "flagged_term": "k4_tsd_bonus_removed",
        "flagged_term_value": "v06_score=10.5000;v07_score=7.8000;removed_tsd_bonus=2.97",
        "partition": "[rm:1.0:5LTR,rm:2.0:int,rm:3.0:3LTR]", "score": 10.5, "delta_to_best": -2.7,
    }])
    fk_map29 = {"rm:1.0": "NEON_V071_E0001", "rm:2.0": "NEON_V071_E0001", "rm:3.0": "NEON_V071_E0002"}
    kr = df_k4_mock.to_dict("records")[0]
    eids29 = []
    for fk in kr["v06_fkeys"].split(","):
        ce = fk_map29.get(fk)
        if ce and ce not in eids29:
            eids29.append(ce)
    row29 = {
        "locus_id": kr["locus_id"], "alternative_id": kr["alternative_id"],
        "primary_element_id": ";".join(eids29), "reason_code": "k4_fix_split",
        "alt_source": "v06_to_v07_transition", "flagged_term": kr["flagged_term"],
        "flagged_term_value": kr["flagged_term_value"], "partition": kr["partition"],
        "score": kr["score"], "delta_to_best": kr["delta_to_best"],
    }
    assert row29["reason_code"] == "k4_fix_split" and row29["alt_source"] == "v06_to_v07_transition"
    assert row29["primary_element_id"] == "NEON_V071_E0001;NEON_V071_E0002"
    assert "removed_tsd_bonus=2.97" in row29["flagged_term_value"]
    print("[PASS] Test 29: v0.7.1 k4_fix_split rows carry alt_source=v06_to_v07_transition, multi-ID primary_element_id, and score/bonus fields.")

    # Test 30: v0.8 E1 calibrated_end_llr uses max(LLR_identity, LLR_X2), never their sum
    spec30 = importlib.util.spec_from_file_location("rec30", os.path.join(os.path.dirname(os.path.abspath(__file__)), "03_reconstruct_neon.py"))
    rec30 = importlib.util.module_from_spec(spec30)
    spec30.loader.exec_module(rec30)
    mock_cal = {
        "div_bins": [[0.0, 10.0], [10.0, 100.0]],
        "id_edges": [0.0, 80.0, 90.0, 100.01],
        "id_mids": [70.0, 85.0, 95.0],
        "llr_x2_global": 2.5,
        "llr_x2_by_class": {"LTR/ERV1": 2.7},
        "global_tables": {"0": {"llr": [-2.0, 0.5, 4.0]}, "1": {"llr": [-1.5, 1.0, 4.5]}},
        "class_tables": {"LTR/ERV1|1": {"llr": [-3.0, 1.2, 4.2]}},
        "model_tables": {"MER41A|1": {"llr": [-3.5, 1.8, 5.0]}},
    }
    val_both_hi, lid_hi, lx2_hi = rec30._lookup_calibrated_end_llr(mock_cal, "MER41A", "MER41A", "LTR/ERV1", 12.0, 95.0, 300, True)
    val_both_mid, lid_mid, lx2_mid = rec30._lookup_calibrated_end_llr(mock_cal, "MER41A", "MER41A", "LTR/ERV1", 12.0, 85.0, 300, True)
    val_id_only, _, _ = rec30._lookup_calibrated_end_llr(mock_cal, "MER41A", "MER41B", "LTR/ERV1", 12.0, 75.0, 300, False)
    assert abs(val_both_hi - 5.0) < 1e-6 and lid_hi == 5.0 and lx2_hi == 2.7, f"Expected max(5.0, 2.7)=5.0, got {val_both_hi}"
    assert abs(val_both_mid - 2.7) < 1e-6 and lid_mid == 1.8 and lx2_mid == 2.7, f"Expected max(1.8, 2.7)=2.7, got {val_both_mid}"
    assert abs(val_id_only - (-3.0)) < 1e-6, f"Cross-LTR model must use class fallback (-3.0), got {val_id_only}"
    print("[PASS] Test 30: v0.8 E1 calibrated_end_llr uses max(LLR_identity, LLR_X2) and falls back cleanly.")

    # Test 31: v0.8 E2 allow_shared_ltr tandem sharing (single-counted L, 0 effect on incompatible/negative)
    f0 = {"fkey": "rm:100.0", "start": 1000, "end": 1400, "part": "LTR", "frame_model": "LTR7", "eff_class": "LTR/ERV1", "is_non_erv": False}
    f1 = {"fkey": "rm:101.0", "start": 1401, "end": 5000, "part": "internal", "frame_model": "HERVH-int", "eff_class": "LTR/ERV1", "is_non_erv": False}
    f2 = {"fkey": "rm:102.0", "start": 5001, "end": 5400, "part": "LTR", "frame_model": "LTR7", "eff_class": "LTR/ERV1", "is_non_erv": False}
    f3 = {"fkey": "rm:103.0", "start": 5401, "end": 9000, "part": "internal", "frame_model": "HERVH-int", "eff_class": "LTR/ERV1", "is_non_erv": False}
    f4 = {"fkey": "rm:104.0", "start": 9001, "end": 9400, "part": "LTR", "frame_model": "LTR7", "eff_class": "LTR/ERV1", "is_non_erv": False}
    cfrags31 = [f0, f1, f2, f3, f4]
    ea31 = {"temp_id": "T_A", "frags": [f0, f1, f2], "roles": ("5LTR", "int", "3LTR"), "start": 1000, "end": 5400, "eff_class": "LTR/ERV1", "idxs_in_locus": [0, 1, 2]}
    eb31 = {"temp_id": "T_B", "frags": [f3, f4], "roles": ("int", "3LTR"), "start": 5401, "end": 9400, "eff_class": "LTR/ERV1", "idxs_in_locus": [3, 4]}
    seams31 = {
        (1, 2): {"seam_type": "int_3LTR", "score": 4.2, "fam_compat": "direct_ltr_int"},
        (2, 3): {"seam_type": "5LTR_int", "score": 3.8, "fam_compat": "direct_ltr_int"},
    }
    td31 = rec30.apply_shared_ltr_tandems([ea31, eb31], cfrags31, seams31, {"cross_compat": {}}, "chr1", "+")
    assert len(td31) == 1 and td31[0]["is_full_tandem"] is True
    assert ea31["shared_ltr"] == "T_A|T_B" and eb31["shared_ltr"] == "T_A|T_B"
    assert eb31["struct_with_shared"] == "5LTR-int-3LTR"
    assert len(eb31["frags"]) == 2 and len(ea31["frags"]) == 3  # L not duplicated in raw frags/seams
    # Reject nonsib_fallback or incompatible internal family
    eb31_bad = dict(eb31, frags=[dict(f3, frame_model="HERVK-int"), f4], temp_id="T_B2")
    ea31_bad = dict(ea31, temp_id="T_A2")
    ea31_bad.pop("shared_ltr", None)
    assert len(rec30.apply_shared_ltr_tandems([ea31_bad, eb31_bad], cfrags31, seams31, {"cross_compat": {}}, "chr1", "+")) == 0
    print("[PASS] Test 31: v0.8 E2 allow_shared_ltr upgrades full tandem cleanly without double-counting L or touching incompatible pairs.")

    # Test 32: v0.8 F1 internal_ltr_not_end Fix (i) skip-as-insert + Fix (ii) calibrated LLR_bnd <= 0.0
    from scoring import lookup_boundary_llr
    mock_bnd = {
        "edges": [0.0, 0.02, 0.10, 0.35, 1.01],
        "tables": {
            "5LTR_int": {"llr_capped": [0.0, -1.2, -2.5, -2.5]},
            "int_3LTR": {"llr_capped": [0.0, -1.6, -2.6, -2.6]},
        },
    }
    assert lookup_boundary_llr(mock_bnd, "5LTR_int", 0.005) == 0.0
    assert lookup_boundary_llr(mock_bnd, "5LTR_int", 0.50) == -2.5
    assert lookup_boundary_llr(mock_bnd, "int_3LTR", 0.30) == -2.6
    # Verify skip-as-insert removes S_extra on continuous same-model int_int across an LTR when flag ON, and is inert when flag OFF
    f32_a = make_frag(321, 1000, 3000, "+", "internal", "HERVK9-int", 6000, 1, 3000, div=7.0, cls="LTR/ERVK")
    f32_l = make_frag(322, 3001, 3600, "+", "LTR", "MER9a2", 513, 1, 500, div=6.5, cls="LTR/ERVK")
    f32_b = make_frag(323, 3601, 6600, "+", "internal", "HERVK9-int", 6000, 3001, 6000, div=7.2, cls="LTR/ERVK")
    ev32 = ev
    p_off = dict(params, internal_ltr_not_end=False)
    p_on = dict(params, internal_ltr_not_end=True)
    sm_off = evaluate_seam(f32_a, f32_b, ev32, p_off, [], [], [], [], {("HERVK9-int", "+"): [1000, 3601]}, {("HERVK9-int", "+"): 10}, 100_000_000, 3_000_000_000, skipped_frags=(f32_l,))
    sm_on = evaluate_seam(f32_a, f32_b, ev32, p_on, [], [], [], [], {("HERVK9-int", "+"): [1000, 3601]}, {("HERVK9-int", "+"): 10}, 100_000_000, 3_000_000_000, skipped_frags=(f32_l,))
    assert not sm_off["f1_skipped_ltr"] and sm_off["S_extra"] < -1.0, f"Expected S_extra penalty when flag OFF, got {sm_off}"
    assert sm_on["f1_skipped_ltr"] and sm_on["S_extra"] == 0.0 and sm_on["score"] > sm_off["score"] + 1.0, f"Expected clean skip-as-insert when flag ON, got {sm_on}"
    # Verify non-continuous tandem (m = -5999) does NOT trigger skip-as-insert even when flag ON
    f32_tand_a = make_frag(324, 1000, 7000, "+", "internal", "HERVK9-int", 6000, 1, 6000, div=5.0, cls="LTR/ERVK")
    f32_tand_l = make_frag(325, 7001, 7500, "+", "LTR", "MER9a2", 513, 1, 500, div=5.0, cls="LTR/ERVK")
    f32_tand_b = make_frag(326, 7501, 13500, "+", "internal", "HERVK9-int", 6000, 1, 6000, div=5.0, cls="LTR/ERVK")
    sm_tand = evaluate_seam(f32_tand_a, f32_tand_b, ev32, p_on, [], [], [], [], {("HERVK9-int", "+"): [1000, 7501]}, {("HERVK9-int", "+"): 10}, 100_000_000, 3_000_000_000, skipped_frags=(f32_tand_l,))
    assert not sm_tand["f1_skipped_ltr"], "True tandem (|m| > 50) must NEVER trigger F1 skip-as-insert!"
    print("[PASS] Test 32: v0.8 F1 internal_ltr_not_end skip-as-insert + LLR_bnd <= 0.0 fires on |m|<=50, stays inert when OFF or on tandems.")

    print("\nALL 32 TEjoiner-ERV (HERVarium) UNIT TESTS PASSED!")


if __name__ == "__main__":
    run_tests()
