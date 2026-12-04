#!/usr/bin/env python3
"""
v0.5.1 H4 (+H4b stats): Cross-model homology-established recurrent unannotated insertions
relative to consensus, folded into the unified `recurrent_junctions` prior as kind='cross_ins'.

- Candidates: cross-model internal pairs (ma != mb, same strand, same class), post-peel
  unannotated insertion 300..5000 bp, no intervening same-strand ERV fragment of ma or mb.
- Frame model: indexes each piece under BOTH its RepeatMasker label AND its realigned frame
  model (consensus it aligns onto via SingleConsensusAligner against its immediate neighbour).
- Homology & 3-tier independence: exact same blastn 2.16.0+, cov>=0.80 of shorter, calibrated
  id_thresh on Nulls (a)+(b) <= 1.0%, and 3-tier segdup filter (i) diff chrom / >=1 Mb,
  (ii) repeat-masked +-2 kb flanks (-strand both), (iii) ERV body <= JC_exp + body_tol.
- Nulls: (a) unrelated positions, (b) matched random genomic segments, (c) opposite strand,
  (e) swapped-partner null across distinct keys of the same class.
- H4b stats: records (med_zdiv, spread_z, med_m, spread_m) from supporting loci for optional
  key-recentring behind `disable_h4b_key_recentring`.
- Diagnostic side output: consensus FASTA + longest sense-strand ORF per key (never used for scoring).
"""

import argparse
import bisect
import collections
import json
import math
import os
import pickle
import random
import sys
import tempfile
import time
import numpy as np

V05_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(V05_DIR, "scripts"))
from seq_utils import IndexedFasta, SingleConsensusAligner, revcomp
from scoring import div_zscore
from learn_h2b_homology import (
    H2B_COV_MIN, H2B_FLANK_BP, H2B_MIN_LOCI,
    _exp_indep_body_id, _merge_ivs, _extract_unannotated_gap_seq,
    _extract_masked_flanks, _extract_body_seq,
    run_blastn_pairs, parse_blastn_best_pair_cov_id, build_majority_consensus,
)


def longest_sense_orf(seq):
    """Return (max_atg_orf_nt, max_stop2stop_nt) across all 3 forward reading frames (diagnostic only)."""
    s = seq.upper()
    n = len(s)
    stops = {"TAA", "TAG", "TGA"}
    best_atg = 0
    best_s2s = 0
    for fr in range(3):
        last_stop = fr
        cur_atg = None
        for p in range(fr, n - 2, 3):
            cod = s[p:p + 3]
            if cod == "ATG" and cur_atg is None:
                cur_atg = p
            elif cod in stops:
                s2s = p - last_stop
                if s2s > best_s2s:
                    best_s2s = s2s
                if cur_atg is not None:
                    al = p - cur_atg
                    if al > best_atg:
                        best_atg = al
                    cur_atg = None
                last_stop = p + 3
        s2s = (n - ((n - fr) % 3)) - last_stop
        if s2s > best_s2s:
            best_s2s = s2s
        if cur_atg is not None:
            al = (n - ((n - fr) % 3)) - cur_atg
            if al > best_atg:
                best_atg = al
    return best_atg, best_s2s


def compute_alt_frames(chroms, erv_by_chrom, cons_aln, fasta):
    """
    For each internal fragment whose immediate same-strand same-class internal neighbour
    (<=500 bp, different model) aligns it via SingleConsensusAligner (score>=70, div<=40),
    record its realigned frame model: fkey -> (alt_model, alt_cs, alt_ce, alt_div).
    """
    alt_frames = {}
    if cons_aln is None:
        return alt_frames
    for c in chroms:
        for st in ("+", "-"):
            frags = [f for f in erv_by_chrom.get(c, []) if not f["is_non_erv"] and f["strand"] == st and f["part"] == "internal"]
            frags.sort(key=lambda x: (x["start"], x["end"]) if st == "+" else (-x["end"], -x["start"]))
            n = len(frags)
            for idx, f in enumerate(frags):
                best = None
                # Check upstream neighbour (align f's 5p onto upstream model) and downstream (align f's 3p onto downstream model)
                for nb_idx, edge in ((idx - 1, "5p"), (idx + 1, "3p")):
                    if 0 <= nb_idx < n:
                        nb = frags[nb_idx]
                        if nb["eff_class"] != f["eff_class"] or nb["frame_model"] == f["frame_model"]:
                            continue
                        gap = (f["start"] - nb["end"] - 1) if ((st == "+" and nb_idx < idx) or (st == "-" and nb_idx > idx)) else (nb["start"] - f["end"] - 1)
                        if -200 <= gap <= 500:
                            ra = cons_aln.align_frag(f, fasta, c, nb["frame_model"], edge)
                            if ra is not None and ra[0] >= 70.0 and ra[3] <= 40.0:
                                if best is None or ra[0] > best[0]:
                                    best = (ra[0], nb["frame_model"], ra[1], ra[2], ra[3])
                if best is not None:
                    alt_frames[f["fkey"]] = (best[1], best[2], best[3], best[4])
    return alt_frames


def collect_h4_candidates(chroms, erv_by_chrom, ne_by_chrom, fasta, cons_aln, alt_frames, same_strand=True):
    """Collect cross-model internal-internal unannotated insertion candidates (300..5000 bp)."""
    cands = []
    cid = 0
    for c in chroms:
        frags = [f for f in erv_by_chrom.get(c, []) if not f["is_non_erv"]]
        ne_list = ne_by_chrom.get(c, [])
        ne_sts = [x[0] for x in ne_list]
        n = len(frags)
        for i in range(n):
            fl = frags[i]
            if fl["part"] != "internal":
                continue
            for j in range(i + 1, min(n, i + 4)):
                fr = frags[j]
                g_raw = fr["start"] - fl["end"] - 1
                if g_raw > 25000:
                    break
                if fr["part"] != "internal" or fr["eff_class"] != fl["eff_class"]:
                    continue
                if fr["frame_model"] == fl["frame_model"]:
                    continue
                is_same = (fl["strand"] == fr["strand"])
                if is_same != same_strand:
                    continue
                # Guard: no intervening same-strand ERV fragment of either model
                if any(frags[k]["strand"] == fl["strand"] and frags[k]["frame_model"] in (fl["frame_model"], fr["frame_model"]) for k in range(i + 1, j)):
                    continue
                gs, ge = fl["end"] + 1, fr["start"] - 1
                if ge < gs:
                    continue
                # Excise Wave-0 non-ERVs AND any intervening annotated ERVs to isolate purely unannotated DNA
                excised = []
                for k in range(i + 1, j):
                    os_, oe_ = max(frags[k]["start"], gs), min(frags[k]["end"], ge)
                    if oe_ >= os_:
                        excised.append((os_, oe_))
                if ne_list:
                    idx = bisect.bisect_left(ne_sts, gs - 50)
                    mdiv = max(fl["div"], fr["div"])
                    while idx < len(ne_list):
                        beg, end, st, rmid, div, ft, cls, rn, cov, rl, is_mob, is_simp = ne_list[idx]
                        if beg > ge + 50:
                            break
                        os_, oe_ = max(beg, gs), min(end, ge)
                        if oe_ >= os_ and (oe_ - os_ + 1) / max(1, end - beg + 1) >= 0.75:
                            if (is_mob and (div <= mdiv + 6.0 or (cov >= 0.70 and div <= mdiv + 10.0) or (ft in ("SINE", "Retroposon") and div <= 16.0))) or is_simp:
                                excised.append((os_, oe_))
                        idx += 1
                excised_m = _merge_ivs(excised)
                peel_bp = sum(e - s + 1 for s, e in excised_m)
                g_coll = g_raw - peel_bp
                if g_coll < 300 or g_coll > 5000:
                    continue
                # Also require no unpeeled same-strand internal fragment inside gap (keep unannotated gaps clean)
                if any(frags[k]["strand"] == fl["strand"] and frags[k]["part"] == "internal" and frags[k]["eff_class"] == fl["eff_class"] for k in range(i + 1, j)):
                    continue
                fr_use = fr if same_strand else dict(fr, strand=fl["strand"])
                fa, fb = (fl, fr_use) if fl["strand"] == "+" else (fr_use, fl)
                ins_seq = _extract_unannotated_gap_seq(fasta, c, gs, ge, fl["strand"], excised_m)
                if len(ins_seq) < 250 or ins_seq.count("N") > 0.10 * len(ins_seq):
                    continue
                cid += 1
                el_s, el_e = fl["start"], fr["end"]
                for kk in range(i - 1, max(-1, i - 4), -1):
                    if frags[kk]["strand"] == fl["strand"] and frags[kk]["eff_class"] == fl["eff_class"] and el_s - frags[kk]["end"] <= 1500:
                        el_s = min(el_s, frags[kk]["start"])
                    else:
                        break
                for kk in range(j + 1, min(n, j + 4)):
                    if frags[kk]["strand"] == fr["strand"] and frags[kk]["eff_class"] == fr["eff_class"] and frags[kk]["start"] - el_e <= 1500:
                        el_e = max(el_e, frags[kk]["end"])
                    else:
                        break
                la = fa["end"] - fa["start"] + 1
                lb = fb["end"] - fb["start"] + 1
                div_loc = (fa["div"] * la + fb["div"] * lb) / max(1, la + lb)
                # Compute H4b metrics (z_div and single-consensus m if aligned)
                m_sc = 0
                da_eff, db_eff = fa["div"], fb["div"]
                if cons_aln is not None:
                    r_ba = cons_aln.align_frag(fb, fasta, c, fa["frame_model"], "5p")
                    r_ab = cons_aln.align_frag(fa, fasta, c, fb["frame_model"], "3p")
                    if r_ba and (not r_ab or r_ba[0] >= r_ab[0]):
                        m_sc = r_ba[1] - fa["cons_end"] - 1
                        db_eff = r_ba[3]
                    elif r_ab:
                        m_sc = fb["cons_start"] - r_ab[2] - 1
                        da_eff = r_ab[3]
                z_d = div_zscore(da_eff, la, db_eff, lb, 0.035)
                # Labels: RM label + optional realigned frame model
                a_labels = [(fa["frame_model"], fa["cons_end"], False)]
                if fa["fkey"] in alt_frames:
                    am, _, ace, _ = alt_frames[fa["fkey"]]
                    if am != fa["frame_model"]:
                        a_labels.append((am, ace, True))
                b_labels = [(fb["frame_model"], fb["cons_start"], False)]
                if fb["fkey"] in alt_frames:
                    bm, bcs, _, _ = alt_frames[fb["fkey"]]
                    if bm != fb["frame_model"]:
                        b_labels.append((bm, bcs, True))
                cands.append({
                    "cid": f"X{cid}",
                    "chrom": c, "start": fl["start"], "end": fr["end"],
                    "el_start": el_s, "el_end": el_e, "strand": fl["strand"],
                    "eff_class": fa["eff_class"],
                    "ma": fa["frame_model"], "mb": fb["frame_model"],
                    "ce": fa["cons_end"], "cs": fb["cons_start"],
                    "a_labels": a_labels, "b_labels": b_labels,
                    "g_coll": g_coll, "m_sc": m_sc, "z_div": round(z_d, 3),
                    "div_loc": round(div_loc, 2),
                    "fa": fa, "fb": fb, "seq": ins_seq,
                })
    return cands


def group_h4_by_position(cands):
    """Group cross-model candidates by (ma, mb, ce +-15, cs +-15) across both RM & frame labels."""
    by_pair = collections.defaultdict(list)
    for x in cands:
        seen_p = set()
        for ma, ce, af in x["a_labels"]:
            for mb, cs, bf in x["b_labels"]:
                if ma == mb:
                    continue
                pk = (ma, mb)
                if pk in seen_p:
                    continue
                seen_p.add(pk)
                by_pair[pk].append((x, ce, cs, af or bf))
    groups = []
    for (ma, mb), lst in sorted(by_pair.items()):
        if len(lst) < 2:
            continue
        lst.sort(key=lambda r: (r[1], r[2]))
        used = [False] * len(lst)
        order = sorted(
            range(len(lst)),
            key=lambda i: (-sum(1 for q in lst if abs(q[1] - lst[i][1]) <= 15 and abs(q[2] - lst[i][2]) <= 15), i),
        )
        for i in order:
            if used[i]:
                continue
            r = lst[i]
            mem_idx = [j for j, q in enumerate(lst) if not used[j] and abs(q[1] - r[1]) <= 15 and abs(q[2] - r[2]) <= 15]
            # Deduplicate by cid
            by_cid = {}
            for j in mem_idx:
                by_cid[lst[j][0]["cid"]] = lst[j]
            if len(by_cid) >= 2:
                for j in mem_idx:
                    used[j] = True
                groups.append((ma, mb, list(by_cid.values())))
    return groups


def calibrate_and_learn_h4(chroms, erv_by_chrom, ne_by_chrom, ev_in, fasta_path,
                           id_thresh_fixed=None, body_tol_fixed=None,
                           write_cons_fa="", audit_json="", per_flank_body=True):
    t0 = time.time()
    fasta = IndexedFasta(fasta_path)
    rng = random.Random(42)
    cseqs = ev_in.get("cons_seqs") or {}
    cons_aln = SingleConsensusAligner(cseqs) if cseqs else None

    all_rep_ivs, all_rep_starts = {}, {}
    for c in chroms:
        ivs = [(f["start"], f["end"]) for f in erv_by_chrom.get(c, [])]
        ivs.extend((x[0], x[1]) for x in ne_by_chrom.get(c, []))
        mrg = _merge_ivs(ivs)
        all_rep_ivs[c] = mrg
        all_rep_starts[c] = [x[0] for x in mrg]

    alt_frames = compute_alt_frames(chroms, erv_by_chrom, cons_aln, fasta)
    same_cands = collect_h4_candidates(chroms, erv_by_chrom, ne_by_chrom, fasta, cons_aln, alt_frames, same_strand=True)
    opp_cands = collect_h4_candidates(chroms, erv_by_chrom, ne_by_chrom, fasta, cons_aln, alt_frames, same_strand=False)
    same_groups = group_h4_by_position(same_cands)
    opp_groups = group_h4_by_position(opp_cands)
    print(f"  [H4] Alt frames: {len(alt_frames)} | Candidates: {len(same_cands)} same ({len(same_groups)} pos-groups >=2), {len(opp_cands)} opp ({len(opp_groups)} pos-groups >=2)", flush=True)

    with tempfile.TemporaryDirectory(prefix="h4_blast_") as td:
        ins_fa = os.path.join(td, "all_ins.fa")
        with open(ins_fa, "w") as fh:
            for x in same_cands:
                fh.write(f">S_{x['cid']}\n{x['seq']}\n")
            for x in opp_cands:
                fh.write(f">O_{x['cid']}\n{x['seq']}\n")
        ins_hits = {}
        if os.path.getsize(ins_fa) > 0:
            ins_tsv = run_blastn_pairs(ins_fa, ins_fa, td, tag="ins")
            ins_hits = parse_blastn_best_pair_cov_id(ins_tsv, cov_min=H2B_COV_MIN)

        # Null (a): unrelated cross-model pairs (different model pairs of same class, or >200 bp apart on same pair)
        null_a_total = 0
        null_a_pids = []
        sub_a = same_cands if len(same_cands) <= 120 else rng.sample(same_cands, 120)
        for i in range(len(sub_a)):
            for j in range(i + 1, len(sub_a)):
                a, b = sub_a[i], sub_a[j]
                if a["eff_class"] != b["eff_class"]:
                    continue
                same_mp = (a["ma"] == b["ma"] and a["mb"] == b["mb"])
                if (not same_mp) or (abs(a["ce"] - b["ce"]) > 200 or abs(a["cs"] - b["cs"]) > 200):
                    null_a_total += 1
                    h = ins_hits.get(("S_" + a["cid"], "S_" + b["cid"])) or ins_hits.get(("S_" + b["cid"], "S_" + a["cid"]))
                    if h is not None:
                        null_a_pids.append(h[1])

        # Null (b): GC/length-matched unannotated random genomic segments
        grp_cands_map = {}
        for ma, mb, mem in same_groups:
            for x, ce, cs, _ in mem:
                grp_cands_map[x["cid"]] = (x, ma, mb, ce, cs)
        rand_fa = os.path.join(td, "null_b.fa")
        rand_seqs = {}
        for idx_r, (cid_, (x, ma, mb, ce0, cs0)) in enumerate(sorted(grp_cands_map.items())):
            c = x["chrom"]
            clen = fasta.chrom_len(c)
            L = len(x["seq"])
            gc_tgt = (x["seq"].count("G") + x["seq"].count("C")) / max(1, L)
            r_ivs, r_sts = all_rep_ivs[c], all_rep_starts[c]
            chosen = None
            for _ in range(40):
                pos = rng.randint(10000, max(10001, clen - L - 10000))
                pe = pos + L - 1
                ii = bisect.bisect_left(r_sts, pos - 20000)
                ov = False
                while ii < len(r_ivs) and r_ivs[ii][0] <= pe:
                    if r_ivs[ii][1] >= pos:
                        ov = True
                        break
                    ii += 1
                if ov:
                    continue
                s_rand = fasta.fetch(c, pos, pe)
                if len(s_rand) != L or "N" in s_rand:
                    continue
                gc_r = (s_rand.count("G") + s_rand.count("C")) / max(1, L)
                if abs(gc_r - gc_tgt) <= 0.06:
                    chosen = s_rand
                    break
            if chosen:
                rand_seqs[f"R_{idx_r}"] = (chosen, cid_)
        with open(rand_fa, "w") as fh:
            for rid, (sq, _) in rand_seqs.items():
                fh.write(f">{rid}\n{sq}\n")
        null_b_total = 0
        null_b_pids = []
        if rand_seqs and os.path.getsize(ins_fa) > 0:
            nb_tsv = run_blastn_pairs(rand_fa, ins_fa, td, tag="nullb")
            nb_hits = parse_blastn_best_pair_cov_id(nb_tsv, cov_min=H2B_COV_MIN)
            for rid, (_, cid_) in rand_seqs.items():
                for _, _, mem in same_groups:
                    if any(m[0]["cid"] == cid_ for m in mem):
                        for m in mem:
                            null_b_total += 1
                            h = nb_hits.get((rid, "S_" + m[0]["cid"]))
                            if h is not None:
                                null_b_pids.append(h[1])

        if id_thresh_fixed is None:
            id_thresh = 95.0
            for thr in [60.0 + 0.5 * k for k in range(79)]:
                ra = sum(1 for v in null_a_pids if v >= thr) / max(1, null_a_total)
                rb = sum(1 for v in null_b_pids if v >= thr) / max(1, null_b_total)
                if ra <= 0.01 and rb <= 0.01:
                    id_thresh = thr
                    break
        else:
            id_thresh = float(id_thresh_fixed)
        null_a_rate = sum(1 for v in null_a_pids if v >= id_thresh) / max(1, null_a_total)
        null_b_rate = sum(1 for v in null_b_pids if v >= id_thresh) / max(1, null_b_total)
        print(f"  [H4 Calib] id_thresh={id_thresh:.1f}% | Null(a)={sum(1 for v in null_a_pids if v>=id_thresh)}/{null_a_total} ({100*null_a_rate:.3f}%) | Null(b)={sum(1 for v in null_b_pids if v>=id_thresh)}/{null_b_total} ({100*null_b_rate:.3f}%)", flush=True)

        # Calibrate body_tol on inter-chromosomal same-model ERV pairs (v0.6 C2: per-flank weighted excess when per_flank_body=True)
        body_excess_null = []
        if body_tol_fixed is None:
            int_by_mc = collections.defaultdict(lambda: collections.defaultdict(list))
            for c in chroms:
                for f in erv_by_chrom.get(c, []):
                    if f["part"] == "internal" and not f["is_non_erv"] and (f["end"] - f["start"] + 1) >= 400:
                        int_by_mc[f["frame_model"]][c].append(f)
            body_fa_null = os.path.join(td, "body_null.fa")
            nid = 0
            pair_ids = []
            single_pool = []
            for mod, cmap in sorted(int_by_mc.items()):
                cs = sorted(cmap.keys())
                if len(cs) < 2:
                    continue
                for _ in range(min(30, sum(len(v) for v in cmap.values()))):
                    c1, c2 = rng.sample(cs, 2)
                    f1, f2 = rng.choice(cmap[c1]), rng.choice(cmap[c2])
                    if min(f1["cons_end"], f2["cons_end"]) - max(f1["cons_start"], f2["cons_start"]) < 250:
                        continue
                    s1 = fasta.fetch(c1, f1["start"], f1["end"])
                    s2 = fasta.fetch(c2, f2["start"], f2["end"])
                    if f1["strand"] == "-": s1 = revcomp(s1)
                    if f2["strand"] == "-": s2 = revcomp(s2)
                    single_pool.append((s1[:1500], s2[:1500], f1["div"], f2["div"]))
                    if len(single_pool) >= (2000 if per_flank_body else 1000):
                        break
                if len(single_pool) >= (2000 if per_flank_body else 1000):
                    break
            with open(body_fa_null, "w") as fh:
                if per_flank_body and len(single_pool) >= 2:
                    rng.shuffle(single_pool)
                    n_pairs = min(1000, len(single_pool) // 2)
                    for idx_p in range(n_pairs):
                        sa1, sa2, da1, da2 = single_pool[2 * idx_p]
                        sb1, sb2, db1, db2 = single_pool[2 * idx_p + 1]
                        ka1, ka2 = f"BN{nid}_1_A", f"BN{nid}_2_A"
                        kb1, kb2 = f"BN{nid}_1_B", f"BN{nid}_2_B"
                        nid += 1
                        fh.write(f">{ka1}\n{sa1}\n>{ka2}\n{sa2}\n>{kb1}\n{sb1}\n>{kb2}\n{sb2}\n")
                        pair_ids.append(((ka1, ka2, da1, da2), (kb1, kb2, db1, db2)))
                else:
                    for s1, s2, d1, d2 in single_pool[:1000]:
                        k1, k2 = f"BN{nid}_1", f"BN{nid}_2"
                        nid += 1
                        fh.write(f">{k1}\n{s1}\n>{k2}\n{s2}\n")
                        pair_ids.append((k1, k2, d1, d2))
            if pair_ids:
                bn_tsv = run_blastn_pairs(body_fa_null, body_fa_null, td, tag="bnull")
                bn_hits = parse_blastn_best_pair_cov_id(bn_tsv, cov_min=0.10 if per_flank_body else 0.15)
                if per_flank_body and len(single_pool) >= 2:
                    for (ka1, ka2, da1, da2), (kb1, kb2, db1, db2) in pair_ids:
                        flanks_n = []
                        for k1, k2, d1, d2 in ((ka1, ka2, da1, da2), (kb1, kb2, db1, db2)):
                            h = bn_hits.get((k1, k2)) or bn_hits.get((k2, k1))
                            if h is not None:
                                flanks_n.append((h[1] - _exp_indep_body_id(d1, d2), h[2]))
                        if flanks_n:
                            body_excess_null.append(sum(ex * w for ex, w in flanks_n) / max(1, sum(w for _, w in flanks_n)))
                else:
                    for k1, k2, d1, d2 in pair_ids:
                        h = bn_hits.get((k1, k2)) or bn_hits.get((k2, k1))
                        if h is not None:
                            body_excess_null.append(h[1] - _exp_indep_body_id(d1, d2))
            if body_excess_null:
                body_tol = round(float(np.quantile(body_excess_null, 0.95)), 2)
                b_mean = round(float(np.mean(body_excess_null)), 2)
                b_sd = round(float(np.std(body_excess_null)), 2)
                b_p99 = round(float(np.quantile(body_excess_null, 0.99)), 2)
            else:
                body_tol, b_mean, b_sd, b_p99 = 10.0, 0.0, 5.0, 15.0
        else:
            body_tol = float(body_tol_fixed)
            b_mean = b_sd = b_p99 = 0.0
        print(f"  [H4 Calib] per_flank_body={per_flank_body} body_tol(P95)={body_tol:+.2f}% (n={len(body_excess_null)}, mean={b_mean:+.2f}%, sd={b_sd:.2f}%)", flush=True)

        def eval_groups(groups, prefix):
            hom_pairs = []
            for gidx, (ma, mb, mem) in enumerate(groups):
                for i in range(len(mem)):
                    for j in range(i + 1, len(mem)):
                        a, ce_a, cs_a, uf_a = mem[i]
                        b, ce_b, cs_b, uf_b = mem[j]
                        h = ins_hits.get((prefix + a["cid"], prefix + b["cid"])) or ins_hits.get((prefix + b["cid"], prefix + a["cid"]))
                        if h is not None and h[1] >= id_thresh:
                            hom_pairs.append((gidx, ma, mb, mem[i], mem[j], h))
            audit = {"hom_pairs_total": len(hom_pairs), "fail_i_loc": 0, "fail_ii_flank": 0, "fail_iii_body": 0, "pass_all": 0}
            pass_i = []
            for gidx, ma, mb, mi, mj, h in hom_pairs:
                a, b = mi[0], mj[0]
                if a["chrom"] == b["chrom"] and abs(a["start"] - b["start"]) < 1_000_000:
                    audit["fail_i_loc"] += 1
                    continue
                pass_i.append((gidx, ma, mb, mi, mj, h))

            needed = {}
            for _, _, _, mi, mj, _ in pass_i:
                needed[mi[0]["cid"]] = mi[0]
                needed[mj[0]["cid"]] = mj[0]
            flank_hit_pairs = set()
            body_id_by_pair = {}
            if needed:
                fl_fa = os.path.join(td, f"fl_{prefix}.fa")
                bd_fa = os.path.join(td, f"bd_{prefix}.fa")
                with open(fl_fa, "w") as ff, open(bd_fa, "w") as bf:
                    for cid_, obj in needed.items():
                        lm, rm = _extract_masked_flanks(
                            fasta, obj["chrom"], obj["el_start"], obj["el_end"], obj["strand"],
                            all_rep_starts[obj["chrom"]], all_rep_ivs[obj["chrom"]]
                        )
                        if len(lm) - lm.count("N") >= 50:
                            ff.write(f">{cid_}_L\n{lm}\n")
                        if len(rm) - rm.count("N") >= 50:
                            ff.write(f">{cid_}_R\n{rm}\n")
                        sa, sb = _extract_body_seq(fasta, obj["chrom"], obj["fa"], obj["fb"])
                        if len(sa) >= 50:
                            bf.write(f">{cid_}_A\n{sa}\n")
                        if len(sb) >= 50:
                            bf.write(f">{cid_}_B\n{sb}\n")
                if os.path.getsize(fl_fa) > 0:
                    fl_tsv = run_blastn_pairs(fl_fa, fl_fa, td, tag=f"fl_{prefix}", strand="both")
                    with open(fl_tsv) as fh:
                        for line in fh:
                            p = line.rstrip("\n").split("\t")
                            if len(p) >= 12 and p[0] != p[1] and int(p[3]) >= 50:
                                c1, c2 = p[0].rsplit("_", 1)[0], p[1].rsplit("_", 1)[0]
                                if c1 != c2:
                                    flank_hit_pairs.add((c1, c2))
                                    flank_hit_pairs.add((c2, c1))
                if os.path.getsize(bd_fa) > 0:
                    bd_tsv = run_blastn_pairs(bd_fa, bd_fa, td, tag=f"bd_{prefix}", strand="plus")
                    bd_hits = parse_blastn_best_pair_cov_id(bd_tsv, cov_min=0.10)
                    for _, _, _, mi, mj, _ in pass_i:
                        a, b = mi[0], mj[0]
                        flank_recs = []
                        for suf, fkey in (("_A", "fa"), ("_B", "fb")):
                            hab = bd_hits.get((a["cid"] + suf, b["cid"] + suf)) or bd_hits.get((b["cid"] + suf, a["cid"] + suf))
                            if hab is not None:
                                exp_k = _exp_indep_body_id(a[fkey]["div"], b[fkey]["div"]) if per_flank_body else _exp_indep_body_id(a["div_loc"], b["div_loc"])
                                flank_recs.append((hab[1], exp_k, hab[2]))
                        if flank_recs:
                            w_sum = max(1, sum(w for _, _, w in flank_recs))
                            obs_w = sum(o * w for o, _, w in flank_recs) / w_sum
                            exp_w = sum(e * w for _, e, w in flank_recs) / w_sum
                            exc_w = sum((o - e) * w for o, e, w in flank_recs) / w_sum
                            body_id_by_pair[(a["cid"], b["cid"])] = (obs_w, exp_w, exc_w)

            body_excess_records = []
            valid_edges = collections.defaultdict(list)
            for gidx, ma, mb, mi, mj, h in pass_i:
                a, b = mi[0], mj[0]
                f_ii = (a["cid"], b["cid"]) in flank_hit_pairs
                b_rec = body_id_by_pair.get((a["cid"], b["cid"]))
                obs_b = b_rec[0] if b_rec is not None else None
                exp_b = b_rec[1] if b_rec is not None else _exp_indep_body_id(a["div_loc"], b["div_loc"])
                exc = round(b_rec[2], 2) if b_rec is not None else None
                f_iii = (exc is not None and exc > body_tol)
                if exc is not None:
                    body_excess_records.append({
                        "pair": f"{ma}->{mb}", "c1": f"{a['chrom']}:{a['start']}", "c2": f"{b['chrom']}:{b['start']}",
                        "obs_body_id": round(obs_b, 2), "exp_body_id": round(exp_b, 2),
                        "excess": exc, "fail_ii_flank": f_ii, "fail_iii_body": f_iii, "ins_pid": h[1],
                    })
                if f_ii:
                    audit["fail_ii_flank"] += 1
                if f_iii:
                    audit["fail_iii_body"] += 1
                if not f_ii and not f_iii:
                    audit["pass_all"] += 1
                    valid_edges[(gidx, ma, mb)].append((mi, mj, h[1]))

            body_excess_records.sort(key=lambda x: -x["excess"])
            audit["top10_body_excess"] = body_excess_records[:10]

            keys = []
            for (gidx, ma, mb), edges in sorted(valid_edges.items()):
                adj = collections.defaultdict(dict)
                nodes = {}
                for mi, mj, pid in edges:
                    adj[mi[0]["cid"]][mj[0]["cid"]] = pid
                    adj[mj[0]["cid"]][mi[0]["cid"]] = pid
                    nodes[mi[0]["cid"]] = mi
                    nodes[mj[0]["cid"]] = mj
                order = sorted(nodes.keys(), key=lambda x: (-len(adj[x]), x))
                indep = []
                for nid_ in order:
                    if all(nid_ in adj[m] for m in indep):
                        indep.append(nid_)
                if len(indep) >= H2B_MIN_LOCI:
                    mems = [nodes[x] for x in indep]
                    comp = [m[0] for m in mems]
                    pids = [adj[indep[i]][indep[j]] for i in range(len(indep)) for j in range(i + 1, len(indep))]
                    gs_c = [x["g_coll"] for x in comp]
                    med_ce = int(round(float(np.median([m[1] for m in mems]))))
                    med_cs = int(round(float(np.median([m[2] for m in mems]))))
                    med_g = int(round(float(np.median(gs_c))))
                    used_frame = sum(1 for m in mems if m[3])
                    # H4b statistics from supporting loci
                    zs = [x["z_div"] for x in comp]
                    med_z = round(float(np.median(zs)), 3)
                    mad_z = 1.4826 * float(np.median([abs(v - med_z) for v in zs]))
                    spread_z = round(max(1.5, 2.0 * mad_z), 3)
                    ms_nz = [x["m_sc"] for x in comp if x["m_sc"] != 0]
                    if len(ms_nz) >= 2:
                        med_m = int(round(float(np.median(ms_nz))))
                        mad_m = 1.4826 * float(np.median([abs(v - med_m) for v in ms_nz]))
                        spread_m = max(80, int(round(2.0 * mad_m)))
                    else:
                        med_m, spread_m = 0, 80
                    keys.append({
                        "ma": ma, "mb": mb, "eff_class": comp[0]["eff_class"],
                        "med_ce": med_ce, "med_cs": med_cs, "med_g": med_g,
                        "len_min": min(gs_c), "len_max": max(gs_c),
                        "n_loci": len(comp), "n_frame_loci": used_frame,
                        "chroms": sorted({x["chrom"] for x in comp}),
                        "cids": sorted(indep),
                        "mean_pid": round(sum(pids) / max(1, len(pids)), 2),
                        "med_zdiv": med_z, "spread_z": spread_z,
                        "med_m": med_m, "spread_m": spread_m,
                        "seqs": [x["seq"] for x in comp],
                    })
            return keys, audit

        same_keys_raw, same_audit = eval_groups(same_groups, "S_")
        opp_keys, opp_audit = eval_groups(opp_groups, "O_")

        # Deduplicate keys that cover the exact same set of loci (when RM label & frame label both form a key, prefer RM label or keep both tagged)
        # Keep distinct (ma, mb, ce, cs) keys so either label matches!
        # Null (e): swapped-partner null across distinct established keys of the same class
        null_e_total = 0
        null_e_hits = 0
        flagged_swapped = set()
        for i in range(len(same_keys_raw)):
            for j in range(i + 1, len(same_keys_raw)):
                k1, k2 = same_keys_raw[i], same_keys_raw[j]
                if k1["eff_class"] != k2["eff_class"]:
                    continue
                if set(k1["cids"]) & set(k2["cids"]):
                    continue  # same underlying loci via RM vs frame alias
                if k1["ma"] == k2["ma"] or k1["mb"] == k2["mb"]:
                    continue
                null_e_total += 1
                hit_any = False
                for c1 in k1["cids"]:
                    for c2 in k2["cids"]:
                        h = ins_hits.get(("S_" + c1, "S_" + c2)) or ins_hits.get(("S_" + c2, "S_" + c1))
                        if h is not None and h[1] >= id_thresh:
                            hit_any = True
                            break
                    if hit_any:
                        break
                if hit_any:
                    null_e_hits += 1
                    flagged_swapped.add(i)
                    flagged_swapped.add(j)

        # Also test broader swapped-partner null on all same-class candidates with different (ma, mb)
        same_keys = []
        for idx_k, k in enumerate(same_keys_raw):
            k["swapped_partner_flag"] = (idx_k in flagged_swapped)
            same_keys.append(k)

        print(f"  [H4] Same-strand cross-model keys: {len(same_keys)} (2-loci={sum(1 for k in same_keys if k['n_loci']==2)}, >=3-loci={sum(1 for k in same_keys if k['n_loci']>=3)}, frame_loci_keys={sum(1 for k in same_keys if k['n_frame_loci']>0)})", flush=True)
        print(f"  [H4] Null(c) opp keys: {len(opp_keys)} | Null(e) swapped-partner: {null_e_hits}/{null_e_total}", flush=True)

    fasta.close()

    # Consensus FASTA + longest sense-strand ORF (diagnostic only)
    for k in same_keys:
        cseq = build_majority_consensus(k["seqs"])
        atg_nt, s2s_nt = longest_sense_orf(cseq)
        k["cons_len"] = len(cseq)
        k["longest_atg_orf_nt"] = atg_nt
        k["longest_s2s_orf_nt"] = s2s_nt
        k["_cseq"] = cseq

    if write_cons_fa:
        os.makedirs(os.path.dirname(os.path.abspath(write_cons_fa)), exist_ok=True)
        with open(write_cons_fa, "w") as fh:
            for k in sorted(same_keys, key=lambda x: (-x["n_loci"], x["ma"], x["mb"], x["med_ce"])):
                hdr = (
                    f">{k['ma']}_to_{k['mb']}_pos{k['med_ce']}_{k['med_cs']} "
                    f"ma={k['ma']} mb={k['mb']} ce={k['med_ce']} cs={k['med_cs']} "
                    f"n_loci={k['n_loci']} n_frame={k['n_frame_loci']} chroms={','.join(k['chroms'])} "
                    f"mean_pident={k['mean_pid']} atg_orf_nt={k['longest_atg_orf_nt']} s2s_orf_nt={k['longest_s2s_orf_nt']}"
                )
                fh.write(f"{hdr}\n{k['_cseq']}\n")
        print(f"  [H4] Wrote {len(same_keys)} consensus extensions to {write_cons_fa}", flush=True)

    summary = {
        "aligner": "blastn 2.16.0+ (-task blastn -dust no -soft_masking false -strand plus -evalue 1e-5)",
        "cov_min": H2B_COV_MIN, "flank_bp": H2B_FLANK_BP, "min_loci": H2B_MIN_LOCI,
        "id_thresh": id_thresh, "body_tol": body_tol,
        "body_null_stats": {"n": len(body_excess_null), "mean": b_mean, "sd": b_sd, "p95": body_tol, "p99": b_p99},
        "null_a": {"hits": sum(1 for v in null_a_pids if v >= id_thresh), "total": null_a_total, "rate_pct": round(100 * null_a_rate, 4)},
        "null_b": {"hits": sum(1 for v in null_b_pids if v >= id_thresh), "total": null_b_total, "rate_pct": round(100 * null_b_rate, 4)},
        "null_c_opp_keys": len(opp_keys),
        "null_e_swapped_partner": {"hits": null_e_hits, "total": null_e_total, "rate_pct": round(100 * null_e_hits / max(1, null_e_total), 4)},
        "same_audit": same_audit, "opp_audit": opp_audit,
        "n_keys_total": len(same_keys),
        "n_keys_2loci": sum(1 for k in same_keys if k["n_loci"] == 2),
        "n_keys_ge3loci": sum(1 for k in same_keys if k["n_loci"] >= 3),
        "n_keys_with_frame_loci": sum(1 for k in same_keys if k["n_frame_loci"] > 0),
        "keys": [{kk: vv for kk, vv in x.items() if kk not in ("seqs", "_cseq")} for x in sorted(same_keys, key=lambda x: (-x["n_loci"], x["ma"], x["mb"]))],
        "runtime_s": round(time.time() - t0, 1),
    }
    if audit_json:
        with open(audit_json, "w") as fh:
            json.dump(summary, fh, indent=2)
    return same_keys, summary


def merge_h4_into_ev(ev, h4_keys, id_thresh=60.0):
    """Replace all prior H4 cross_ins entries in ev['recurrent_junctions'] and ev['ins_key_cons'] with fresh keys."""
    rj = collections.defaultdict(list)
    for k, lst in ev.get("recurrent_junctions", {}).items():
        kept = [rec for rec in lst if rec[0] != "cross_ins"]
        if kept:
            rj[k] = kept
    ikc = {k: v for k, v in ev.get("ins_key_cons", {}).items() if k[0] != "cross_ins"}
    seen_h4 = set()
    n_added = 0
    for hk in h4_keys:
        if hk.get("swapped_partner_flag"):
            continue
        pair = (hk["ma"], hk["mb"])
        hkey = ("cross_ins", pair[0], pair[1], hk["med_ce"], hk["med_cs"])
        if hkey in seen_h4:
            continue
        seen_h4.add(hkey)
        scale_h = round(max(0.0, 0.25 - 0.05 * (hk["n_loci"] - 2)), 3)
        rj[pair].append((
            "cross_ins", hk["med_ce"], hk["med_cs"], hk["med_g"], scale_h, hk["n_loci"],
            "cross_homology", hk["med_zdiv"], hk["spread_z"], hk["med_m"], hk["spread_m"],
        ))
        cseq = hk.get("_cseq") or build_majority_consensus(hk["seqs"])
        ikc[hkey] = (cseq, hk["med_g"], float(id_thresh))
        n_added += 1
    ev["recurrent_junctions"] = dict(rj)
    ev["ins_key_cons"] = ikc
    # Contract assertion: zero stale or duplicate cross_ins entries
    n_rj_h4 = sum(1 for lst in ev["recurrent_junctions"].values() for rec in lst if rec[0] == "cross_ins")
    n_ikc_h4 = sum(1 for k in ev["ins_key_cons"] if k[0] == "cross_ins")
    assert n_rj_h4 == n_added and n_ikc_h4 == n_added, f"H4 merge mismatch: rj={n_rj_h4}, ikc={n_ikc_h4}, added={n_added}"
    return n_added


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chroms", required=True)
    ap.add_argument("--erv-pkl", required=True)
    ap.add_argument("--ne-pkl", required=True)
    ap.add_argument("--ev-idx-in", required=True)
    ap.add_argument("--ev-idx-out", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--id-thresh", type=float, default=None)
    ap.add_argument("--body-tol", type=float, default=None)
    ap.add_argument("--cons-fa-out", default="")
    ap.add_argument("--audit-json", default="")
    ap.add_argument("--legacy-avg-body", action="store_true")
    args = ap.parse_args()

    chroms = [c.strip() for c in args.chroms.split(",") if c.strip()]
    erv = pickle.load(open(args.erv_pkl, "rb"))
    ne = pickle.load(open(args.ne_pkl, "rb"))
    ev = pickle.load(open(args.ev_idx_in, "rb"))

    keys, summary = calibrate_and_learn_h4(
        chroms, erv, ne, ev, args.fasta,
        id_thresh_fixed=args.id_thresh, body_tol_fixed=args.body_tol,
        write_cons_fa=args.cons_fa_out, audit_json=args.audit_json,
        per_flank_body=not args.legacy_avg_body,
    )
    n_add = merge_h4_into_ev(ev, keys, id_thresh=summary["id_thresh"])
    ev["h4_meta"] = {"id_thresh": summary["id_thresh"], "body_tol": summary["body_tol"], "n_keys": n_add, "per_flank_body": not args.legacy_avg_body}
    with open(args.ev_idx_out, "wb") as fh:
        pickle.dump(ev, fh, protocol=pickle.HIGHEST_PROTOCOL)
    print(f"  [H4] Merged {n_add} cross_homology keys into {args.ev_idx_out}", flush=True)


if __name__ == "__main__":
    main()
