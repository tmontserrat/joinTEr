#!/usr/bin/env python3
"""
v0.5.1 H2b: Homology-based establishment of recurrent consensus-insertion keys (third arm of
unified recurrent_junctions prior). Uses NCBI BLAST+ 2.16.0+ (blastn -task blastn -dust no
-soft_masking false -evalue 1e-5) with:
  - Calibrated pairwise identity threshold on Null (a) unrelated positions & Null (b) matched
    unannotated random genomic segments (null pair rate <= 1.0% on both)
  - Strict 3-tier locus independence:
      (i)   different chromosomes or >= 1 Mb apart
      (ii)  repeat-masked +-2 kb host flanks show no blastn homology (evalue <= 1e-5)
      (iii) ERV flanking body pairwise identity <= expected (100 - div1 - div2) + body_tol
            (body_tol calibrated on inter-chromosomal same-model ERV pairs)
  - Null (c) full rule applied to opposite-strand pseudo-seams
  - Audit (d) counts failing (i)/(ii)/(iii) + top 10 highest body-excess pairs
  - Side output: logs/h2b_candidate_consensus_extensions.fa (majority consensus, diagnostic only)
"""

import argparse
import bisect
import collections
import json
import math
import os
import pickle
import random
import subprocess
import sys
import tempfile
import time
import numpy as np
from Bio.Align import PairwiseAligner

V05_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(V05_DIR, "scripts"))
from seq_utils import IndexedFasta, revcomp

import shutil

BLASTN_BIN = os.environ.get("BLASTN_BIN") or shutil.which("blastn") or "blastn"
MAKEBLASTDB_BIN = os.environ.get("MAKEBLASTDB_BIN") or shutil.which("makeblastdb") or "makeblastdb"
BLAST_EVALUE = "1e-5"
H2B_COV_MIN = 0.80
H2B_FLANK_BP = 2000
H2B_MIN_LOCI = 2


def _exp_indep_body_id(d1_pct, d2_pct):
    """Expected pairwise % identity of two independent copies diverged d1%, d2% from consensus."""
    p1 = max(0.0, min(0.75, d1_pct / 100.0))
    p2 = max(0.0, min(0.75, d2_pct / 100.0))
    return 100.0 * ((1.0 - p1) * (1.0 - p2) + (p1 * p2) / 3.0)


def _merge_ivs(ivs):
    if not ivs:
        return []
    ivs = sorted(ivs)
    m = [list(ivs[0])]
    for s, e in ivs[1:]:
        if s <= m[-1][1] + 1:
            if e > m[-1][1]:
                m[-1][1] = e
        else:
            m.append([s, e])
    return m


def _extract_unannotated_gap_seq(fasta, c, gs, ge, strand, excised_ivs):
    """Extract gap [gs, ge] with Wave-0 excised TE intervals removed, strand-corrected to sense."""
    raw = fasta.fetch(c, gs, ge)
    if not raw:
        return ""
    if excised_ivs:
        kept = []
        cur = gs
        for es, ee in excised_ivs:
            if es > cur:
                kept.append(raw[cur - gs:es - gs])
            cur = max(cur, ee + 1)
        if cur <= ge:
            kept.append(raw[cur - gs:])
        seq = "".join(kept)
    else:
        seq = raw
    return revcomp(seq) if strand == "-" else seq


def _extract_masked_flanks(fasta, c, elem_s, elem_e, strand, all_rep_starts, all_rep_ivs, flank_bp=H2B_FLANK_BP):
    """Extract +-flank_bp outside [elem_s, elem_e], hard-masking all annotated repeats with N."""
    clen = fasta.chrom_len(c)
    ls, le = max(1, elem_s - flank_bp), elem_s - 1
    rs, re = elem_e + 1, min(clen, elem_e + flank_bp)

    def mask_win(ws, we):
        if we < ws:
            return ""
        arr = list(fasta.fetch(c, ws, we))
        if not arr:
            return ""
        idx = bisect.bisect_left(all_rep_starts, ws - 20000)
        n_rep = len(all_rep_ivs)
        while idx < n_rep:
            rs_, re_ = all_rep_ivs[idx]
            if rs_ > we:
                break
            os_, oe_ = max(rs_, ws), min(re_, we)
            if oe_ >= os_:
                for p in range(os_ - ws, oe_ - ws + 1):
                    arr[p] = "N"
            idx += 1
        return "".join(arr)

    l_m = mask_win(ls, le)
    r_m = mask_win(rs, re)
    if strand == "-":
        return revcomp(r_m), revcomp(l_m)
    return l_m, r_m


def _extract_body_seq(fasta, c, fa, fb, cap_per_side=1500):
    """Extract flanking ERV pieces (matching consensus on both sides of insertion), sense-oriented."""
    sa = fasta.fetch(c, fa["start"], fa["end"])
    sb = fasta.fetch(c, fb["start"], fb["end"])
    if fa["strand"] == "-":
        sa = revcomp(sa)
        sb = revcomp(sb)
    if len(sa) > cap_per_side:
        sa = sa[-cap_per_side:]
    if len(sb) > cap_per_side:
        sb = sb[:cap_per_side]
    return sa, sb


def run_blastn_pairs(query_fa, db_fa, td, tag="q", strand="plus"):
    """Run blastn -task blastn -dust no -soft_masking false -evalue 1e-5."""
    db_pref = f"db_{tag}"
    out_name = f"out_{tag}.tsv"
    out_tsv = os.path.join(td, out_name)
    subprocess.run([MAKEBLASTDB_BIN, "-blastdb_version", "4", "-in", os.path.basename(db_fa), "-dbtype", "nucl", "-out", db_pref],
                   cwd=td, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    subprocess.run([
        BLASTN_BIN, "-task", "blastn", "-dust", "no", "-soft_masking", "false",
        "-strand", strand, "-evalue", BLAST_EVALUE, "-max_target_seqs", "500",
        "-num_threads", "2", "-query", os.path.basename(query_fa), "-db", db_pref,
        "-outfmt", "6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore",
        "-out", out_name,
    ], cwd=td, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, check=True)
    return out_tsv


def parse_blastn_best_pair_cov_id(tsv_path, cov_min=H2B_COV_MIN):
    """
    Aggregate same-pair HSPs (union query/subject covered bases, weighted pident) and return
    dict[(q, s)] -> (cov_short, w_pident, aln_len, min_evalue) for q != s.
    """
    by_pair = collections.defaultdict(list)
    with open(tsv_path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            q, s = p[0], p[1]
            if q == s:
                continue
            by_pair[(q, s)].append((
                float(p[2]), int(p[3]), int(p[4]), int(p[5]),
                int(p[6]), int(p[7]), int(p[8]), int(p[9]), float(p[10]), float(p[11])
            ))
    res = {}
    for (q, s), hsps in by_pair.items():
        qlen, slen = hsps[0][2], hsps[0][3]
        hsps.sort(key=lambda x: -x[9])  # by bitscore desc
        q_ivs = _merge_ivs([(min(h[4], h[5]), max(h[4], h[5])) for h in hsps])
        s_ivs = _merge_ivs([(min(h[6], h[7]), max(h[6], h[7])) for h in hsps])
        q_cov = sum(e - st + 1 for st, e in q_ivs)
        s_cov = sum(e - st + 1 for st, e in s_ivs)
        cov_short = min(q_cov, s_cov) / max(1, min(qlen, slen))
        # Weighted pident over non-overlapping top HSPs
        used_q = []
        tot_w = 0.0
        tot_l = 0
        min_ev = min(h[8] for h in hsps)
        for h in hsps:
            qs, qe = min(h[4], h[5]), max(h[4], h[5])
            ov = sum(max(0, min(qe, ue) - max(qs, us) + 1) for us, ue in used_q)
            if ov <= 0.25 * (qe - qs + 1):
                used_q.append((qs, qe))
                tot_w += h[0] * h[1]
                tot_l += h[1]
        wpid = tot_w / max(1, tot_l)
        if cov_short >= cov_min:
            res[(q, s)] = (round(cov_short, 4), round(wpid, 2), tot_l, min_ev)
    return res


def collect_candidates(chroms, erv_by_chrom, ne_by_chrom, fasta, same_strand=True):
    """Collect same-model internal-internal insertion candidates (|m|<=50, 300<=g_coll<=10000, H2 guard)."""
    cands = []
    cid = 0
    for c in chroms:
        frags = [f for f in erv_by_chrom.get(c, []) if not f["is_non_erv"]]
        ne_list = ne_by_chrom.get(c, [])
        ne_sts = [x[0] for x in ne_list]
        n = len(frags)
        for i in range(n - 1):
            fl = frags[i]
            if fl["part"] != "internal":
                continue
            fr = frags[i + 1]
            g_raw = fr["start"] - fl["end"] - 1
            if g_raw > 25000 or fr["part"] != "internal" or fr["frame_model"] != fl["frame_model"]:
                continue
            is_same = (fl["strand"] == fr["strand"])
            if is_same != same_strand:
                continue
            gs, ge = fl["end"] + 1, fr["start"] - 1
            if ge < gs:
                continue
            excised = []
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
            if g_coll < 300 or g_coll > 10000:
                continue
            # Orient according to fl["strand"] (flipping fr if opposite-strand null)
            if not same_strand:
                fr_use = dict(fr)
                fr_use["strand"] = fl["strand"]
            else:
                fr_use = fr
            fa, fb = (fl, fr_use) if fl["strand"] == "+" else (fr_use, fl)
            m_val = fb["cons_start"] - fa["cons_end"] - 1
            if abs(m_val) > 50:
                continue
            ins_seq = _extract_unannotated_gap_seq(fasta, c, gs, ge, fl["strand"], excised_m)
            if len(ins_seq) < 250 or ins_seq.count("N") > 0.10 * len(ins_seq):
                continue
            cid += 1
            # Enclosing element span (expand to immediately adjacent same-strand same-class ERV pieces <= 1.5 kb)
            el_s, el_e = fl["start"], fr["end"]
            for kk in range(i - 1, max(-1, i - 4), -1):
                if frags[kk]["strand"] == fl["strand"] and frags[kk]["eff_class"] == fl["eff_class"] and el_s - frags[kk]["end"] <= 1500:
                    el_s = min(el_s, frags[kk]["start"])
                else:
                    break
            for kk in range(i + 2, min(n, i + 5)):
                if frags[kk]["strand"] == fr["strand"] and frags[kk]["eff_class"] == fr["eff_class"] and frags[kk]["start"] - el_e <= 1500:
                    el_e = max(el_e, frags[kk]["end"])
                else:
                    break
            la = fa["end"] - fa["start"] + 1
            lb = fb["end"] - fb["start"] + 1
            div_loc = (fa["div"] * la + fb["div"] * lb) / max(1, la + lb)
            cands.append({
                "cid": f"C{cid}",
                "chrom": c, "start": fl["start"], "end": fr["end"],
                "el_start": el_s, "el_end": el_e, "strand": fl["strand"],
                "model": fa["frame_model"], "ce": fa["cons_end"], "cs": fb["cons_start"],
                "g_coll": g_coll, "m": m_val, "div_loc": round(div_loc, 2),
                "fa": fa, "fb": fb, "seq": ins_seq,
            })
    return cands


def group_by_position(cands):
    """Group candidates by (model, ce +-15, cs +-15) without length binning, densest center first."""
    by_m = collections.defaultdict(list)
    for x in cands:
        by_m[x["model"]].append(x)
    groups = []
    for mod, lst in sorted(by_m.items()):
        if len(lst) < 2:
            continue
        lst.sort(key=lambda r: (r["ce"], r["cs"]))
        used = [False] * len(lst)
        order = sorted(
            range(len(lst)),
            key=lambda i: (-sum(1 for q in lst if abs(q["ce"] - lst[i]["ce"]) <= 15 and abs(q["cs"] - lst[i]["cs"]) <= 15), i),
        )
        for i in order:
            if used[i]:
                continue
            r = lst[i]
            mem_idx = [j for j, q in enumerate(lst) if not used[j] and abs(q["ce"] - r["ce"]) <= 15 and abs(q["cs"] - r["cs"]) <= 15]
            if len(mem_idx) >= 2:
                for j in mem_idx:
                    used[j] = True
                groups.append((mod, [lst[j] for j in mem_idx]))
    return groups


def build_majority_consensus(seqs):
    """Simple majority-vote consensus aligned to medoid sequence (diagnostic side output)."""
    if len(seqs) == 1:
        return seqs[0]
    med = sorted(seqs, key=len)[len(seqs) // 2]
    if len(med) > 4000:
        return med
    aln = PairwiseAligner(mode="global", match_score=2.0, mismatch_score=-2.0, open_gap_score=-4.0, extend_gap_score=-1.0)
    votes = [collections.Counter([b]) for b in med]
    for s in seqs:
        if s is med or len(s) > 4000:
            continue
        a = aln.align(med, s)[0]
        for (ms, me), (ss, se) in zip(a.aligned[0], a.aligned[1]):
            n = min(me - ms, se - ss)
            for k in range(n):
                b = s[ss + k]
                if b in "ACGT":
                    votes[ms + k][b] += 1
    return "".join(v.most_common(1)[0][0] for v in votes)


def calibrate_and_learn_h2b(chroms, erv_by_chrom, ne_by_chrom, fasta_path,
                            id_thresh_fixed=None, body_tol_fixed=None,
                            write_cons_fa="", audit_json=""):
    t0 = time.time()
    fasta = IndexedFasta(fasta_path)
    rng = random.Random(42)

    # Pre-index all repeat intervals (ERV + non-ERV) per chrom for host-flank repeat masking & Null (b)
    all_rep_ivs = {}
    all_rep_starts = {}
    for c in chroms:
        ivs = [(f["start"], f["end"]) for f in erv_by_chrom.get(c, [])]
        ivs.extend((x[0], x[1]) for x in ne_by_chrom.get(c, []))
        mrg = _merge_ivs(ivs)
        all_rep_ivs[c] = mrg
        all_rep_starts[c] = [x[0] for x in mrg]

    # Collect same-strand and opposite-strand candidates
    same_cands = collect_candidates(chroms, erv_by_chrom, ne_by_chrom, fasta, same_strand=True)
    opp_cands = collect_candidates(chroms, erv_by_chrom, ne_by_chrom, fasta, same_strand=False)
    same_groups = group_by_position(same_cands)
    opp_groups = group_by_position(opp_cands)
    print(f"  [H2b] Candidates: {len(same_cands)} same-strand ({len(same_groups)} pos-groups >=2), {len(opp_cands)} opp-strand ({len(opp_groups)} pos-groups >=2)", flush=True)

    with tempfile.TemporaryDirectory(prefix="h2b_blast_") as td:
        # 1. Write all same-strand & opp-strand insert sequences into one BLAST DB
        ins_fa = os.path.join(td, "all_ins.fa")
        cand_map = {}
        with open(ins_fa, "w") as fh:
            for cobj in same_cands:
                cid = "S_" + cobj["cid"]
                cand_map[cid] = cobj
                fh.write(f">{cid}\n{cobj['seq']}\n")
            for cobj in opp_cands:
                cid = "O_" + cobj["cid"]
                cand_map[cid] = cobj
                fh.write(f">{cid}\n{cobj['seq']}\n")

        ins_tsv = run_blastn_pairs(ins_fa, ins_fa, td, tag="ins")
        ins_hits = parse_blastn_best_pair_cov_id(ins_tsv, cov_min=H2B_COV_MIN)

        # 2. Calibrate id_thresh on Null (a) unrelated positions (>200 bp apart, same model)
        #    and Null (b) GC/length-matched unannotated random genomic segments
        null_a_total = 0
        null_a_pids = []
        by_mod_s = collections.defaultdict(list)
        for cobj in same_cands:
            by_mod_s[cobj["model"]].append(cobj)
        for mod, lst in by_mod_s.items():
            # Cap per model to avoid O(n^2) blowup
            sub = lst if len(lst) <= 80 else rng.sample(lst, 80)
            for i in range(len(sub)):
                for j in range(i + 1, len(sub)):
                    if abs(sub[i]["ce"] - sub[j]["ce"]) > 200:
                        null_a_total += 1
                        k1 = ("S_" + sub[i]["cid"], "S_" + sub[j]["cid"])
                        k2 = (k1[1], k1[0])
                        h = ins_hits.get(k1) or ins_hits.get(k2)
                        if h is not None:
                            null_a_pids.append(h[1])

        # Null (b): for each candidate in same_groups, sample 1 unannotated random segment of exact length & GC +-5%
        rand_fa = os.path.join(td, "null_b_rand.fa")
        grp_cands = [x for _, mem in same_groups for x in mem]
        null_b_pairs = []  # (rand_id, real_cid)
        rand_seqs = {}
        for idx_r, cobj in enumerate(grp_cands):
            c = cobj["chrom"]
            clen = fasta.chrom_len(c)
            L = len(cobj["seq"])
            gc_tgt = (cobj["seq"].count("G") + cobj["seq"].count("C")) / max(1, L)
            r_ivs = all_rep_ivs[c]
            r_sts = all_rep_starts[c]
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
                rid = f"R_{idx_r}"
                rand_seqs[rid] = (chosen, cobj["model"], cobj["ce"], cobj["cs"])
        with open(rand_fa, "w") as fh:
            for rid, (sq, _, _, _) in rand_seqs.items():
                fh.write(f">{rid}\n{sq}\n")
        null_b_total = 0
        null_b_pids = []
        if rand_seqs:
            nb_tsv = run_blastn_pairs(rand_fa, ins_fa, td, tag="nullb")
            nb_hits = parse_blastn_best_pair_cov_id(nb_tsv, cov_min=H2B_COV_MIN)
            # Compare each random sequence against all real insertions in its own group
            for rid, (_, mod, ce0, cs0) in rand_seqs.items():
                for cobj in by_mod_s[mod]:
                    if abs(cobj["ce"] - ce0) <= 15 and abs(cobj["cs"] - cs0) <= 15:
                        null_b_total += 1
                        h = nb_hits.get((rid, "S_" + cobj["cid"]))
                        if h is not None:
                            null_b_pids.append(h[1])

        if id_thresh_fixed is None:
            id_thresh = 95.0
            for thr in [60.0 + 0.5 * k for k in range(79)]:
                ra = sum(1 for x in null_a_pids if x >= thr) / max(1, null_a_total)
                rb = sum(1 for x in null_b_pids if x >= thr) / max(1, null_b_total)
                if ra <= 0.01 and rb <= 0.01:
                    id_thresh = thr
                    break
        else:
            id_thresh = float(id_thresh_fixed)
        null_a_rate = sum(1 for x in null_a_pids if x >= id_thresh) / max(1, null_a_total)
        null_b_rate = sum(1 for x in null_b_pids if x >= id_thresh) / max(1, null_b_total)
        print(f"  [H2b Calib] id_thresh={id_thresh:.1f}% | Null(a)={sum(1 for x in null_a_pids if x>=id_thresh)}/{null_a_total} ({100*null_a_rate:.3f}%) | Null(b)={sum(1 for x in null_b_pids if x>=id_thresh)}/{null_b_total} ({100*null_b_rate:.3f}%)", flush=True)

        # 3. Calibrate body-similarity tolerance on inter-chromosomal same-model ERV pairs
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
            with open(body_fa_null, "w") as fh:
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
                        s1, s2 = s1[:1500], s2[:1500]
                        k1, k2 = f"BN{nid}_1", f"BN{nid}_2"
                        nid += 1
                        fh.write(f">{k1}\n{s1}\n>{k2}\n{s2}\n")
                        pair_ids.append((k1, k2, f1["div"], f2["div"]))
                        if nid >= 1000:
                            break
                    if nid >= 1000:
                        break
            if pair_ids:
                bn_tsv = run_blastn_pairs(body_fa_null, body_fa_null, td, tag="bnull")
                bn_hits = parse_blastn_best_pair_cov_id(bn_tsv, cov_min=0.15)
                for k1, k2, d1, d2 in pair_ids:
                    h = bn_hits.get((k1, k2)) or bn_hits.get((k2, k1))
                    if h is not None:
                        exp_id = _exp_indep_body_id(d1, d2)
                        body_excess_null.append(h[1] - exp_id)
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
        print(f"  [H2b Calib] body_tol(P95)={body_tol:+.2f}% (n={len(body_excess_null)}, mean={b_mean:+.2f}%, sd={b_sd:.2f}%, P99={b_p99:+.2f}%)", flush=True)

        # 4. Evaluate all homologous candidate pairs (same-strand AND opp-strand Null c) with 3-tier independence
        def eval_groups(groups, prefix):
            hom_pairs = []
            for gidx, (mod, mem) in enumerate(groups):
                for i in range(len(mem)):
                    for j in range(i + 1, len(mem)):
                        k1 = (prefix + mem[i]["cid"], prefix + mem[j]["cid"])
                        k2 = (k1[1], k1[0])
                        h = ins_hits.get(k1) or ins_hits.get(k2)
                        if h is not None and h[1] >= id_thresh:
                            hom_pairs.append((gidx, mod, mem[i], mem[j], h))
            # Check (i) location, prepare flank & body FASTAs for pairs passing (i)
            audit = {"hom_pairs_total": len(hom_pairs), "fail_i_loc": 0, "fail_ii_flank": 0, "fail_iii_body": 0, "pass_all": 0}
            pass_i = []
            for gidx, mod, a, b, h in hom_pairs:
                if a["chrom"] == b["chrom"] and abs(a["start"] - b["start"]) < 1_000_000:
                    audit["fail_i_loc"] += 1
                    continue
                pass_i.append((gidx, mod, a, b, h))

            # Batch blastn on repeat-masked +-2 kb host flanks AND ERV bodies for all pass_i pairs
            needed = {}
            for _, _, a, b, _ in pass_i:
                needed[a["cid"]] = a
                needed[b["cid"]] = b

            flank_hit_pairs = set()
            body_id_by_pair = {}
            if needed:
                fl_fa = os.path.join(td, f"flanks_{prefix}.fa")
                bd_fa = os.path.join(td, f"bodies_{prefix}.fa")
                with open(fl_fa, "w") as ff, open(bd_fa, "w") as bf:
                    for cid, obj in needed.items():
                        lm, rm = _extract_masked_flanks(
                            fasta, obj["chrom"], obj["el_start"], obj["el_end"], obj["strand"],
                            all_rep_starts[obj["chrom"]], all_rep_ivs[obj["chrom"]]
                        )
                        if len(lm) - lm.count("N") >= 50:
                            ff.write(f">{cid}_L\n{lm}\n")
                        if len(rm) - rm.count("N") >= 50:
                            ff.write(f">{cid}_R\n{rm}\n")
                        sa, sb = _extract_body_seq(fasta, obj["chrom"], obj["fa"], obj["fb"])
                        if len(sa) >= 50:
                            bf.write(f">{cid}_A\n{sa}\n")
                        if len(sb) >= 50:
                            bf.write(f">{cid}_B\n{sb}\n")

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
                    for _, _, a, b, _ in pass_i:
                        pids = []
                        for suf in ("_A", "_B"):
                            h_ab = bd_hits.get((a["cid"] + suf, b["cid"] + suf)) or bd_hits.get((b["cid"] + suf, a["cid"] + suf))
                            if h_ab is not None:
                                pids.append((h_ab[1], h_ab[2]))
                        if pids:
                            body_id_by_pair[(a["cid"], b["cid"])] = sum(x * w for x, w in pids) / max(1, sum(w for _, w in pids))

            body_excess_records = []
            valid_edges = collections.defaultdict(list)  # (gidx, mod) -> list of (a, b, pid)
            for gidx, mod, a, b, h in pass_i:
                f_ii = (a["cid"], b["cid"]) in flank_hit_pairs
                obs_b = body_id_by_pair.get((a["cid"], b["cid"]))
                exp_b = _exp_indep_body_id(a["div_loc"], b["div_loc"])
                exc = round(obs_b - exp_b, 2) if obs_b is not None else None
                f_iii = (exc is not None and exc > body_tol)
                if exc is not None:
                    body_excess_records.append({
                        "model": mod, "c1": f"{a['chrom']}:{a['start']}", "c2": f"{b['chrom']}:{b['start']}",
                        "obs_body_id": round(obs_b, 2), "exp_body_id": round(exp_b, 2),
                        "excess": exc, "fail_ii_flank": f_ii, "fail_iii_body": f_iii, "ins_pid": h[1],
                    })
                if f_ii:
                    audit["fail_ii_flank"] += 1
                if f_iii:
                    audit["fail_iii_body"] += 1
                if not f_ii and not f_iii:
                    audit["pass_all"] += 1
                    valid_edges[(gidx, mod)].append((a, b, h[1]))

            body_excess_records.sort(key=lambda x: -x["excess"])
            audit["top10_body_excess"] = body_excess_records[:10]

            # Build maximal pairwise-independent homologous sets per (gidx, mod)
            keys = []
            for (gidx, mod), edges in sorted(valid_edges.items()):
                adj = collections.defaultdict(dict)
                nodes = {}
                for a, b, pid in edges:
                    adj[a["cid"]][b["cid"]] = pid
                    adj[b["cid"]][a["cid"]] = pid
                    nodes[a["cid"]] = a
                    nodes[b["cid"]] = b
                # Greedy maximal clique (every pair in indep_set is both homologous AND passes (i)+(ii)+(iii))
                order = sorted(nodes.keys(), key=lambda x: (-len(adj[x]), x))
                indep = []
                for nid in order:
                    if all(nid in adj[m] for m in indep):
                        indep.append(nid)
                if len(indep) >= H2B_MIN_LOCI:
                    comp = [nodes[x] for x in indep]
                    pids = [adj[indep[i]][indep[j]] for i in range(len(indep)) for j in range(i + 1, len(indep))]
                    gs_c = [x["g_coll"] for x in comp]
                    med_ce = int(round(float(np.median([x["ce"] for x in comp]))))
                    med_cs = int(round(float(np.median([x["cs"] for x in comp]))))
                    med_g = int(round(float(np.median(gs_c))))
                    keys.append({
                        "model": mod, "med_ce": med_ce, "med_cs": med_cs, "med_g": med_g,
                        "len_min": min(gs_c), "len_max": max(gs_c),
                        "n_loci": len(comp), "chroms": sorted({x["chrom"] for x in comp}),
                        "mean_pid": round(sum(pids) / max(1, len(pids)), 2),
                        "seqs": [x["seq"] for x in comp],
                    })
            return keys, audit

        same_keys, same_audit = eval_groups(same_groups, "S_")
        opp_keys, opp_audit = eval_groups(opp_groups, "O_")
        print(f"  [H2b] Same-strand homology keys: {len(same_keys)} (2-loci={sum(1 for k in same_keys if k['n_loci']==2)}, >=3-loci={sum(1 for k in same_keys if k['n_loci']>=3)}) | Audit: { {k: v for k, v in same_audit.items() if k != 'top10_body_excess'} }", flush=True)
        print(f"  [H2b] Null(c) opp-strand homology keys: {len(opp_keys)} | Audit: { {k: v for k, v in opp_audit.items() if k != 'top10_body_excess'} }", flush=True)

    fasta.close()

    # Write diagnostic consensus FASTA if requested
    if write_cons_fa:
        os.makedirs(os.path.dirname(os.path.abspath(write_cons_fa)), exist_ok=True)
        with open(write_cons_fa, "w") as fh:
            for k in sorted(same_keys, key=lambda x: (-x["n_loci"], x["model"], x["med_ce"])):
                cseq = build_majority_consensus(k["seqs"])
                hdr = f">{k['model']}_pos{k['med_ce']}_{k['med_cs']} model={k['model']} junction={k['med_ce']}..{k['med_cs']} n_loci={k['n_loci']} chroms={','.join(k['chroms'])} mean_pident={k['mean_pid']}"
                fh.write(f"{hdr}\n{cseq}\n")
        print(f"  [H2b] Wrote {len(same_keys)} consensus extensions to {write_cons_fa}", flush=True)

    summary = {
        "aligner": "blastn 2.16.0+ (-task blastn -dust no -soft_masking false -strand plus -evalue 1e-5)",
        "cov_min": H2B_COV_MIN,
        "flank_bp": H2B_FLANK_BP,
        "min_loci": H2B_MIN_LOCI,
        "id_thresh": id_thresh,
        "body_tol": body_tol,
        "body_null_stats": {"n": len(body_excess_null), "mean": b_mean, "sd": b_sd, "p95": body_tol, "p99": b_p99},
        "null_a": {"hits": sum(1 for x in null_a_pids if x >= id_thresh), "total": null_a_total, "rate_pct": round(100 * null_a_rate, 4)},
        "null_b": {"hits": sum(1 for x in null_b_pids if x >= id_thresh), "total": null_b_total, "rate_pct": round(100 * null_b_rate, 4)},
        "null_c_opp_keys": len(opp_keys),
        "same_audit": same_audit,
        "opp_audit": opp_audit,
        "n_keys_total": len(same_keys),
        "n_keys_2loci": sum(1 for k in same_keys if k["n_loci"] == 2),
        "n_keys_ge3loci": sum(1 for k in same_keys if k["n_loci"] >= 3),
        "keys": [{k: v for k, v in x.items() if k != "seqs"} for x in sorted(same_keys, key=lambda x: (-x["n_loci"], x["model"]))],
        "runtime_s": round(time.time() - t0, 1),
    }
    if audit_json:
        with open(audit_json, "w") as fh:
            json.dump(summary, fh, indent=2)
    return same_keys, summary


def merge_h2b_into_ev(ev, h2b_keys, id_thresh=60.0):
    """Merge H2b homology-established insertion keys into ev['recurrent_junctions'] and ev['ins_key_cons']."""
    rj = collections.defaultdict(list, {k: list(v) for k, v in ev.get("recurrent_junctions", {}).items()})
    ikc = dict(ev.get("ins_key_cons", {}))
    n_both = n_hom_only = 0
    for hk in h2b_keys:
        pair = (hk["model"], hk["model"])
        scale_h = round(max(0.0, 0.25 - 0.05 * (hk["n_loci"] - 2)), 3)
        cseq = hk.get("_cseq") or build_majority_consensus(hk["seqs"])
        merged = False
        for idx, rec in enumerate(rj[pair]):
            if rec[0] == "ins" and abs(rec[1] - hk["med_ce"]) <= 15 and abs(rec[2] - hk["med_cs"]) <= 15 and int(0.80 * hk.get("len_min", hk["med_g"])) <= rec[3] <= int(1.20 * hk.get("len_max", hk["med_g"])):
                rj[pair][idx] = ("ins", rec[1], rec[2], rec[3], min(rec[4], scale_h), max(rec[5], hk["n_loci"]), "both")
                ikc[("ins", pair[0], pair[1], rec[1], rec[2])] = (cseq, rec[3], float(id_thresh))
                merged = True
                n_both += 1
                break
        if not merged:
            rj[pair].append(("ins", hk["med_ce"], hk["med_cs"], hk["med_g"], scale_h, hk["n_loci"], "homology"))
            ikc[("ins", pair[0], pair[1], hk["med_ce"], hk["med_cs"])] = (cseq, hk["med_g"], float(id_thresh))
            n_hom_only += 1
    ev["recurrent_junctions"] = dict(rj)
    ev["ins_key_cons"] = ikc
    return n_both, n_hom_only


_SINGLE_HOM_CACHE = {}


def _excise_ne_for_gap(gs, ge, max_div, ne_starts, ne_list):
    if not ne_list or ge < gs:
        return []
    exc = []
    idx = bisect.bisect_left(ne_starts, gs - 50)
    n_ne = len(ne_list)
    while idx < n_ne:
        beg, end, _, _, div, ft, _, _, cov, _, is_mob, is_simp = ne_list[idx]
        if beg > ge + 50:
            break
        os_, oe_ = max(beg, gs), min(end, ge)
        if oe_ >= os_ and (oe_ - os_ + 1) / max(1, end - beg + 1) >= 0.75:
            if (is_mob and (div <= max_div + 6.0 or (cov >= 0.70 and div <= max_div + 10.0) or (ft in ("SINE", "Retroposon") and div <= 16.0))) or is_simp:
                exc.append((os_, oe_))
        idx += 1
    return _merge_ivs(exc)


def verify_ins_key_homology(chrom, frags_all, ne_list, ev_lite, fasta, tol=45):
    """Batch-verify BLASTN homology of candidate int_int seams on chrom against established ins_key_cons."""
    ikc = ev_lite.get("ins_key_cons")
    if not ikc or fasta is None:
        return {}
    by_pair = collections.defaultdict(list)
    for (kind, ma, mb, mce, mcs), (cseq, mg, thr) in ikc.items():
        by_pair[(ma, mb)].append((kind, mce, mcs, mg, thr, cseq))

    frags = [f for f in frags_all if not f["is_non_erv"]]
    ne_starts = [x[0] for x in ne_list] if ne_list else []
    queries = []
    key_seqs = {}
    for i in range(len(frags) - 1):
        fl = frags[i]
        if fl["part"] != "internal":
            continue
        for j in range(i + 1, min(len(frags), i + 7)):
            fr = frags[j]
            if fr["start"] - fl["end"] > 25000:
                break
            if fr["part"] != "internal" or fr["strand"] != fl["strand"]:
                continue
            if fl["eff_class"] != fr["eff_class"]:
                continue
            fa, fb = (fl, fr) if fl["strand"] == "+" else (fr, fl)
            afa, afb = fa.get("alt_frame"), fb.get("alt_frame")
            al = [(fa["frame_model"], fa["cons_end"])] + ([(afa[0], afa[2])] if afa else [])
            bl = [(fb["frame_model"], fb["cons_start"])] + ([(afb[0], afb[1])] if afb else [])
            matched = []
            for ma, cea in al:
                for mb, csb in bl:
                    for kd, mce, mcs, mg, thr, cseq in by_pair.get((ma, mb), ()):
                        if abs(cea - mce) <= tol and abs(csb - mcs) <= tol:
                            matched.append((kd, ma, mb, mce, mcs, mg, thr, cseq))
            if not matched:
                continue
            gs, ge = fl["end"] + 1, fr["start"] - 1
            if ge < gs:
                continue
            exm = _excise_ne_for_gap(gs, ge, max(fl["div"], fr["div"]), ne_starts, ne_list)
            g_coll = (ge - gs + 1) - sum(e - s + 1 for s, e in exm)
            matched = [m for m in matched if abs(g_coll - m[5]) <= max(20, int(0.20 * m[5]))]
            if not matched:
                continue
            seq = _extract_unannotated_gap_seq(fasta, chrom, gs, ge, fl["strand"], exm)
            if len(seq) < 200 or seq.count("N") > 0.10 * len(seq):
                continue
            qid = f"Q{len(queries)}"
            queries.append((qid, fa["fkey"], fb["fkey"], seq, matched))
            for kd, ma, mb, mce, mcs, mg, thr, cseq in matched:
                key_seqs[(kd, ma, mb, mce, mcs)] = cseq

    if not queries:
        return {}
    verified = {}
    with tempfile.TemporaryDirectory(prefix="f2_v_") as td:
        qfa, dfa = os.path.join(td, "q.fa"), os.path.join(td, "d.fa")
        k_to_id = {}
        with open(dfa, "w") as fh:
            for idx, (kk, cseq) in enumerate(key_seqs.items()):
                kid = f"K{idx}"
                k_to_id[kk] = kid
                fh.write(f">{kid}\n{cseq}\n")
        with open(qfa, "w") as fh:
            for qid, _, _, seq, _ in queries:
                fh.write(f">{qid}\n{seq}\n")
        tsv = run_blastn_pairs(qfa, dfa, td, tag="f2v", strand="plus")
        hits = parse_blastn_best_pair_cov_id(tsv, cov_min=H2B_COV_MIN)
        for qid, fka, fkb, _, matched in queries:
            for kd, ma, mb, mce, mcs, _, thr, _ in matched:
                h = hits.get((qid, k_to_id[(kd, ma, mb, mce, mcs)]))
                if h is not None and h[1] >= thr:
                    verified[(fka, fkb, kd, ma, mb, mce, mcs)] = h[1]
    return verified


def check_seam_hom_cached(fa, fb, ev, kind, ma, mb, med_ce, med_cs, fasta, chrom, ne_starts, ne_list):
    """Verify BLASTN homology of a candidate seam against established ins_key_cons (batch map or cached fallback)."""
    hom_map = ev.get("hom_verified_seams")
    if hom_map is not None:
        return (fa["fkey"], fb["fkey"], kind, ma, mb, med_ce, med_cs) in hom_map
    ikc = ev.get("ins_key_cons")
    if not ikc or fasta is None or not chrom:
        return False
    rec = ikc.get((kind, ma, mb, med_ce, med_cs))
    if rec is None:
        return False
    cseq, _, thr = rec
    ck = (id(fasta), chrom, fa["fkey"], fb["fkey"], fa["strand"], kind, ma, mb, med_ce, med_cs)
    if ck in _SINGLE_HOM_CACHE:
        return _SINGLE_HOM_CACHE[ck]
    gs, ge = (fa["end"] + 1, fb["start"] - 1) if fa["strand"] == "+" else (fb["end"] + 1, fa["start"] - 1)
    if ge < gs:
        _SINGLE_HOM_CACHE[ck] = False
        return False
    exm = _excise_ne_for_gap(gs, ge, max(fa["div"], fb["div"]), ne_starts, ne_list)
    seq = _extract_unannotated_gap_seq(fasta, chrom, gs, ge, fa["strand"], exm)
    if len(seq) < 200 or seq.count("N") > 0.10 * len(seq):
        _SINGLE_HOM_CACHE[ck] = False
        return False
    ok = False
    with tempfile.TemporaryDirectory(prefix="f2_1_") as td:
        qfa, dfa = os.path.join(td, "q.fa"), os.path.join(td, "d.fa")
        open(qfa, "w").write(f">Q0\n{seq}\n")
        open(dfa, "w").write(f">K0\n{cseq}\n")
        tsv = run_blastn_pairs(qfa, dfa, td, tag="f21", strand="plus")
        h = parse_blastn_best_pair_cov_id(tsv, cov_min=H2B_COV_MIN).get(("Q0", "K0"))
        ok = (h is not None and h[1] >= thr)
    _SINGLE_HOM_CACHE[ck] = ok
    return ok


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
    args = ap.parse_args()

    chroms = [c.strip() for c in args.chroms.split(",") if c.strip()]
    erv = pickle.load(open(args.erv_pkl, "rb"))
    ne = pickle.load(open(args.ne_pkl, "rb"))
    ev = pickle.load(open(args.ev_idx_in, "rb"))

    keys, summary = calibrate_and_learn_h2b(
        chroms, erv, ne, args.fasta,
        id_thresh_fixed=args.id_thresh, body_tol_fixed=args.body_tol,
        write_cons_fa=args.cons_fa_out, audit_json=args.audit_json,
    )
    n_both, n_hom = merge_h2b_into_ev(ev, keys, id_thresh=summary["id_thresh"])
    ev["h2b_meta"] = {"id_thresh": summary["id_thresh"], "body_tol": summary["body_tol"], "n_both": n_both, "n_hom_only": n_hom}
    with open(args.ev_idx_out, "wb") as fh:
        pickle.dump(ev, fh, protocol=pickle.HIGHEST_PROTOCOL)
    print(f"  [H2b] Merged into {args.ev_idx_out}: both={n_both}, homology_only={n_hom}", flush=True)


if __name__ == "__main__":
    main()
