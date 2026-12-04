#!/usr/bin/env python3
"""
v0.5.1 H5 (+H5-ext): Template transfer from already-solved pass-1 elements, with mandatory
tier inheritance and strict null calibration using minimap2 2.31-r1302 (-x asm20 -c).

- Targets (H5): unjoined same-strand pairs of adjacent elements (internal or LTR pieces of
  the same eff_class), post-peel gap 300..5000 bp, total span start(A)..end(B) <= 20 kb.
- Templates: all joined multi-fragment (>=2) elements from pass 1, any tier (T1..T4).
  Excludes self/overlapping and same-chrom < 1 Mb UNLESS H2b check (iii) confirms whole-element
  duplication (obs_body_id > JC_exp + body_tol -> marked is_dup=True, reported separately).
- Alignment: minimap2 -x asm20 -c --secondary=yes -N 20 -t 4 (plus exact CIGAR gap-alignment
  check): >= 80% of target region AND >= 80% of gap bases aligned (M/=/X, not skipped by I),
  both pieces map inside template on the predicted sides of >=1 joined template seam,
  identity >= null-calibrated id_thresh (all nulls <= 1.0%).
- Nulls: (f1) revcomp templates, (f2) chimeric templates, (f3) random-gap templates,
  (g) shuffled target gaps, (c) opposite-strand unjoined target pairs.
- Optional H5-ext: extends outer element boundaries up to 3 kb of post-peel unannotated flank
  when one colinear chain covers >=80% of terminal fragment and >=80% of flank (>=300 bp),
  verified against decoy templates (f), shuffled flanks (g), and opposite-strand flanks,
  plus diagnostic count of extensions overlapping a sense-strand ORF >= 780 nt.
"""

import argparse
import bisect
import collections
import json
import os
import pickle
import random
import re
import subprocess
import sys
import tempfile
import time
import numpy as np
import pandas as pd

V05_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(V05_DIR, "scripts"))
from seq_utils import IndexedFasta, revcomp
from learn_h2b_homology import _merge_ivs, _exp_indep_body_id
from learn_h4_cross_homology import longest_sense_orf

import shutil

MINIMAP2_BIN = os.environ.get("MINIMAP2_BIN") or shutil.which("minimap2") or "minimap2"
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
TIER_RANK = {"T1": 1, "T2": 2, "T3": 3, "T4": 4}


def _excise_ne_in_span(fasta, c, s, e, strand, ne_starts, ne_list, mdiv):
    """Extract [s, e] with Wave-0 mobile/simple insertions excised, sense-oriented, plus (excised_ivs, raw_len)."""
    raw = fasta.fetch(c, s, e)
    if not raw:
        return "", []
    exc = []
    if ne_list:
        idx = bisect.bisect_left(ne_starts, s - 50)
        while idx < len(ne_list):
            beg, end, st, rmid, div, ft, cls, rn, cov, rl, is_mob, is_simp = ne_list[idx]
            if beg > e + 50:
                break
            os_, oe_ = max(beg, s), min(end, e)
            if oe_ >= os_ and (oe_ - os_ + 1) / max(1, end - beg + 1) >= 0.75:
                if (is_mob and (div <= mdiv + 6.0 or (cov >= 0.70 and div <= mdiv + 10.0) or (ft in ("SINE", "Retroposon") and div <= 16.0))) or is_simp:
                    exc.append((os_, oe_))
            idx += 1
    excm = _merge_ivs(exc)
    if excm:
        kept = []
        cur = s
        for es, ee in excm:
            if es > cur:
                kept.append(raw[cur - s:es - s])
            cur = max(cur, ee + 1)
        if cur <= e:
            kept.append(raw[cur - s:])
        seq = "".join(kept)
    else:
        seq = raw
    return (revcomp(seq) if strand == "-" else seq), excm


def _rand_gc_seq(length, gc_frac, rng):
    p_gc = max(0.05, min(0.95, gc_frac))
    w = [0.5 * (1.0 - p_gc), 0.5 * p_gc, 0.5 * p_gc, 0.5 * (1.0 - p_gc)]
    return "".join(rng.choices("ACGT", weights=w, k=length))


def _cigar_aligned_in_qinterval(qstart, tstart, cigar, iv_s, iv_e):
    """
    Walk PAF CIGAR from (qstart, tstart) (0-based) and return:
      (aligned_bp_in_iv, t_start_of_iv, t_end_of_iv)
    Only M/=/X operations count as aligned bases inside [iv_s, iv_e).
    """
    qpos = qstart
    tpos = tstart
    aln_bp = 0
    ts_hit = None
    te_hit = None
    for n_s, op in CIGAR_RE.findall(cigar):
        ln = int(n_s)
        if op in ("M", "=", "X"):
            q0, q1 = qpos, qpos + ln
            ov0, ov1 = max(q0, iv_s), min(q1, iv_e)
            if ov1 > ov0:
                aln_bp += (ov1 - ov0)
                t0 = tpos + (ov0 - q0)
                t1 = tpos + (ov1 - q0)
                if ts_hit is None or t0 < ts_hit:
                    ts_hit = t0
                if te_hit is None or t1 > te_hit:
                    te_hit = t1
            qpos += ln
            tpos += ln
        elif op in ("I", "S"):
            qpos += ln
        elif op in ("D", "N"):
            tpos += ln
    return aln_bp, ts_hit, te_hit


def run_minimap2(target_fa, query_fa, td, tag, threads=4):
    paf = os.path.join(td, f"mm2_{tag}.paf")
    if os.path.getsize(target_fa) == 0 or os.path.getsize(query_fa) == 0:
        open(paf, "w").close()
        return paf
    subprocess.run([
        MINIMAP2_BIN, "-x", "asm20", "-k", "13", "-w", "5", "-c", "--secondary=yes", "-N", "20",
        "-t", str(threads), target_fa, query_fa,
    ], stdout=open(paf, "w"), stderr=subprocess.DEVNULL, check=True)
    return paf


def parse_paf_h5_matches(paf_path, q_meta, t_meta, id_thresh=0.0, body_tol=15.0, same_strand_check=True):
    """
    Parse PAF and return list of candidate match dicts passing geometry & seam correspondence
    (identity filtered by id_thresh; when id_thresh==0 returns all geometric hits for calibration).
    """
    best_by_q = {}
    with open(paf_path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            qid, qlen, qs, qe, st, tid, tlen, ts, te, nmatch, alen = (
                p[0], int(p[1]), int(p[2]), int(p[3]), p[4],
                p[5], int(p[6]), int(p[7]), int(p[8]), int(p[9]), int(p[10])
            )
            if same_strand_check and st != "+":
                continue
            qm = q_meta.get(qid)
            tm = t_meta.get(tid)
            if qm is None or tm is None:
                continue
            if qm["eff_class"] != tm["eff_class"]:
                continue
            # Never self or overlapping
            if tm["chrom"] == qm["chrom"] and not (tm["end"] < qm["start"] or tm["start"] > qm["end"]):
                continue
            q_cov = (qe - qs) / max(1, qlen)
            if q_cov < 0.80:
                continue
            pid = 100.0 * nmatch / max(1, alen)
            if pid < id_thresh:
                continue
            cigar = ""
            for tok in p[12:]:
                if tok.startswith("cg:Z:"):
                    cigar = tok[5:]
                    break
            if not cigar:
                continue
            # Check >=80% of gap aligned (M/=/X) AND both pieces A and B map inside template
            gap_s, gap_e = qm["gap_s"], qm["gap_e"]
            gap_len = max(1, gap_e - gap_s)
            g_aln, g_ts, g_te = _cigar_aligned_in_qinterval(qs, ts, cigar, gap_s, gap_e)
            if g_aln / gap_len < 0.80:
                continue
            a_aln, a_ts, a_te = _cigar_aligned_in_qinterval(qs, ts, cigar, 0, gap_s)
            b_aln, b_ts, b_te = _cigar_aligned_in_qinterval(qs, ts, cigar, gap_e, qlen)
            if a_ts is None or b_ts is None:
                continue
            if a_aln < min(50, int(0.5 * gap_s)) or b_aln < min(50, int(0.5 * (qlen - gap_e))):
                continue
            if a_te > b_ts + 150:
                continue
            # Target's two pieces must span across >=1 joined seam of template
            seam_cuts = tm.get("seam_cuts", ())
            if seam_cuts and not any(a_ts < cut < b_te for cut in seam_cuts):
                continue
            # Proximity / duplication check: within 1 Mb on same chrom allowed ONLY if whole-element dup (iii)
            is_dup = False
            exp_id = _exp_indep_body_id(qm["div"], tm["div"])
            if tm["chrom"] == qm["chrom"] and abs(tm["start"] - qm["start"]) < 1_000_000:
                if pid > exp_id + body_tol:
                    is_dup = True
                else:
                    continue
            else:
                if pid > exp_id + body_tol:
                    is_dup = True

            # Prefer best tier (T1<T2<T3<T4), then highest identity
            rank_key = (-TIER_RANK.get(tm["tier"], 4), pid, q_cov)
            prev = best_by_q.get(qid)
            if prev is None or rank_key > prev[0]:
                best_by_q[qid] = (rank_key, {
                    "qid": qid, "fa_key": qm["fa_key"], "fb_key": qm["fb_key"],
                    "chrom": qm["chrom"], "strand": qm["strand"], "g_coll": qm["g_coll"],
                    "tpl_id": tid, "tpl_tier": tm["tier"], "tpl_chrom": tm["chrom"],
                    "pident": round(pid, 2), "q_cov": round(q_cov, 4),
                    "gap_cov": round(g_aln / gap_len, 4), "is_dup": is_dup,
                    "exp_id": round(exp_id, 2),
                })
    return {k: v[1] for k, v in best_by_q.items()}


def build_templates_and_targets(chroms, pass1_dir, erv_by_chrom, ne_by_chrom, fasta,
                                tpl_chroms=None, tgt_chroms=None, same_strand=True):
    """Build pass-1 templates (>=2 frags) and unjoined adjacent targets (300..5000 bp gap, <=20 kb total)."""
    tpl_set = set(tpl_chroms if tpl_chroms is not None else chroms)
    tgt_set = set(tgt_chroms if tgt_chroms is not None else chroms)
    els = pd.read_csv(os.path.join(pass1_dir, "elements.tsv"), sep="\t")
    mem = pd.read_csv(os.path.join(pass1_dir, "membership.tsv"), sep="\t")
    fkm = {f["fkey"]: f for c in chroms for f in erv_by_chrom.get(c, [])}

    efrags = collections.defaultdict(list)
    for r in mem.itertuples(index=False):
        if r.fragment_key in fkm:
            efrags[r.element_id].append(fkm[r.fragment_key])

    ne_starts_by_c = {c: [x[0] for x in ne_by_chrom.get(c, [])] for c in chroms}

    # 1. Templates: all multi-fragment (>=2) joined elements on tpl_set
    templates = {}
    for r in els.itertuples(index=False):
        if r.chrom not in tpl_set or r.n_fragments < 2:
            continue
        if r.end - r.start + 1 > 25000:
            continue
        frs = efrags.get(r.element_id, [])
        if len(frs) < 2:
            continue
        frs = sorted(frs, key=lambda f: f["start"] if r.strand == "+" else -f["end"])
        mdiv = max(f["div"] for f in frs)
        wdiv = sum(f["div"] * (f["end"] - f["start"] + 1) for f in frs) / max(1, sum(f["end"] - f["start"] + 1 for f in frs))
        seq, excm = _excise_ne_in_span(fasta, r.chrom, r.start, r.end, r.strand, ne_starts_by_c[r.chrom], ne_by_chrom.get(r.chrom, []), mdiv)
        if len(seq) < 300 or seq.count("N") > 0.10 * len(seq):
            continue
        # Map each internal seam boundary to sense-oriented excised coordinates (approx cut offsets)
        seam_cuts = []
        for fa_, fb_ in zip(frs[:-1], frs[1:]):
            mid = (fa_["end"] + fb_["start"]) // 2 if r.strand == "+" else (fb_["end"] + fa_["start"]) // 2
            # Compute excised offset from start (if +) or end (if -)
            if r.strand == "+":
                ex_before = sum(max(0, min(ee, mid) - es + 1) for es, ee in excm if es <= mid)
                off = max(1, min(len(seq) - 1, (mid - r.start) - ex_before))
            else:
                ex_after = sum(max(0, ee - max(es, mid) + 1) for es, ee in excm if ee >= mid)
                off = max(1, min(len(seq) - 1, (r.end - mid) - ex_after))
            seam_cuts.append(off)
        templates[r.element_id] = {
            "tpl_id": r.element_id, "chrom": r.chrom, "start": int(r.start), "end": int(r.end),
            "strand": r.strand, "tier": r.tier, "structure": r.structure,
            "eff_class": frs[0]["eff_class"], "div": round(wdiv, 2),
            "seam_cuts": tuple(sorted(seam_cuts)), "seq": seq,
        }

    # 2. Targets: unjoined adjacent elements (same class, post-peel gap 300..5000 bp, total span <= 20 kb)
    targets = {}
    tid_cnt = 0
    sub_els = els[els["chrom"].isin(tgt_set)].copy()
    if same_strand:
        groups = [(c, st, g) for (c, st), g in sub_els.groupby(["chrom", "strand"])]
    else:
        # Opposite-strand Null (c): sort all elements on chrom together and pair adjacent opposite-strand same-class
        groups = [(c, "BOTH", g) for c, g in sub_els.groupby("chrom")]

    for c, st_g, grp in groups:
        grp = grp.sort_values("start" if st_g != "-" else "end", ascending=(st_g != "-"))
        rows = list(grp.itertuples(index=False))
        ne_s = ne_starts_by_c[c]
        ne_l = ne_by_chrom.get(c, [])
        for i in range(len(rows) - 1):
            ea, eb = rows[i], rows[i + 1]
            if not same_strand and ea.strand == eb.strand:
                continue
            use_st = ea.strand
            fas = sorted(efrags.get(ea.element_id, []), key=lambda f: f["start"] if use_st == "+" else -f["end"])
            fbs = sorted(efrags.get(eb.element_id, []), key=lambda f: f["start"] if use_st == "+" else -f["end"])
            if not fas or not fbs:
                continue
            fa, fb = fas[-1], fbs[0]
            if fa["eff_class"] != fb["eff_class"]:
                continue
            if use_st == "+":
                gs, ge = fa["end"] + 1, fb["start"] - 1
                sp_s, sp_e = fa["start"], fb["end"]
            else:
                gs, ge = fb["end"] + 1, fa["start"] - 1
                sp_s, sp_e = fb["start"], fa["end"]
            if ge < gs or (sp_e - sp_s + 1) > 20000:
                continue
            mdiv = max(fa["div"], fb["div"])
            gap_seq, _ = _excise_ne_in_span(fasta, c, gs, ge, use_st, ne_s, ne_l, mdiv)
            g_coll = len(gap_seq)
            if g_coll < 300 or g_coll > 5000:
                continue
            sa_seq = fasta.fetch(c, fa["start"], fa["end"])
            sb_seq = fasta.fetch(c, fb["start"], fb["end"])
            if use_st == "-":
                sa_seq, sb_seq = revcomp(sa_seq), revcomp(sb_seq)
            full_seq = sa_seq + gap_seq + sb_seq
            if len(full_seq) < 400 or full_seq.count("N") > 0.10 * len(full_seq):
                continue
            tid_cnt += 1
            qid = f"Q{tid_cnt}"
            la, lb = len(sa_seq), len(sb_seq)
            wdiv = (fa["div"] * la + fb["div"] * lb) / max(1, la + lb)
            targets[qid] = {
                "qid": qid, "fa_key": fa["fkey"], "fb_key": fb["fkey"],
                "elem_a": ea.element_id, "elem_b": eb.element_id,
                "chrom": c, "start": sp_s, "end": sp_e, "strand": use_st,
                "eff_class": fa["eff_class"], "div": round(wdiv, 2),
                "g_coll": g_coll, "gap_s": len(sa_seq), "gap_e": len(sa_seq) + len(gap_seq),
                "seq": full_seq, "sa_seq": sa_seq, "gap_seq": gap_seq, "sb_seq": sb_seq,
            }
    return templates, targets


def run_h5_ext(chroms, pass1_dir, erv_by_chrom, ne_by_chrom, fasta, templates, id_thresh, td, threads=4):
    """H5-ext: align up to 3 kb post-peel unannotated outer flank + terminal fragment against templates + nulls."""
    els = pd.read_csv(os.path.join(pass1_dir, "elements.tsv"), sep="\t")
    mem = pd.read_csv(os.path.join(pass1_dir, "membership.tsv"), sep="\t")
    fkm = {f["fkey"]: f for c in chroms for f in erv_by_chrom.get(c, [])}
    efrags = collections.defaultdict(list)
    for r in mem.itertuples(index=False):
        if r.fragment_key in fkm:
            efrags[r.element_id].append(fkm[r.fragment_key])

    # Build sorted all-ERV spans per chrom to stop outer flank at neighbouring ERV
    all_erv_ivs = {}
    all_erv_sts = {}
    ne_starts_by_c = {c: [x[0] for x in ne_by_chrom.get(c, [])] for c in chroms}
    for c in chroms:
        ivs = sorted((f["start"], f["end"]) for f in erv_by_chrom.get(c, []))
        all_erv_ivs[c] = ivs
        all_erv_sts[c] = [x[0] for x in ivs]

    # Sample/build outer flank queries for all internal-bearing elements (and incomplete proviruses)
    rng = random.Random(101)
    q_meta = {}
    qid_n = 0
    ext_fa = os.path.join(td, "h5ext_q.fa")
    shuf_fa = os.path.join(td, "h5ext_shuf.fa")
    opp_fa = os.path.join(td, "h5ext_opp.fa")
    with open(ext_fa, "w") as f_q, open(shuf_fa, "w") as f_s, open(opp_fa, "w") as f_o:
        for r in els.itertuples(index=False):
            if r.chrom not in all_erv_ivs or r.structure == "solo_LTR":
                continue
            frs = sorted(efrags.get(r.element_id, []), key=lambda f: f["start"] if r.strand == "+" else -f["end"])
            if not frs:
                continue
            c = r.chrom
            clen = fasta.chrom_len(c)
            ne_s, ne_l = ne_starts_by_c[c], ne_by_chrom.get(c, [])
            for side, tf in (("5p", frs[0]), ("3p", frs[-1])):
                if tf["part"] == "LTR":
                    continue  # already capped by an LTR on this end
                # Genomic side of flank
                is_left = (side == "5p" and r.strand == "+") or (side == "3p" and r.strand == "-")
                if is_left:
                    fs, fe = max(1, tf["start"] - 3000), tf["start"] - 1
                    # Clip at any neighbouring ERV
                    idx = bisect.bisect_left(all_erv_sts[c], fs - 5000)
                    while idx < len(all_erv_ivs[c]) and all_erv_ivs[c][idx][0] <= fe:
                        es_, ee_ = all_erv_ivs[c][idx]
                        if ee_ < tf["start"] and ee_ >= fs:
                            fs = max(fs, ee_ + 1)
                        idx += 1
                else:
                    fs, fe = tf["end"] + 1, min(clen, tf["end"] + 3000)
                    idx = bisect.bisect_left(all_erv_sts[c], fs)
                    if idx < len(all_erv_ivs[c]) and all_erv_ivs[c][idx][0] <= fe:
                        fe = min(fe, all_erv_ivs[c][idx][0] - 1)
                if fe - fs + 1 < 300:
                    continue
                flk_seq, _ = _excise_ne_in_span(fasta, c, fs, fe, r.strand, ne_s, ne_l, tf["div"])
                if len(flk_seq) < 300 or flk_seq.count("N") > 0.10 * len(flk_seq):
                    continue
                t_seq = fasta.fetch(c, tf["start"], tf["end"])
                if r.strand == "-":
                    t_seq = revcomp(t_seq)
                if len(t_seq) < 150 or t_seq.count("N") > 0.10 * len(t_seq):
                    continue
                if len(t_seq) > 2500:
                    t_seq = t_seq[:2500] if side == "5p" else t_seq[-2500:]
                qid_n += 1
                qid = f"E{qid_n}"
                if side == "5p":
                    full = flk_seq + t_seq
                    flk_s, flk_e = 0, len(flk_seq)
                    tf_s, tf_e = len(flk_seq), len(full)
                else:
                    full = t_seq + flk_seq
                    tf_s, tf_e = 0, len(t_seq)
                    flk_s, flk_e = len(t_seq), len(full)
                gc_f = (flk_seq.count("G") + flk_seq.count("C")) / max(1, len(flk_seq))
                rnd_flk = _rand_gc_seq(len(flk_seq), gc_f, rng)
                shuf = (rnd_flk + t_seq) if side == "5p" else (t_seq + rnd_flk)
                opp_flk = revcomp(flk_seq)
                opp = (opp_flk + t_seq) if side == "5p" else (t_seq + opp_flk)
                q_meta[qid] = {
                    "elem_id": r.element_id, "chrom": c, "start": min(tf["start"], fs), "end": max(tf["end"], fe),
                    "strand": r.strand, "side": side, "eff_class": tf["eff_class"], "tier": r.tier,
                    "flk_s": flk_s, "flk_e": flk_e, "tf_s": tf_s, "tf_e": tf_e, "flk_seq": flk_seq,
                }
                f_q.write(f">{qid}\n{full}\n")
                f_s.write(f">{qid}\n{shuf}\n")
                f_o.write(f">{qid}\n{opp}\n")

    tpl_fa = os.path.join(td, "tpl_real.fa")
    decoy_fa = os.path.join(td, "tpl_decoy.fa")

    def eval_ext_paf(paf_p, t_map):
        hits = {}
        with open(paf_p) as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) < 12 or p[4] != "+":
                    continue
                qid, qlen, qs, qe, tid, ts, nmatch, alen = p[0], int(p[1]), int(p[2]), int(p[3]), p[5], int(p[7]), int(p[9]), int(p[10])
                qm, tm = q_meta.get(qid), t_map.get(tid)
                if not qm or not tm or qm["eff_class"] != tm["eff_class"]:
                    continue
                if tm.get("chrom") == qm["chrom"] and not (tm["end"] < qm["start"] or tm["start"] > qm["end"]):
                    continue
                pid = 100.0 * nmatch / max(1, alen)
                if pid < id_thresh:
                    continue
                cigar = next((tok[5:] for tok in p[12:] if tok.startswith("cg:Z:")), "")
                if not cigar:
                    continue
                tf_aln, _, _ = _cigar_aligned_in_qinterval(qs, ts, cigar, qm["tf_s"], qm["tf_e"])
                flk_aln, _, _ = _cigar_aligned_in_qinterval(qs, ts, cigar, qm["flk_s"], qm["flk_e"])
                tf_len = max(1, qm["tf_e"] - qm["tf_s"])
                if tf_aln / tf_len >= 0.80 and flk_aln >= 300:
                    prev = hits.get(qid)
                    if prev is None or flk_aln > prev["flk_aln"]:
                        hits[qid] = {"elem_id": qm["elem_id"], "side": qm["side"], "tpl_id": tid, "tpl_tier": tm["tier"], "flk_aln": flk_aln, "pident": round(pid, 2), "flk_seq": qm["flk_seq"]}
        return hits

    p_real = run_minimap2(tpl_fa, ext_fa, td, "ext_real", threads=threads)
    p_shuf = run_minimap2(tpl_fa, shuf_fa, td, "ext_shuf", threads=threads)
    p_opp = run_minimap2(tpl_fa, opp_fa, td, "ext_opp", threads=threads)
    p_dec = run_minimap2(decoy_fa, ext_fa, td, "ext_dec", threads=threads)

    h_real = eval_ext_paf(p_real, templates)
    h_shuf = eval_ext_paf(p_shuf, templates)
    h_opp = eval_ext_paf(p_opp, templates)
    dec_meta = {k + "_RC": dict(v) for k, v in templates.items()}
    h_dec = eval_ext_paf(p_dec, dec_meta)

    n_orf780 = sum(1 for v in h_real.values() if longest_sense_orf(v["flk_seq"])[1] >= 780)
    bp_added = sum(v["flk_aln"] for v in h_real.values())
    return {
        "n_queries": len(q_meta),
        "n_extensions": len(h_real),
        "bp_added": bp_added,
        "n_orf_ge780_diag": n_orf780,
        "null_g_shuffled_flank": {"hits": len(h_shuf), "rate_pct": round(100 * len(h_shuf) / max(1, len(q_meta)), 4)},
        "null_opp_flank": {"hits": len(h_opp), "rate_pct": round(100 * len(h_opp) / max(1, len(q_meta)), 4)},
        "null_f_decoy_tpl": {"hits": len(h_dec), "rate_pct": round(100 * len(h_dec) / max(1, len(q_meta)), 4)},
        "by_tpl_tier": dict(collections.Counter(v["tpl_tier"] for v in h_real.values())),
        "extensions": [{k: v for k, v in x.items() if k != "flk_seq"} for x in h_real.values()],
    }


def calibrate_and_learn_h5(chroms, pass1_dir, erv_by_chrom, ne_by_chrom, fasta_path,
                           body_tol=15.0, threads=4, run_ext=False, audit_json="",
                           tpl_chroms=None, tgt_chroms=None):
    t0 = time.time()
    fasta = IndexedFasta(fasta_path)
    rng = random.Random(42)

    templates, targets = build_templates_and_targets(
        chroms, pass1_dir, erv_by_chrom, ne_by_chrom, fasta,
        tpl_chroms=tpl_chroms, tgt_chroms=tgt_chroms, same_strand=True
    )
    _, opp_targets = build_templates_and_targets(
        chroms, pass1_dir, erv_by_chrom, ne_by_chrom, fasta,
        tpl_chroms=tpl_chroms, tgt_chroms=tgt_chroms, same_strand=False
    )
    print(f"  [H5] Templates: {len(templates)} | Same targets: {len(targets)} | Opp targets: {len(opp_targets)}", flush=True)

    with tempfile.TemporaryDirectory(prefix="h5_mm2_") as td:
        tpl_fa = os.path.join(td, "tpl_real.fa")
        rc_fa = os.path.join(td, "tpl_decoy.fa")
        chim_fa = os.path.join(td, "tpl_chim.fa")
        rgap_fa = os.path.join(td, "tpl_rgap.fa")
        q_fa = os.path.join(td, "q_same.fa")
        q_shuf_fa = os.path.join(td, "q_shuf.fa")
        q_opp_fa = os.path.join(td, "q_opp.fa")

        by_cls = collections.defaultdict(list)
        with open(tpl_fa, "w") as ft, open(rc_fa, "w") as frc, open(rgap_fa, "w") as frg:
            for tid, tm in templates.items():
                by_cls[tm["eff_class"]].append(tm)
                ft.write(f">{tid}\n{tm['seq']}\n")
                frc.write(f">{tid}_RC\n{revcomp(tm['seq'])}\n")
                # Null (f3): replace a 1 kb window around EVERY joined seam cut with GC-matched random DNA
                s_arr = list(tm["seq"])
                cuts = tm["seam_cuts"] if tm["seam_cuts"] else (len(s_arr) // 2,)
                for cut in cuts:
                    r0, r1 = max(0, cut - 500), min(len(s_arr), cut + 500)
                    seg = "".join(s_arr[r0:r1])
                    gc = (seg.count("G") + seg.count("C")) / max(1, len(seg))
                    s_arr[r0:r1] = list(_rand_gc_seq(r1 - r0, gc, rng))
                frg.write(f">{tid}_RG\n{''.join(s_arr)}\n")

        # Null (f2): 2,000 chimeric templates concatenating two unrelated elements of the same class at a joined seam
        chim_meta = {}
        with open(chim_fa, "w") as fc:
            cid_n = 0
            for cls, lst in by_cls.items():
                if len(lst) < 2:
                    continue
                n_ch = min(600, len(lst))
                for _ in range(n_ch):
                    a, b = rng.sample(lst, 2)
                    if a["chrom"] == b["chrom"] and abs(a["start"] - b["start"]) < 1_000_000:
                        continue
                    ca = a["seam_cuts"][0] if a["seam_cuts"] else len(a["seq"]) // 2
                    cb = b["seam_cuts"][0] if b["seam_cuts"] else len(b["seq"]) // 2
                    cseq = a["seq"][:ca] + b["seq"][cb:]
                    if len(cseq) < 400:
                        continue
                    cid_n += 1
                    cid = f"CHIM_{cid_n}"
                    chim_meta[cid] = {"tpl_id": cid, "chrom": "CHIM", "start": 0, "end": 0, "tier": "T3", "eff_class": cls, "div": 0.5 * (a["div"] + b["div"]), "seam_cuts": (ca,)}
                    fc.write(f">{cid}\n{cseq}\n")

        with open(q_fa, "w") as fq, open(q_shuf_fa, "w") as fqs:
            for qid, qm in targets.items():
                fq.write(f">{qid}\n{qm['seq']}\n")
                gc = (qm["gap_seq"].count("G") + qm["gap_seq"].count("C")) / max(1, len(qm["gap_seq"]))
                fqs.write(f">{qid}\n{qm['sa_seq'] + _rand_gc_seq(len(qm['gap_seq']), gc, rng) + qm['sb_seq']}\n")
        with open(q_opp_fa, "w") as fqo:
            for qid, qm in opp_targets.items():
                fqo.write(f">{qid}\n{qm['seq']}\n")

        # Run minimap2 for real + all nulls
        p_real = run_minimap2(tpl_fa, q_fa, td, "real", threads=threads)
        p_rc = run_minimap2(rc_fa, q_fa, td, "rc", threads=threads)
        p_chim = run_minimap2(chim_fa, q_fa, td, "chim", threads=threads)
        p_rgap = run_minimap2(rgap_fa, q_fa, td, "rgap", threads=threads)
        p_shuf = run_minimap2(tpl_fa, q_shuf_fa, td, "shuf", threads=threads)
        p_opp = run_minimap2(tpl_fa, q_opp_fa, td, "opp", threads=threads)

        rc_meta = {k + "_RC": dict(v) for k, v in templates.items()}
        rg_meta = {k + "_RG": dict(v) for k, v in templates.items()}

        raw_rc = parse_paf_h5_matches(p_rc, targets, rc_meta, id_thresh=0.0, body_tol=body_tol)
        raw_chim = parse_paf_h5_matches(p_chim, targets, chim_meta, id_thresh=0.0, body_tol=body_tol)
        raw_rgap = parse_paf_h5_matches(p_rgap, targets, rg_meta, id_thresh=0.0, body_tol=body_tol)
        raw_shuf = parse_paf_h5_matches(p_shuf, targets, templates, id_thresh=0.0, body_tol=body_tol)

        n_q = max(1, len(targets))
        id_thresh = 95.0
        for thr in [65.0 + 0.5 * k for k in range(61)]:
            r_rc = sum(1 for v in raw_rc.values() if v["pident"] >= thr) / n_q
            r_ch = sum(1 for v in raw_chim.values() if v["pident"] >= thr) / n_q
            r_rg = sum(1 for v in raw_rgap.values() if v["pident"] >= thr) / n_q
            r_sh = sum(1 for v in raw_shuf.values() if v["pident"] >= thr) / n_q
            if max(r_rc, r_ch, r_rg, r_sh) <= 0.01:
                id_thresh = thr
                break

        m_real = parse_paf_h5_matches(p_real, targets, templates, id_thresh=id_thresh, body_tol=body_tol)
        m_opp = parse_paf_h5_matches(p_opp, opp_targets, templates, id_thresh=id_thresh, body_tol=body_tol)

        n_rc = sum(1 for v in raw_rc.values() if v["pident"] >= id_thresh)
        n_ch = sum(1 for v in raw_chim.values() if v["pident"] >= id_thresh)
        n_rg = sum(1 for v in raw_rgap.values() if v["pident"] >= id_thresh)
        n_sh = sum(1 for v in raw_shuf.values() if v["pident"] >= id_thresh)

        by_tier_s = collections.Counter(v["tpl_tier"] for v in m_real.values())
        by_tier_o = collections.Counter(v["tpl_tier"] for v in m_opp.values())
        n_dup_s = sum(1 for v in m_real.values() if v["is_dup"])
        n_dup_o = sum(1 for v in m_opp.values() if v["is_dup"])

        print(f"  [H5 Calib] id_thresh={id_thresh:.1f}% | Nulls: rc={n_rc}/{len(targets)}, chim={n_ch}/{len(targets)}, rgap={n_rg}/{len(targets)}, shuf={n_sh}/{len(targets)}", flush=True)
        print(f"  [H5 Matches] Same={len(m_real)} (by_tier={dict(by_tier_s)}, dup={n_dup_s}) | Opp={len(m_opp)} (by_tier={dict(by_tier_o)}, dup={n_dup_o})", flush=True)

        ext_summary = None
        if run_ext:
            ext_summary = run_h5_ext(chroms, pass1_dir, erv_by_chrom, ne_by_chrom, fasta, templates, id_thresh, td, threads=threads)
            print(f"  [H5-ext] queries={ext_summary['n_queries']}, extensions={ext_summary['n_extensions']}, bp_added={ext_summary['bp_added']}, orf>=780={ext_summary['n_orf_ge780_diag']} | nulls: shuf={ext_summary['null_g_shuffled_flank']['hits']}, opp={ext_summary['null_opp_flank']['hits']}, dec={ext_summary['null_f_decoy_tpl']['hits']}", flush=True)

    fasta.close()

    # Stratum summary: T1/T2 vs T3/T4
    s_t12 = by_tier_s["T1"] + by_tier_s["T2"]
    o_t12 = by_tier_o["T1"] + by_tier_o["T2"]
    s_t34 = by_tier_s["T3"] + by_tier_s["T4"]
    o_t34 = by_tier_o["T3"] + by_tier_o["T4"]
    summary = {
        "aligner": "minimap2 2.31-r1302 (-x asm20 -k 13 -w 5 -c --secondary=yes -N 20)",
        "id_thresh": id_thresh, "body_tol": body_tol,
        "n_templates": len(templates), "n_targets_same": len(targets), "n_targets_opp": len(opp_targets),
        "null_f1_revcomp": {"hits": n_rc, "total": len(targets), "rate_pct": round(100 * n_rc / n_q, 4)},
        "null_f2_chimeric": {"hits": n_ch, "total": len(targets), "rate_pct": round(100 * n_ch / n_q, 4)},
        "null_f3_randgap": {"hits": n_rg, "total": len(targets), "rate_pct": round(100 * n_rg / n_q, 4)},
        "null_g_shuffled_gap": {"hits": n_sh, "total": len(targets), "rate_pct": round(100 * n_sh / n_q, 4)},
        "same_total": len(m_real), "opp_total": len(m_opp),
        "same_by_tier": dict(by_tier_s), "opp_by_tier": dict(by_tier_o),
        "stratum_T1T2": {"same": s_t12, "opp": o_t12, "opp_rate_pct": round(100 * o_t12 / max(1, s_t12), 2)},
        "stratum_T3T4": {"same": s_t34, "opp": o_t34, "opp_rate_pct": round(100 * o_t34 / max(1, s_t34), 2)},
        "dup_cases": {"same": n_dup_s, "opp": n_dup_o},
        "h5_ext": {k: v for k, v in ext_summary.items() if k != "extensions"} if ext_summary else None,
        "runtime_s": round(time.time() - t0, 1),
    }
    if audit_json:
        with open(audit_json, "w") as fh:
            json.dump(summary, fh, indent=2)
    return m_real, m_opp, ext_summary, summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chroms", required=True)
    ap.add_argument("--pass1-dir", required=True)
    ap.add_argument("--erv-pkl", required=True)
    ap.add_argument("--ne-pkl", required=True)
    ap.add_argument("--ev-idx-in", required=True)
    ap.add_argument("--ev-idx-out", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--body-tol", type=float, default=15.0)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--allow-t34", action="store_true")
    ap.add_argument("--run-ext", action="store_true")
    ap.add_argument("--audit-json", default="")
    args = ap.parse_args()

    chroms = [c.strip() for c in args.chroms.split(",") if c.strip()]
    erv = pickle.load(open(args.erv_pkl, "rb"))
    ne = pickle.load(open(args.ne_pkl, "rb"))
    ev = pickle.load(open(args.ev_idx_in, "rb"))

    m_real, _, ext_sum, summary = calibrate_and_learn_h5(
        chroms, args.pass1_dir, erv, ne, args.fasta,
        body_tol=args.body_tol, threads=args.threads, run_ext=args.run_ext, audit_json=args.audit_json,
    )
    allowed = {"T1", "T2", "T3", "T4"} if args.allow_t34 else {"T1", "T2"}
    h5_map = {}
    for m in m_real.values():
        if m["tpl_tier"] in allowed:
            h5_map[(m["fa_key"], m["fb_key"])] = (m["tpl_id"], m["tpl_tier"], m["is_dup"], m["pident"])
    ev["h5_templates"] = h5_map
    ev["h5_meta"] = {"id_thresh": summary["id_thresh"], "n_matches": len(h5_map), "allowed_tiers": sorted(allowed)}
    if ext_sum is not None:
        ev["h5_ext_map"] = { (e["elem_id"], e["side"]): (e["tpl_id"], e["tpl_tier"], e["flk_aln"], e["pident"]) for e in ext_sum["extensions"] if e["tpl_tier"] in allowed }
    with open(args.ev_idx_out, "wb") as fh:
        pickle.dump(ev, fh, protocol=pickle.HIGHEST_PROTOCOL)
    print(f"  [H5] Wrote {len(h5_map)} template matches (tiers={sorted(allowed)}) into {args.ev_idx_out}", flush=True)


if __name__ == "__main__":
    main()
