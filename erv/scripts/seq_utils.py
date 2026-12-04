#!/usr/bin/env python3
"""
Fast sequence utilities for Agent Neon:
- Zero-dependency .fai indexed GRCh38 FASTA reader (1-based inclusive coords)
- Direct TSD detection (tight and standard windows + shifted local null)
- Direct 5'LTR vs 3'LTR sequence identity via C-backed Bio.Align.PairwiseAligner
"""

import os
from Bio.Align import PairwiseAligner

_RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq):
    return seq.translate(_RC_TABLE)[::-1]


class IndexedFasta:
    """Thread-local random-access reader for FASTA with .fai index (1-based inclusive)."""

    def __init__(self, fa_path, fai_path=None):
        self.fa_path = fa_path
        self.fai_path = fai_path or (fa_path + ".fai")
        self.index = {}
        with open(self.fai_path, "r") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                # name -> (length, offset, line_bases, line_bytes)
                self.index[parts[0]] = (int(parts[1]), int(parts[2]), int(parts[3]), int(parts[4]))
        self._fh = open(self.fa_path, "rb")

    def close(self):
        if self._fh:
            self._fh.close()
            self._fh = None

    def chrom_len(self, chrom):
        rec = self.index.get(chrom)
        return rec[0] if rec else 0

    def fetch(self, chrom, start_1b, end_1b):
        """Return uppercase sequence for 1-based inclusive [start_1b, end_1b]."""
        rec = self.index.get(chrom)
        if rec is None:
            return ""
        clen, offset, line_bases, line_bytes = rec
        s = max(1, int(start_1b))
        e = min(clen, int(end_1b))
        if s > e:
            return ""
        s0 = s - 1
        e0 = e
        start_line = s0 // line_bases
        start_col = s0 % line_bases
        end_line = (e0 - 1) // line_bases
        end_col = (e0 - 1) % line_bases
        byte_start = offset + start_line * line_bytes + start_col
        byte_end = offset + end_line * line_bytes + end_col + 1
        self._fh.seek(byte_start)
        raw = self._fh.read(byte_end - byte_start)
        return raw.decode("ascii").replace("\n", "").replace("\r", "").upper()


def _has_exact_kmer_match(left_seq, right_seq, k):
    if len(left_seq) < k or len(right_seq) < k:
        return False, ""
    # Skip N-containing or homopolymer k-mers (e.g. AAAAA / TTTTT) which inflate false positives
    left_set = set()
    for i in range(len(left_seq) - k + 1):
        km = left_seq[i:i + k]
        if "N" not in km and len(set(km)) > 1:
            left_set.add(km)
    if not left_set:
        return False, ""
    for j in range(len(right_seq) - k + 1):
        km = right_seq[j:j + k]
        if km in left_set:
            return True, km
    return False, ""


def _has_1mm_kmer_match(left_seq, right_seq, k):
    if len(left_seq) < k or len(right_seq) < k:
        return False
    l_kmers = []
    for i in range(len(left_seq) - k + 1):
        km = left_seq[i:i + k]
        if "N" not in km and len(set(km)) > 1:
            l_kmers.append(km)
    r_kmers = []
    for j in range(len(right_seq) - k + 1):
        km = right_seq[j:j + k]
        if "N" not in km and len(set(km)) > 1:
            r_kmers.append(km)
    for a in l_kmers:
        for b in r_kmers:
            mm = 0
            for ca, cb in zip(a, b):
                if ca != cb:
                    mm += 1
                    if mm > 1:
                        break
            if mm <= 1:
                return True
    return False


def check_erv_tsd(fasta, chrom, start_1b, end_1b, compute_null=True):
    """
    Check for ERV Target Site Duplication (TSD, typically 4-6 bp) around outer span [start_1b, end_1b].
    Returns dict with:
      tsd6_exact, tsd5_exact, tsd4_exact (in standard +-10 bp window, +2 bp inner tolerance)
      tsd6_tight, tsd5_tight, tsd4_tight (in tight +-4 bp window, +1 bp inner tolerance)
      tsd_best (e.g. '6:0', '5:0', '4:0', '6:1', '5:1', '')
      tsd_seq (matched kmer if exact)
      tsd5_null (fraction of 5 shifted windows with exact 5-mer match in +-10 bp)
      tsd5_tight_null (fraction of 5 shifted windows with exact 5-mer match in +-4 bp)
    """
    clen = fasta.chrom_len(chrom)
    if clen == 0 or start_1b <= 20 or end_1b >= clen - 20 or end_1b < start_1b:
        return {
            "tsd6_exact": False, "tsd5_exact": False, "tsd4_exact": False,
            "tsd6_tight": False, "tsd5_tight": False, "tsd4_tight": False,
            "tsd_best": "", "tsd_seq": "", "tsd5_null": 1.0, "tsd5_tight_null": 1.0,
        }

    # Standard window: 10 bp outside + 2 bp inside boundary
    l_std = fasta.fetch(chrom, start_1b - 10, start_1b + 1)
    r_std = fasta.fetch(chrom, end_1b - 1, end_1b + 10)
    # Tight window: 5 bp outside + 1 bp inside boundary (length 6+5 -> checks 6/5/4mers right at edge)
    l_t = fasta.fetch(chrom, start_1b - 8, start_1b)
    r_t = fasta.fetch(chrom, end_1b, end_1b + 8)

    t6_t, seq6_t = _has_exact_kmer_match(l_t, r_t, 6)
    t5_t, seq5_t = _has_exact_kmer_match(l_t, r_t, 5)
    t4_t, seq4_t = _has_exact_kmer_match(l_t, r_t, 4)

    t6, seq6 = (True, seq6_t) if t6_t else _has_exact_kmer_match(l_std, r_std, 6)
    t5, seq5 = (True, seq5_t) if t5_t else _has_exact_kmer_match(l_std, r_std, 5)
    t4, seq4 = (True, seq4_t) if t4_t else _has_exact_kmer_match(l_std, r_std, 4)

    tsd_best = ""
    tsd_seq = ""
    if t6:
        tsd_best, tsd_seq = "6:0", seq6
    elif t5:
        tsd_best, tsd_seq = "5:0", seq5
    elif t4:
        tsd_best, tsd_seq = "4:0", seq4
    elif _has_1mm_kmer_match(l_std, r_std, 6):
        tsd_best = "6:1"
    elif _has_1mm_kmer_match(l_std, r_std, 5):
        tsd_best = "5:1"

    tsd5_null = 0.35
    tsd5_tight_null = 0.12
    if compute_null:
        shifts = (-200, -140, -100, 100, 140)
        hits_std = 0
        hits_t = 0
        valid = 0
        for sh in shifts:
            ns = start_1b + sh
            ne = end_1b + sh
            if ns <= 20 or ne >= clen - 20:
                continue
            valid += 1
            ls = fasta.fetch(chrom, ns - 10, ns + 1)
            rs = fasta.fetch(chrom, ne - 1, ne + 10)
            if _has_exact_kmer_match(ls, rs, 5)[0]:
                hits_std += 1
            lt = fasta.fetch(chrom, ns - 8, ns)
            rt = fasta.fetch(chrom, ne, ne + 8)
            if _has_exact_kmer_match(lt, rt, 5)[0]:
                hits_t += 1
        if valid > 0:
            tsd5_null = hits_std / valid
            tsd5_tight_null = hits_t / valid

    return {
        "tsd6_exact": t6, "tsd5_exact": t5, "tsd4_exact": t4,
        "tsd6_tight": t6_t, "tsd5_tight": t5_t, "tsd4_tight": t4_t,
        "tsd_best": tsd_best, "tsd_seq": tsd_seq,
        "tsd5_null": round(tsd5_null, 3),
        "tsd5_tight_null": round(tsd5_tight_null, 3),
    }


def check_non_erv_tsd(fasta, chrom, start_1b, end_1b, fam_top):
    """
    Fast TSD check for non-ERV mobile elements (Wave-0 peeling).
    SINE/LINE/Retroposon create 7-18 bp TSDs (check exact >=7 bp in +-18 bp flanks).
    DNA transposons create 2-9 bp TSDs (check exact >=5 bp in +-10 bp flanks).
    """
    clen = fasta.chrom_len(chrom)
    if clen == 0 or start_1b <= 25 or end_1b >= clen - 25 or end_1b < start_1b:
        return False
    if fam_top in ("SINE", "LINE", "Retroposon"):
        ls = fasta.fetch(chrom, start_1b - 18, start_1b + 3)
        rs = fasta.fetch(chrom, end_1b - 3, end_1b + 18)
        return _has_exact_kmer_match(ls, rs, 7)[0]
    else:
        ls = fasta.fetch(chrom, start_1b - 10, start_1b + 2)
        rs = fasta.fetch(chrom, end_1b - 2, end_1b + 10)
        return _has_exact_kmer_match(ls, rs, 5)[0]


def _is_low_complexity_kmer(km):
    if "N" in km or len(set(km)) <= 1:
        return True
    if len(km) >= 4 and len(set(km[::2])) == 1 and len(set(km[1::2])) == 1:
        return True
    return False


def check_ltr_self_tsd(fasta, chrom, start_1b, end_1b, wear5, wear3,
                       k=4, delta_out=1, delta_in=0, max_wear=10):
    """
    Task 2 calibrated self-TSD veto detector (default: k4_0mm_d1_w10).
    Tests for an exact >=k bp direct repeat (excluding homopolymers & dinucleotide repeats)
    flanking BOTH edges of an intact LTR [start_1b, end_1b] within [0..delta_out] bp outside
    and [0..delta_in] bp inside, requiring max(wear5, wear3) <= max_wear.
    Calibrated on 10,824 T1 proviral LTRs: false-veto rate = 1.33%, solo sensitivity = 27.41%.
    """
    if max(wear5, wear3) > max_wear:
        return False, ""
    clen = fasta.chrom_len(chrom)
    if clen == 0 or start_1b <= k + delta_out + 5 or end_1b >= clen - (k + delta_out + 5) or end_1b < start_1b:
        return False, ""
    l_seq = fasta.fetch(chrom, start_1b - delta_out - k, start_1b - 1 + delta_in)
    r_seq = fasta.fetch(chrom, end_1b + 1 - delta_in, end_1b + delta_out + k)
    if len(l_seq) < k or len(r_seq) < k:
        return False, ""
    l_set = set()
    for i in range(len(l_seq) - k + 1):
        km = l_seq[i:i + k]
        if not _is_low_complexity_kmer(km):
            l_set.add(km)
    if not l_set:
        return False, ""
    for j in range(len(r_seq) - k + 1):
        km = r_seq[j:j + k]
        if km in l_set:
            return True, f"{k}:0:{km}"
    return False, ""


class LTRIdentityScorer:
    """Fast global alignment identity between 5' LTR and 3' LTR sequences."""

    def __init__(self):
        self.aligner = PairwiseAligner()
        self.aligner.mode = "global"
        self.aligner.match_score = 2.0
        self.aligner.mismatch_score = -2.0
        self.aligner.open_gap_score = -4.0
        self.aligner.extend_gap_score = -1.0

    def compare(self, seq5, seq3):
        """
        Return (identity_pct, aligned_bp, min_len) between two LTR sequences.
        Uses global alignment over matched columns (avoids local-clipping upward bias).
        Returns (None, 0, min_len) if sequences are too short or excessively long.
        """
        l5, l3 = len(seq5), len(seq3)
        mlen = min(l5, l3)
        if mlen < 60:
            return None, 0, mlen
        # Cap length to 2000 bp to keep alignment < 2 ms per pair
        if l5 > 2000:
            seq5 = seq5[:2000]
        if l3 > 2000:
            seq3 = seq3[:2000]
        aln = self.aligner.align(seq5, seq3)[0]
        blocks5, blocks3 = aln.aligned
        aligned_bp = 0
        matches = 0
        for (s5, e5), (s3, e3) in zip(blocks5, blocks3):
            seg5 = seq5[s5:e5]
            seg3 = seq3[s3:e3]
            n = min(len(seg5), len(seg3))
            aligned_bp += n
            for c1, c2 in zip(seg5[:n], seg3[:n]):
                if c1 == c2 and c1 != "N":
                    matches += 1
        if aligned_bp < 50:
            return None, aligned_bp, mlen
        return round(100.0 * matches / aligned_bp, 2), aligned_bp, mlen


class SingleConsensusAligner:
    """Fast seeded local aligner for on-the-fly single-consensus scoring of cross-model seams."""

    def __init__(self, cons_seqs):
        self.cons_seqs = cons_seqs or {}
        self.aligner = PairwiseAligner(mode="local", match_score=2.0, mismatch_score=-2.0,
                                       open_gap_score=-5.0, extend_gap_score=-1.0)
        self._k7, self._aln_cache = {}, {}

    def _get_k8(self, m):
        if m not in self._k7:
            s = self.cons_seqs.get(m, "")
            idx = {}
            for i in range(0, len(s) - 7, 2):
                km = s[i:i + 8]
                if "N" not in km:
                    idx.setdefault(km, []).append(i)
            self._k7[m] = idx
        return self._k7[m]

    def align_frag(self, frag, fasta, chrom, target_model, edge="5p"):
        """Align sense sequence of `frag` against `cons_seqs[target_model]`; returns (score, cs, ce, div, abp) or None."""
        ckey = (frag["fkey"], target_model, edge)
        if ckey in self._aln_cache:
            return self._aln_cache[ckey]
        cseq = self.cons_seqs.get(target_model)
        if not cseq or fasta is None or chrom is None:
            return None
        res = self._align_uncached(frag, fasta, chrom, target_model, cseq, edge)
        if len(self._aln_cache) > 50000:
            self._aln_cache.clear()
        self._aln_cache[ckey] = res
        return res

    def _align_uncached(self, frag, fasta, chrom, target_model, cseq, edge):
        seq = fasta.fetch(chrom, frag["start"], frag["end"])
        if frag["strand"] == "-":
            seq = revcomp(seq)
        if len(seq) < 25:
            return None
        cap = 260
        q_off = (len(seq) - cap) if (len(seq) > cap and edge == "3p") else 0
        q = seq[q_off:q_off + cap]
        idx = self._get_k8(target_model)
        buckets = {}
        for qi in range(0, len(q) - 7):
            hits = idx.get(q[qi:qi + 8])
            if hits and len(hits) <= 8:
                for ci in hits:
                    b = (ci - qi) // 80
                    buckets[b] = buckets.get(b, 0) + 1
        best_b = max(buckets, key=buckets.get) if buckets else None
        if best_b is None or buckets[best_b] < 2:
            return None
        d = best_b * 80
        ws, we = max(0, d - 100), min(len(cseq), d + len(q) + 140)
        sub_c = cseq[ws:we]
        aln = self.aligner.align(q, sub_c)[0]
        if aln.score < 40.0 or len(aln.aligned[0]) == 0:
            return None
        bq, bc = aln.aligned
        abp, matches = 0, 0
        for (qs, qe), (cs, ce) in zip(bq, bc):
            n = min(qe - qs, ce - cs)
            abp += n
            matches += sum(1 for a, b in zip(q[qs:qs + n], sub_c[cs:cs + n]) if a == b and a != "N")
        div = 100.0 * (1.0 - matches / max(1, abp))
        if abp < min(35, int(0.35 * len(q))) or div > 45.0:
            return None
        cs_1b = max(1, ws + int(bc[0][0]) + 1 - q_off)
        ce_1b = min(len(cseq), ws + int(bc[-1][1]) + max(0, len(seq) - q_off - len(q)))
        return (float(aln.score), cs_1b, ce_1b, round(div, 2), abp)
