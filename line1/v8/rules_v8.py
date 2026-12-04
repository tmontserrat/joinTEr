"""LINEpedia v8 generic, biology-driven rules (zero RM IDs, zero family names, zero primate data)."""
from collections import Counter
from dataclasses import dataclass
from itertools import islice
from math import log1p, sqrt
import re

import reconstruct as v3
from projector import clade

BASES = frozenset("ACGT")
TAIL6 = re.compile(r"A{6,}")

V8_SWITCH_NAMES = (
    "tsd_mismatch_inversion",
    "twin_priming_geometry",
    "3prime_utr_tip_rescue",
    "tsd_colinear_rescue",
    "near3_inversion",
    "anchored_unknown_frame_inversion",
)


@dataclass(frozen=True)
class V8Switches:
    tsd_mismatch_inversion: bool = False
    twin_priming_geometry: bool = False
    utr3_tip_rescue: bool = False
    tsd_colinear_rescue: bool = False
    near3_inversion: bool = False
    anchored_unknown_frame_inversion: bool = False

    def any_enabled(self):
        return (self.tsd_mismatch_inversion or self.twin_priming_geometry
                or self.utr3_tip_rescue or self.tsd_colinear_rescue
                or self.near3_inversion or self.anchored_unknown_frame_inversion)


@dataclass(frozen=True)
class TwinPrimingPolicy:
    """Cross-fitted biophysical turnaround geometry policy (trained strictly on opposite dev fold)."""
    z_div_max: float = 2.5
    abs_div_max: float = 6.5
    wear3_margin: int = 25
    wear3_z_max: float = 2.5
    max_overlap: int = 55
    overlap_z_max: float = 2.0
    overlap_gap_max: int = 2
    enabled: bool = True


@dataclass(frozen=True)
class UnknownFrameInvPolicy:
    """Cross-fitted local anchored SW policy restricted strictly to unknown-frame inverted arms."""
    gain: float = 1.1
    coverage: float = 0.92
    identity_slack: float = 0.07
    enabled: bool = True

    def accepts(self, hit):
        return (self.enabled and hit.gain >= self.gain and hit.coverage >= self.coverage
                and hit.identity >= max(0.68, hit.expected_identity - self.identity_slack))


@dataclass(frozen=True, slots=True)
class TsdHit:
    ends: v3.Ends
    mismatches: int
    spacer: int
    score: float


@dataclass(frozen=True, slots=True)
class LocalAlign:
    tip: int
    coverage: float
    identity: float
    score: float
    null: float


@dataclass(frozen=True, slots=True)
class UnknownInvObs:
    strand: str
    model: str
    left_tip: int
    right_tip: int
    gap: int
    delta: int
    age_difference: float
    coverage: float
    identity: float
    expected_identity: float
    gain: float
    raw_score: float
    null_score: float
    anchor_score: float


def z_div_score(a, b):
    """Two-proportion binomial z-score for evolutionary divergence compatibility."""
    p1 = max(0.0, min(0.5, a.div / 100.0))
    p2 = max(0.0, min(0.5, b.div / 100.0))
    n1, n2 = max(25, a.length), max(25, b.length)
    p_pool = (p1 * n1 + p2 * n2 + 1.0) / (n1 + n2 + 2.0)
    se = sqrt(p_pool * (1.0 - p_pool) * (1.0 / n1 + 1.0 / n2))
    return abs(p1 - p2) / se if se > 0 else 99.0


def find_imperfect_tsd(genome, chrom, start, end, strand, preference,
                       min_exact=8, min_mm1=12, max_len=26, max_spacer=2):
    """Generic 0-or-1-mismatch outer TSD + poly-A detector."""
    if end - start < 120:
        return None
    if strand == "+":
        five = genome.fetch(chrom, start - 37, start + 7)
        three = genome.fetch(chrom, end - 18, end + 79)
    else:
        five = v3.reverse_complement(genome.fetch(chrom, end - 7, end + 37))
        three = v3.reverse_complement(genome.fetch(chrom, start - 79, start + 18))
    if len(five) != 44 or len(three) != 97:
        return None

    best = None
    for tail in TAIL6.finditer(three):
        if not 2 <= tail.start() <= 48 or tail.end() >= 75:
            continue
        tlen = len(tail.group(0))
        trim = min(4, max(0, tlen - 6))
        for y0 in range(tail.end() - trim, tail.end() + 1):
            for spacer in range(max_spacer + 1):
                y = y0 + spacer
                if y + min_exact > 97:
                    continue
                for x in range(31, 44):
                    max_l = min(max_len, x, 97 - y)
                    for L in range(max_l, min_exact - 1, -1):
                        s1 = five[x - L:x]
                        s2 = three[y:y + L]
                        if set(s1) - BASES or set(s2) - BASES:
                            continue
                        mm = 0
                        for c1, c2 in zip(s1, s2):
                            if c1 != c2:
                                mm += 1
                                if mm > 1:
                                    break
                        if mm > 1:
                            continue
                        if mm == 1:
                            if L < min_mm1 or s1[0] != s2[0] or s1[-1] != s2[-1]:
                                continue
                        elif tlen < 7 and L < 11:
                            continue
                        counts = Counter(s1)
                        if len(counts) < 3 or max(counts.values()) > 0.70 * L:
                            continue
                        delta5, delta3 = x - 37, y - 18
                        rank = (preference.get(L, 0.0) + 0.30 * L - 1.5 * mm
                                - 0.05 * abs(delta5) - 0.035 * abs(delta3) - 0.08 * spacer)
                        if best is None or rank > best.score:
                            ends = (v3.Ends(start + delta5, end + delta3, s1, tlen)
                                    if strand == "+" else
                                    v3.Ends(start - delta3, end - delta5, s1, tlen))
                            best = TsdHit(ends, mm, spacer, rank)
                        break
    return best


def twin_priming_turns(left, right, raw_gap, base_jp, tp_policy, allow_near3=False):
    """Evaluate biophysical turnaround rules for an adjacent (-, +) pair."""
    if not tp_policy.enabled or (left.strand, right.strand) != ("-", "+"):
        return
    if not v3.model_support(left, right):
        return
    gap = right.start - left.end if raw_gap is None else raw_gap
    abs_div = abs(left.div - right.div)
    if abs_div > tp_policy.abs_div_max:
        return
    zd = z_div_score(left, right)

    for strand, inv, direct in (("+", left, right), ("-", right, left)):
        if inv.c_start + 15 >= direct.c_start or inv.c_end + 15 >= direct.c_end:
            continue
        delta = direct.c_start - inv.c_end
        if (allow_near3 and inv.wear3 < 150 and inv.wear3 >= direct.wear3 + tp_policy.wear3_margin
                and direct.wear3 <= 45 and inv.length >= 30 and direct.length >= 50
                and -4 <= gap <= 4 and -20 <= delta <= 60 and zd <= tp_policy.wear3_z_max):
            sc = 1.45 - 0.35 * log1p(abs(delta) / 16.0) - abs(gap) / 40.0 - zd / 4.0
            if sc > 0:
                yield strand, "near3_wear3", sc, delta, zd
                continue

        if (inv.wear3 >= 150 and direct.wear3 <= 90 and inv.length >= 35 and direct.length >= 75
                and -4 <= gap <= 4 and -24 <= delta <= 105 and zd <= tp_policy.z_div_max):
            sc = 1.45 - 0.38 * log1p(abs(delta) / 16.0) - abs(gap) / 42.0 - zd / 4.0
            if sc > 0:
                yield strand, "binomial_zdiv", sc, delta, zd
                continue

        if (inv.wear3 >= 150 and direct.wear3 <= 45 and inv.length >= 50 and direct.length >= 75
                and -6 <= gap <= tp_policy.overlap_gap_max
                and -tp_policy.max_overlap <= delta < -base_jp.overlap
                and zd <= tp_policy.overlap_z_max):
            sc = 1.40 - 0.35 * log1p(abs(delta) / 16.0) - abs(gap) / 35.0 - zd / 4.0
            if sc > 0:
                yield strand, "symmetric_overlap", sc, delta, zd


def tsd_inversion_eligible(left, right, raw_gap, allow_near3=False):
    """Minimal biophysical plausibility before scanning outer flanks for <=1-mm TSD."""
    if (left.strand, right.strand) != ("-", "+"):
        return ()
    gap = right.start - left.end if raw_gap is None else raw_gap
    if not (-15 <= gap <= 25) or min(left.length, right.length) < 25:
        return ()
    if not clade(left.model) or clade(left.model) != clade(right.model):
        return ()
    if left.age != right.age:
        return ()
    zd = z_div_score(left, right)
    if zd > 3.0 or abs(left.div - right.div) > 9.0:
        return ()
    has_sup = bool(v3.model_support(left, right))
    orientations = []
    for strand, inv, direct in (("+", left, right), ("-", right, left)):
        if direct.wear3 > 90:
            continue
        if not allow_near3 and inv.wear3 < 150:
            continue
        if has_sup:
            if inv.c_start + 15 >= direct.c_start or inv.c_end + 15 >= direct.c_end:
                continue
            delta = direct.c_start - inv.c_end
            if not (-200 <= delta <= 500):
                continue
            if inv.wear3 < direct.wear3 + 20:
                continue
        else:
            delta = 0
        orientations.append((strand, delta, zd))
    return tuple(orientations)


def utr3_tip_rescue_check(genome, chrom, a, b):
    """L1 3'-UTR poly-A-signal microsatellite split rescue."""
    if a.strand != b.strand or v3.model_support(a, b) != "same_model":
        return None
    raw_gap = b.start - a.end
    if not (10 <= raw_gap <= 75):
        return None
    u, dn = (a, b) if a.strand == "+" else (b, a)
    if not (5 <= u.wear3 <= 35) or dn.wear3 > 5 or dn.wear3 >= u.wear3:
        return None
    if dn.length > 45 or u.length < 40:
        return None
    c_gap = dn.c_start - u.c_end
    if not (-8 <= c_gap <= 12):
        return None
    if abs(u.div - dn.div) > 3.5 and z_div_score(u, dn) > 2.5:
        return None
    seq = genome.fetch(chrom, a.end, b.start)
    if len(seq) < 10:
        return None
    at_frac = sum(ch in "AT" for ch in seq) / len(seq)
    if at_frac < 0.78:
        return None
    score = 2.6 - 0.10 * abs(c_gap) - 0.15 * abs(u.div - dn.div)
    return (score, raw_gap, c_gap, round(at_frac, 3)) if score > 0 else None


def tsd_colinear_eligible(a, b, eff_gap):
    """Minimal biophysical plausibility for outer-TSD colinear rescue."""
    if a.strand != b.strand or a.age != b.age:
        return None
    if not clade(a.model) or clade(a.model) != clade(b.model):
        return None
    if not (-25 <= eff_gap <= 50) or min(a.length, b.length) < 35:
        return None
    u, dn = (a, b) if a.strand == "+" else (b, a)
    if u.wear3 <= 35 or dn.wear3 > 45:
        return None
    zd = z_div_score(a, b)
    if zd > 3.0 or abs(a.div - b.div) > 10.0:
        return None
    if v3.model_support(a, b):
        if dn.c_start <= u.c_start + 15 or dn.c_end <= u.c_end + 15:
            return None
        c_gap = dn.c_start - u.c_end
        if c_gap < -55:
            return None
    else:
        c_gap = 0
    return (c_gap, zd)


# --- Switch 6: Anchored SW inversion restricted strictly to unknown-frame inverted partner ---

def _facing(genome, chrom, f, from_end, width):
    n = min(width, f.length)
    if n < 32:
        return ""
    left = f.start if (f.strand == "-") == from_end else f.end - n
    q = genome.fetch(chrom, left, left + n)
    return q if f.strand == "+" else v3.reverse_complement(q)


class UnknownFrameInversionAligner:
    """Port of v8_dev anchored_inversion strictly gated to inv.frame == 'unknown'."""

    def __init__(self, projector):
        self.projector = projector

    def coordinates(self, f, native):
        tip = native.get(f.row)
        if (tip and tip.exact and all(clade(m) == clade(f.model) for m in tip.components)
                and (f.frame == "unknown" or max(abs(tip.start - f.c_start), abs(tip.end - f.c_end)) <= 75)):
            return tip.start, tip.end
        if f.frame != "unknown":
            return f.c_start, f.c_end
        return None

    def local(self, frame, query, from_end, low, high, score_null):
        if not query:
            return None
        origin, consensus = frame
        lo, hi = low - origin, high - origin
        width = len(query)
        start = max(0, lo - (width + 16 if from_end else 12))
        end = min(len(consensus), hi + (12 if from_end else width + 16))
        if end - start < max(30, int(width * 0.65)):
            return None
        target = consensus[start:end]
        sw = self.projector.sw
        ranked = list(islice(sw.align(target, query), 5))
        if not ranked:
            return None
        best = ranked[0]
        positions = best.coordinates
        r0, r1 = int(positions[0, 0]), int(positions[0, -1])
        q0, q1 = int(positions[1, 0]), int(positions[1, -1])
        clip = width - q1 if from_end else q0
        if clip > max(6, min(15, round(width * 0.09))):
            return None
        index = -1 if from_end else 0
        if any(abs(int(r.coordinates[0, index]) - int(positions[0, index])) > 10 for r in ranked[1:]):
            return None
        tip = origin + start + (r1 + clip if from_end else r0 - clip)
        if not low <= tip <= high:
            return None
        matches = columns = 0
        for (a, c), (b, d) in zip(positions.T, positions.T[1:]):
            if b > a and d > c:
                columns += int(d - c)
                matches += sum(x == y and x != "N" for x, y in zip(target[a:b], query[c:d]))
        if columns < 26:
            return None
        identity = matches / max(columns, r1 - r0, q1 - q0)
        if not score_null:
            return LocalAlign(tip, columns / width, identity, best.score, 0.0)
        null = max(0.0, sw.score(target, v3.reverse_complement(query)))
        separation = len(target) + 36
        for shift in (-separation, separation):
            ss, se = start + shift, end + shift
            if 0 <= ss < se <= len(consensus):
                null = max(null, sw.score(consensus[ss:se], query))
        for flank in (target[:r0], target[r1:]):
            if len(flank) >= max(30, width // 2):
                null = max(null, sw.score(flank, query))
        return LocalAlign(tip, columns / width, identity, best.score, null)

    def anchor(self, genome, chrom, direct, frame, coords):
        origin, consensus = frame
        if coords:
            target = coords[0]
            lo, hi = target - 75, target + 75
        elif direct.length >= 200:
            lo, hi = origin, origin + len(consensus)
        else:
            return None
        q = _facing(genome, chrom, direct, False, 160)
        h = self.local(frame, q, False, lo, hi, not coords)
        if (not h or h.coverage < 0.78 or h.identity < max(0.72, 0.94 - direct.div / 100.0)
                or (not coords and h.score - h.null < 0.65 * len(q))):
            return None
        return h

    def inversion(self, genome, chrom, a, b, gap, native):
        """STRICT restriction: inverted partner MUST have inv.frame == 'unknown'."""
        if ((a.strand, b.strand) != ("-", "+") or not (-12 <= gap <= 25)
                or a.age != b.age or abs(a.div - b.div) > 7.5
                or not clade(a.model) or clade(a.model) != clade(b.model)):
            return
        for strand, inv, direct in (("+", a, b), ("-", b, a)):
            # Strict Switch 6 restriction: inverted partner must have unknown frame!
            if inv.frame != "unknown":
                continue
            if inv.length < 32 or direct.length < 105 or inv.wear3 <= 150 or direct.wear3 > 90:
                continue
            inv_axis = self.coordinates(inv, native)
            direct_axis = self.coordinates(direct, native)
            if inv_axis and direct_axis:
                if inv_axis[0] + 12 >= direct_axis[0] or inv_axis[1] + 12 >= direct_axis[1]:
                    continue
                annotated = direct_axis[0] - inv_axis[1]
                if not (-75 <= annotated <= 410):
                    continue
            frame = self.projector.frame(direct.model)
            if not frame:
                continue
            hit = self.anchor(genome, chrom, direct, frame, direct_axis)
            if not hit:
                continue
            max_delta = 145 if inv.length < 75 else 295
            loose, upper = hit.tip - max_delta, hit.tip + 35
            if inv_axis:
                loose, upper = max(loose, inv_axis[1] - 115), min(upper, inv_axis[1] + 115)
            if upper < loose:
                continue
            query = _facing(genome, chrom, inv, True, 145)
            other = self.local(frame, query, True, loose, upper, True)
            if not other:
                continue
            positions = (other.tip, hit.tip) if strand == "+" else (hit.tip, other.tip)
            yield UnknownInvObs(
                strand=strand, model=direct.model, left_tip=positions[0], right_tip=positions[1],
                gap=gap, delta=hit.tip - other.tip, age_difference=abs(inv.div - direct.div),
                coverage=other.coverage, identity=other.identity, expected_identity=1.0 - inv.div / 100.0,
                gain=(other.score - other.null) / len(query), raw_score=other.score,
                null_score=other.null, anchor_score=hit.score,
            )


def unk_inv_edge_value(h):
    penalty = abs(h.gap) / 120.0 + h.age_difference / 30.0 + 0.10 * log1p(abs(h.delta) / 70.0)
    return 0.25 + h.gain - penalty
