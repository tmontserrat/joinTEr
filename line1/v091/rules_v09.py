"""LINEpedia v0.9 biological rules & switches (zero RM IDs, zero family tables, zero primate data)."""
from dataclasses import dataclass
from math import log1p
import sys
from pathlib import Path

V8_BASE = Path(__file__).resolve().parent.parent
for p in (str(V8_BASE / "v8"), str(V8_BASE / "v7"), str(V8_BASE / "v6"),
          str(V8_BASE / "v5"), str(V8_BASE / "v4"), str(V8_BASE)):
    if p not in sys.path:
        sys.path.insert(0, p)

import reconstruct as v3
from projector import clade
from rules_v8 import z_div_score


@dataclass(frozen=True)
class V09Switches:
    """Every v0.9 mechanism is gated behind an explicit switch. All False = byte-identical v0.8."""
    native_clade_any: bool = False              # I1a: native_pair accepts any(clade==family) instead of all()
    cross_age_same_clade: bool = False          # I1b: replace a.age!=b.age wall with same-clade + div compatibility
    inv_junction_overlap_gap: bool = False      # I2:  twin-priming peeled gap + overlap/micro-gap [-35, +20]
    inv_junction_delta_and_wear3: bool = False  # I3a: same-model turnaround dels + outer-TSD wide delta + terminal wear3
    inv_turnaround_cross_model: bool = False    # I3b: extend non-TSD turnaround deletions to same-clade cross-model (L1P+L1PA)
    colinear_internal_deletion: bool = False    # I4:  abutting colinear internal deletions without requiring TSD
    colinear_advancing_overlap: bool = False    # I5:  strictly advancing colinear overlap (-220 <= cgap < -55, non-trap)
    peel_relaxed_same_era: bool = False         # I6:  continuity-gated same-era L1 peeling + pass1 v8 inversions
    age_aware_colinear_scoring: bool = False    # I7:  divergence-scaled density guard (colinear & non-TSD ancient inv)

    def any_enabled(self):
        return any(vars(self).values())


def mean_divergence(a, b):
    return (a.div * a.length + b.div * b.length) / max(1, a.length + b.length)


def div_compatible(a, b, z_max=2.5, abs_max=5.0, cpg_abs_max=None):
    """Evolutionary divergence compatibility accounting for binomial sampling & 5'-UTR CpG rate.

    For short fragments, binomial variance dominates -> z_div <= z_max & |ddiv| <= abs_max.
    For long fragments (>= 250 bp), CpG-rich 5'-UTR mutates faster than AT-rich ORF2/3'-UTR
    so |ddiv| <= cpg_abs_max is biologically compatible even when naive binomial z_div > 2.5.
    """
    adiff = abs(a.div - b.div)
    if adiff > abs_max:
        return False
    if z_div_score(a, b) <= z_max:
        return True
    if cpg_abs_max is not None and min(a.length, b.length) >= 250 and adiff <= cpg_abs_max:
        return True
    return False


def cpg_5utr_compatible(u, dn):
    """Directional 5'-UTR CpG deamination compatibility for same-model primate L1s.

    The primate L1 5'-UTR (consensus 0..900 bp) has ~4-5x higher CpG density than ORF2/3'-UTR
    and mutates ~1.8x faster via 5mC deamination. Thus an upstream 5'-UTR fragment (u.c_start<=300)
    genuinely has 4-7% higher divergence than its downstream ORF2/3'-half (dn.div <= 7.5%),
    strictly in the directional sense u.div > dn.div.
    """
    return (
        u.c_start <= 300
        and u.c_end <= 3500
        and min(u.length, dn.length) >= 400
        and dn.div <= 7.5
        and u.div <= 13.5
        and 0.0 < (u.div - dn.div) <= 7.2
    )


def native_pair_v09(a, b, coords, policy, clade_any=False, cross_age=False):
    """Generalized native_pair: optional clade-any component check & divergence-gated cross-age."""
    if policy.model_divergence_delta < 0:
        return None
    if a.strand == b.strand and max(a.div, b.div) > policy.colinear_max_divergence:
        return None
    x, y = coords.get(a.row), coords.get(b.row)
    family = clade(a.model)
    if not x or not y or not family or family != clade(b.model):
        return None
    if clade_any:
        if not any(clade(lbl) == family for lbl in x.components):
            return None
        if not any(clade(lbl) == family for lbl in y.components):
            return None
    else:
        if any(clade(lbl) != family for t in (x, y) for lbl in t.components):
            return None
    if a.model != b.model:
        if policy.same_age_cross_model and a.age != b.age:
            if not cross_age:
                return None
            # Biological guard: cross-age-bucket bridging restricted to non-saturated regime (mean_div <= 9.5%)
            # where L1P1-5 / L1PA* submodels share the clade axis cleanly and density is low.
            if mean_divergence(a, b) > 9.5 or max(a.div, b.div) > 12.0:
                return None
            if not div_compatible(a, b, z_max=2.5, abs_max=4.5, cpg_abs_max=3.8):
                return None
        if abs(a.div - b.div) > policy.model_divergence_delta:
            return None
        if policy.require_exact_cross_model and (not x.exact or not y.exact) and not (x.components & y.components):
            return None
    for f, t in ((a, x), (b, y)):
        if f.frame != "unknown":
            shift = max(abs(f.c_start - t.start), abs(f.c_end - t.end))
            if shift > policy.resolved_tolerance:
                # When clade_any is enabled on same-model pairs, allow constant own-vs-reference
                # frame length shift (<= 250 bp) provided the aligned fragment span agrees within 50 bp.
                if not (clade_any and a.model == b.model and shift <= 250
                        and abs((f.c_end - f.c_start) - (t.end - t.start)) <= 50):
                    return None
    return x, y


def v09_twin_priming_turns(left, right, eff_gap, base_jp, tp_policy, allow_near3=False,
                           allow_overlap_gap=False, allow_delta_wear3=False,
                           allow_cross_model_turnaround=False, same_orig_model=True):
    """Evaluate extended biophysical turnaround rules for an adjacent (-, +) pair."""
    if not tp_policy.enabled or (left.strand, right.strand) != ("-", "+"):
        return
    if not v3.model_support(left, right):
        return
    abs_div = abs(left.div - right.div)
    if abs_div > tp_policy.abs_div_max:
        return
    zd = z_div_score(left, right)
    mdiv = mean_divergence(left, right)

    for strand, inv, direct in (("+", left, right), ("-", right, left)):
        if inv.c_start + 15 >= direct.c_start or inv.c_end + 15 >= direct.c_end:
            continue
        delta = direct.c_start - inv.c_end

        # I2: Microhomology overlap (-35..-5) or short filler (+5..+15) or peeled SINE/non-L1 gap
        if allow_overlap_gap:
            if (inv.wear3 >= 150 and inv.length >= 35 and direct.length >= 75
                    and -35 <= eff_gap <= 15 and -70 <= delta <= 105
                    and mdiv <= 11.5 and div_compatible(left, right, z_max=2.5, abs_max=5.5, cpg_abs_max=3.5)):
                if direct.wear3 <= 90 or allow_delta_wear3:
                    sc = 1.40 - 0.36 * log1p(abs(delta) / 16.0) - abs(eff_gap) / 45.0 - min(zd, 3.0) / 4.0
                    if sc > 0:
                        yield strand, "v09_inv_overlap_gap", sc, delta, zd
                        continue

        # I3a/I3b: Turnaround internal deletion (105 < delta <= 900) or wider overlap (-180 <= delta < -70)
        # Strictly gated by direct genomic abutment (-15 <= eff_gap <= 2, no large peeled gap)
        # and tight evolutionary divergence (large delta > 900 requires outer TSD via v09_tsd_inv!).
        # Same-model gated by allow_delta_wear3; same-clade cross-model (e.g. L1P1-3 + L1PA*) by allow_cross_model_turnaround.
        if allow_delta_wear3 and (same_orig_model or allow_cross_model_turnaround):
            if (inv.wear3 >= 150 and inv.length >= 45 and direct.length >= 75
                    and -15 <= eff_gap <= 2 and (right.start - left.end) <= 25
                    and (105 < delta <= 900 or -180 <= delta < -70)
                    and mdiv <= 8.5 and max(left.div, right.div) <= 10.0
                    and zd <= 2.0 and abs_div <= 3.0):
                sc = 1.35 - 0.16 * log1p(abs(delta) / 80.0) - abs(eff_gap) / 35.0 - zd / 4.0
                if sc > 0:
                    yield strand, "v09_inv_turnaround_del", sc, delta, zd
                    continue

        if allow_delta_wear3:

            # I3b: 3'-truncated or internal-junction turnaround (direct.wear3 > 90)
            # In evaluate_path: accepted if chained to a 3'-anchored terminal OR razor-tight low-div turnaround.
            if (inv.wear3 >= 150 and direct.wear3 > 90
                    and inv.length >= 60 and direct.length >= 100
                    and inv.wear3 >= direct.wear3 + 80
                    and -15 <= eff_gap <= 4 and -40 <= delta <= 40
                    and mdiv <= 8.5 and zd <= 2.0 and abs_div <= 3.5):
                sc = 1.35 - 0.35 * log1p(abs(delta) / 16.0) - abs(eff_gap) / 35.0 - zd / 4.0
                if sc > 0:
                    yield strand, "v09_inv_mid_or_trunc3", sc, delta, zd
                    continue


def colinear_internal_deletion_check(a, b, eff_gap, same_orig_model=True):
    """I4: Abutting colinear internal deletion (eff_gap ~ 0, c_gap > 0, CpG-aware div, no TSD required),
    plus exact-seam unmasked-insertion rescue (|c_gap| <= 15, same model, long fragments).
    """
    if a.strand != b.strand or not v3.model_support(a, b):
        return None
    u, dn = (a, b) if a.strand == "+" else (b, a)
    if u.wear3 <= 35:
        return None
    if dn.c_start <= u.c_start + 15 or dn.c_end <= u.c_end + 15:
        return None
    c_gap = dn.c_start - u.c_end
    mdiv = mean_divergence(a, b)

    # Branch A: Exact-seam unmasked-insertion rescue (e.g. VNTR/microsatellite/unmasked TE in genomic gap)
    if (same_orig_model and 10 < eff_gap <= 450 and -15 <= c_gap <= 15
            and min(a.length, b.length) >= 350 and mdiv <= 11.0
            and (div_compatible(a, b, z_max=2.5, abs_max=4.0, cpg_abs_max=3.5) or cpg_5utr_compatible(u, dn))):
        zd = z_div_score(a, b)
        sc = 2.10 - 0.25 * log1p(eff_gap / 60.0) - abs(c_gap) / 20.0 - min(zd, 3.0) / 6.0
        return (sc, c_gap, zd) if sc > 0 else None

    # Branch B: Abutting colinear internal deletion (-25 <= eff_gap <= 10, 50 <= c_gap <= 5000)
    if not (-25 <= eff_gap <= 10) or min(a.length, b.length) < 75:
        return None
    if not (50 <= c_gap <= 5000):
        return None
    # Tight density guard: cross-model only at <= 7.5% div & eff_gap <= 2; same-model up to 11% (or 14.5% if very tight)
    if not same_orig_model:
        if mdiv > 7.5 or eff_gap > 2 or eff_gap < -18 or not div_compatible(a, b, z_max=2.0, abs_max=3.5, cpg_abs_max=2.8):
            return None
    elif mdiv > 11.0:
        if not (mdiv <= 14.5 and -10 <= eff_gap <= 1 and min(a.length, b.length) >= 150
                and c_gap <= 2500 and div_compatible(a, b, z_max=1.8, abs_max=3.5, cpg_abs_max=2.8)):
            return None
    else:
        if not (div_compatible(a, b, z_max=2.5, abs_max=4.8, cpg_abs_max=4.2) or cpg_5utr_compatible(u, dn)):
            return None
    zd = z_div_score(a, b)
    # Biological scoring: RM alignment overlap (eff_gap < 0) is zero genomic gap, not a large gap penalty!
    gap_pen = max(0.0, eff_gap) / 20.0 + max(0.0, -eff_gap) / 90.0
    sc = 2.35 - 0.16 * log1p(c_gap / 100.0) - gap_pen - min(zd, 3.0) / 6.0 - abs(a.div - b.div) / 12.0
    return (sc, c_gap, zd) if sc > 0 else None


def colinear_advancing_overlap_check(a, b, eff_gap):
    """I5: Strictly advancing colinear internal overlap (-220 <= c_gap < -55, guaranteed non-trap)."""
    if a.strand != b.strand or not v3.model_support(a, b):
        return None
    if not (-25 <= eff_gap <= 4) or min(a.length, b.length) < 75:
        return None
    u, dn = (a, b) if a.strand == "+" else (b, a)
    if u.wear3 <= 35:
        return None
    # Strictly advancing on BOTH 5' and 3' ends -> mathematically disjoint from reverse-order traps!
    if dn.c_start <= u.c_start + 50 or dn.c_end <= u.c_end + 50:
        return None
    c_gap = dn.c_start - u.c_end
    if not (-220 <= c_gap < -55):
        return None
    if mean_divergence(a, b) > 11.5:
        return None
    if not div_compatible(a, b, z_max=2.2, abs_max=4.2, cpg_abs_max=3.5):
        return None
    zd = z_div_score(a, b)
    gap_pen = max(0.0, eff_gap) / 20.0 + max(0.0, -eff_gap) / 90.0
    sc = 1.80 - 0.20 * log1p(abs(c_gap) / 40.0) - gap_pen - min(zd, 3.0) / 5.0
    return (sc, c_gap, zd) if sc > 0 else None


def age_aware_colinear_penalty(a, b, eff_gap, c_gap):
    """I7a: Targeted divergence-scaled density guard for dubious high-divergence ancient joins."""
    mdiv = mean_divergence(a, b)
    if mdiv < 14.0:
        return 0.0
    w = min(1.0, (mdiv - 14.0) / 10.0)
    pen = 0.0
    if eff_gap > 25:
        pen += w * 0.90 * log1p((eff_gap - 25) / 25.0)
    if min(a.length, b.length) < 45:
        pen += w * 1.40 * (45 - min(a.length, b.length)) / 25.0
    # At ancient high copy density (div >= 16%), large unexplained consensus gaps are mostly chance neighbors
    if mdiv >= 16.0 and c_gap > 150:
        w2 = min(1.0, (mdiv - 16.0) / 8.0)
        pen += w2 * 0.85 * log1p((c_gap - 150) / 100.0)
    return pen


def ancient_non_tsd_inv_reject(a, b, eff_gap, delta):
    """I7b: High-divergence density guard for non-TSD 5'-inversions (controls ancient opp_inv false joins)."""
    mdiv = mean_divergence(a, b)
    # Block statistically discordant long-arm inversions (e.g. z_div > 3.0 with |ddiv| > 2.5)
    if abs(a.div - b.div) > 2.5 and z_div_score(a, b) > 3.0:
        return True
    # At ancient high copy density (div >= 12%), require tight abutment & tight delta if no outer TSD
    if mdiv >= 12.0:
        if not (-5 <= eff_gap <= 2 and -20 <= delta <= 20 and a.model == b.model and z_div_score(a, b) <= 1.5):
            return True
    return False
