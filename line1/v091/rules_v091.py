"""LINEpedia v0.9.1 biological rules & switches (layered cleanly on frozen v0.9).

Zero RepeatMasker IDs, zero hand-written family tables, zero primate/external catalogue inputs.
All V091Switches default to False -> 100 % byte-identical to frozen LINEpedia v0.9.
"""
from dataclasses import dataclass
from math import log1p
from pathlib import Path
import sys

SRC_DIR = Path(__file__).resolve().parent
V8_BASE = SRC_DIR.parent
for p in (str(SRC_DIR), str(V8_BASE / "v8"), str(V8_BASE / "v7"), str(V8_BASE / "v6"),
          str(V8_BASE / "v5"), str(V8_BASE / "v4"), str(V8_BASE)):
    if p not in sys.path:
        sys.path.insert(0, p)

import reconstruct as v3
from engine_v7 import NativeTips
from genome_priors import DEFAULT_PRIORS, GenomePriors
from projector import clade
from rules_v8 import z_div_score
from rules_v09 import (
    V09Switches, div_compatible, mean_divergence, native_pair_v09,
    cpg_5utr_compatible,
)

# Frozen v0.9 production switch set (all 9 switches ON).
V09_FULL_SWITCHES = V09Switches(
    native_clade_any=True,
    cross_age_same_clade=True,
    inv_junction_overlap_gap=True,
    inv_junction_delta_and_wear3=True,
    inv_turnaround_cross_model=True,
    colinear_internal_deletion=True,
    colinear_advancing_overlap=True,
    peel_relaxed_same_era=True,
    age_aware_colinear_scoring=True,
)


@dataclass(frozen=True)
class V091Switches:
    """Every v0.9.1 mechanism is gated behind an explicit switch. All False = byte-identical v0.9."""
    fix_v09_bugs: bool = False                 # J1: I2 shadowing fix + pass1 I4 same-model + TSD 3-frag + pass1 I5
    inv_wide_turnaround: bool = False          # J2: strictly abutting wide turnaround dels (inv_del_moderate..wide)
    inv_cpg_and_short_arm: bool = False        # J3: 5'-UTR CpG exemption (I7b/inv/native/I4) + short-arm binomial abs_max
    dfam_bridge_older_primate: bool = False    # J4: I8 Dfam self-align tips + unk inv + 10-15% tight continuous bridge
    colinear_refinements: bool = False         # J5: I4 cross-model exact seam + short 3'-tip + I6 host del + micro-ov skip + long I5
    genome_learned_priors: bool = False        # J6: empirical GenomePriors replacing fixed human constants
    nested_child_resolve: bool = False         # J7: post-peel Pass-2 re-solve of sibling singletons inside the same host gap

    def any_enabled(self):
        return any(vars(self).values())


# Released LINEpedia v0.9.1 production switch set (all 7 switches ON).
V091_FULL_SWITCHES = V091Switches(
    fix_v09_bugs=True,
    inv_wide_turnaround=True,
    inv_cpg_and_short_arm=True,
    dfam_bridge_older_primate=True,
    colinear_refinements=True,
    genome_learned_priors=True,
    nested_child_resolve=True,
)


def cpg_5utr_compatible_v091(u, dn, priors=DEFAULT_PRIORS, min_len=250):
    """Directional 5'-UTR CpG deamination compatibility parameterized by GenomePriors.

    Primate/mammalian L1 5'-UTR promoter (c_start <= utr5_tip_max) is CpG-rich and mutates
    ~1.8x faster than ORF2/3'-UTR via 5mC deamination, so u.div > dn.div is strictly directional.
    """
    return (
        u.c_start <= priors.utr5_tip_max
        and u.c_end <= int(0.58 * priors.consensus_len)
        and min(u.length, dn.length) >= min_len
        and dn.div <= 7.5
        and u.div <= 13.5
        and 0.0 < (u.div - dn.div) <= 7.8
    )


def short_arm_abs_div_cap(a, b, base_abs=3.0):
    """Binomial-variance-aware |ddiv| ceiling for short inversion arms (still gated by z_div <= 2.0)."""
    mlen = min(a.length, b.length)
    if mlen >= 150:
        return base_abs
    return min(6.5, base_abs + 180.0 / max(35, mlen))


def has_distinct_3end_submodels(a, b):
    """Pure Dfam structural check: True iff both fragments carry diagnostic *_3end submodels that differ.

    RepeatMasker splits a single L1 into e.g. L1P1_orf2 + L1PA5_3end because L1PA5 has no _orf2
    submodel (so one fragment has NO _3end). By contrast, disjoint *_3end submodels on both arms
    (e.g. L1PA6_3end vs L1PA4_3end) indicate two distinct diagnostic 3'-UTRs.
    """
    if a.model == b.model:
        return False
    a3 = {s for s in a.submodels if s.endswith(("_3end", "_3endX"))}
    b3 = {s for s in b.submodels if s.endswith(("_3end", "_3endX"))}
    return bool(a3 and b3 and not (a3 & b3))


def resolve_tips_with_dfam_bridge(a, b, coords, dfam_bridge):
    """I8: Return (tip_a, tip_b), synthesizing Dfam-verified tips when .align.gz tips are absent."""
    x, y = coords.get(a.row), coords.get(b.row)
    if x and y:
        return x, y, False
    if dfam_bridge is None:
        return x, y, False
    family = clade(a.model)
    if not family or family != clade(b.model):
        return x, y, False
    if not dfam_bridge.models_homologous(a.model, b.model, a.submodels, b.submodels, min_pident=85.0):
        return x, y, False
    synth = False
    if x is None and a.frame in ("reference", "own") and a.submodels:
        if any(clade(lbl) == family for lbl in a.submodels):
            x = NativeTips(a.c_start, a.c_end, a.submodels, True)
            synth = True
    if y is None and b.frame in ("reference", "own") and b.submodels:
        if any(clade(lbl) == family for lbl in b.submodels):
            y = NativeTips(b.c_start, b.c_end, b.submodels, True)
            synth = True
    return x, y, synth


def native_pair_v091(a, b, coords, policy, clade_any=True, cross_age=True,
                     priors=DEFAULT_PRIORS, dfam_bridge=None,
                     allow_cpg_5utr=False, allow_older_primate_tight=False,
                     eff_gap=None):
    """Enhanced native_pair with I8 Dfam synthetic tips, 5'-UTR CpG, & tight 10-15% bridge."""
    if policy.model_divergence_delta < 0:
        return None
    if a.strand == b.strand and max(a.div, b.div) > policy.colinear_max_divergence:
        return None

    x, y, used_synth = resolve_tips_with_dfam_bridge(a, b, coords, dfam_bridge)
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

    # Validate resolved_tolerance before checking cross-model geometry
    for f, t in ((a, x), (b, y)):
        if f.frame != "unknown":
            shift = max(abs(f.c_start - t.start), abs(f.c_end - t.end))
            if shift > policy.resolved_tolerance:
                if not (clade_any and a.model == b.model and shift <= 250
                        and abs((f.c_end - f.c_start) - (t.end - t.start)) <= 50):
                    return None

    if a.model != b.model:
        # Check directional 5'-UTR CpG compatibility using mapped coordinates
        # Strictly colinear for cross-model pairs (on inversions, 5'-UTR CpG exemption is same-model only!)
        cpg_ok = False
        if allow_cpg_5utr and a.strand == b.strand:
            from dataclasses import replace as _rep
            ma = _rep(a, c_start=x.start, c_end=x.end)
            mb = _rep(b, c_start=y.start, c_end=y.end)
            u, dn = (ma, mb) if a.strand == "+" else (mb, ma)
            cpg_ok = cpg_5utr_compatible_v091(u, dn, priors=priors, min_len=180)

        if policy.same_age_cross_model and a.age != b.age:
            if not cross_age:
                return None
            mdiv = mean_divergence(a, b)
            mxdiv = max(a.div, b.div)
            in_low_regime = (mdiv <= priors.div_low_ceil and mxdiv <= priors.div_mid_ceil)
            if cpg_ok and mdiv <= priors.div_low_ceil + 0.5:
                pass  # Allowed via directional 5'-UTR CpG deamination!
            elif in_low_regime:
                short_cap = (short_arm_abs_div_cap(a, b, base_abs=4.5)
                             if (allow_cpg_5utr and a.strand != b.strand) else 4.5)
                if not div_compatible(a, b, z_max=2.5, abs_max=short_cap, cpg_abs_max=3.8):
                    return None
            elif allow_older_primate_tight and dfam_bridge is not None:
                # J4: Tight continuous older-primate bridge (q10..q25, e.g. 9.2-14.8%)
                # Strictly requires Dfam homology (>=85%), abutting gap, and continuous coordinates!
                if not (mdiv <= priors.div_ancient_onset + 0.5
                        and mxdiv <= priors.div_ancient_sat + 0.5
                        and dfam_bridge.models_homologous(a.model, b.model, a.submodels, b.submodels, min_pident=85.0)
                        and div_compatible(a, b, z_max=2.0, abs_max=3.0, cpg_abs_max=2.5)):
                    return None
                if eff_gap is not None and not (-20 <= eff_gap <= 6):
                    return None
                if a.strand == b.strand:
                    u_s, u_e, d_s, d_e = (x.start, x.end, y.start, y.end) if a.strand == "+" else (y.start, y.end, x.start, x.end)
                    cg = d_s - u_e
                    if not (-45 <= cg <= 45 and d_s > u_s + 20 and d_e > u_e + 20):
                        return None
                elif (a.strand, b.strand) == ("-", "+"):
                    d_plus = y.start - x.end
                    d_minus = x.start - y.end
                    ok_p = (x.start + 15 < y.start and x.end + 15 < y.end and -35 <= d_plus <= 35)
                    ok_m = (y.start + 15 < x.start and y.end + 15 < x.end and -35 <= d_minus <= 35)
                    if not (ok_p or ok_m):
                        return None
                else:
                    return None
            else:
                return None

        if abs(a.div - b.div) > policy.model_divergence_delta and not cpg_ok:
            return None
        if policy.require_exact_cross_model and (not x.exact or not y.exact) and not (x.components & y.components):
            return None
    return x, y


def v091_twin_priming_turns(left, right, eff_gap, raw_gap, tp_policy,
                            allow_overlap_gap=True, allow_delta_wear3=True,
                            allow_cross_model_turnaround=True, same_orig_model=True,
                            distinct_3end=False, fix_shadowing=False, allow_wide_del=False,
                            allow_cpg_short=False, priors=DEFAULT_PRIORS):
    """Extended biophysical turnaround rules for v0.9.1 (fixes I2 shadowing + J2 wide del + J3 CpG/short)."""
    if not tp_policy.enabled or (left.strand, right.strand) != ("-", "+"):
        return
    if not v3.model_support(left, right):
        return
    abs_div = abs(left.div - right.div)
    zd = z_div_score(left, right)
    mdiv = mean_divergence(left, right)

    for strand, inv, direct in (("+", left, right), ("-", right, left)):
        if inv.c_start + 15 >= direct.c_start or inv.c_end + 15 >= direct.c_end:
            continue
        delta = direct.c_start - inv.c_end
        # Directional 5'-UTR CpG exemption on inversions is same-model and continuous (|delta| <= 105)
        cpg_ok = (allow_cpg_short and same_orig_model and -70 <= delta <= 105
                  and cpg_5utr_compatible_v091(inv, direct, priors=priors, min_len=250))
        if abs_div > tp_policy.abs_div_max and not cpg_ok:
            continue

        # I3b: 3'-truncated or internal-junction turnaround (direct.wear3 > 90)
        # J1 bugfix: evaluate BEFORE I2 when direct.wear3 > 90 so I2 does not shadow
        # razor-tight 3'-truncated inversions while still keeping I2 as fallback for
        # 3-fragment inversions with eff_gap in (4, 15] or |delta| in (40, 105]!
        if fix_shadowing and allow_delta_wear3 and direct.wear3 > 90:
            div_ok = (zd <= 2.0 and abs_div <= 3.5) or cpg_ok
            if (inv.wear3 >= 150 and inv.length >= 60 and direct.length >= 100
                    and inv.wear3 >= direct.wear3 + 80
                    and -15 <= eff_gap <= 4 and -40 <= delta <= 40
                    and mdiv <= min(8.5, priors.div_low_ceil - 0.5) and div_ok):
                eff_zd = min(zd, 1.5) if cpg_ok else zd
                sc = 1.35 - 0.35 * log1p(abs(delta) / 16.0) - abs(eff_gap) / 35.0 - eff_zd / 4.0
                if sc > 0:
                    yield strand, "v09_inv_mid_or_trunc3", sc, delta, zd
                    continue

        # I2: Microhomology overlap (-35..-5) or short filler (+5..+15) or peeled SINE/non-L1 gap
        if allow_overlap_gap:
            if direct.wear3 <= 90 or allow_delta_wear3:
                div_ok = (
                    div_compatible(left, right, z_max=2.5, abs_max=5.5, cpg_abs_max=3.5)
                    or cpg_ok
                    or (allow_cpg_short and -10 <= eff_gap <= 2 and raw_gap <= 15
                        and mdiv <= 8.5 and zd <= 2.0 and abs_div <= short_arm_abs_div_cap(left, right, 3.5))
                )
                if (inv.wear3 >= 150 and inv.length >= 35 and direct.length >= 75
                        and -35 <= eff_gap <= 15 and -70 <= delta <= 105
                        and mdiv <= priors.div_mid_ceil - 0.5 and div_ok):
                    eff_zd = min(zd, 1.5) if cpg_ok else min(zd, 3.0)
                    sc = 1.40 - 0.36 * log1p(abs(delta) / 16.0) - abs(eff_gap) / 45.0 - eff_zd / 4.0
                    if sc > 0:
                        yield strand, "v09_inv_overlap_gap", sc, delta, zd
                        continue

        # I3a/I3b: Moderate turnaround internal deletion (105 < delta <= inv_del_moderate) or wider overlap
        if allow_delta_wear3 and (same_orig_model or allow_cross_model_turnaround):
            allow_short_here = allow_cpg_short and not distinct_3end
            abs_cap = short_arm_abs_div_cap(left, right, 3.0) if allow_short_here else 3.0
            div_ok = (zd <= 2.0 and abs_div <= abs_cap) or cpg_ok
            min_direct = 50 if (allow_short_here and direct.wear3 <= 15 and -5 <= eff_gap <= 2 and raw_gap <= 10) else 75
            if (inv.wear3 >= 150 and inv.length >= 45 and direct.length >= min_direct
                    and -15 <= eff_gap <= 2 and raw_gap <= 25
                    and (105 < delta <= priors.inv_del_moderate or -180 <= delta < -70)
                    and mdiv <= min(8.5, priors.div_low_ceil - 0.5)
                    and max(left.div, right.div) <= (13.5 if cpg_ok else min(10.5, priors.div_mid_ceil - 1.0))
                    and div_ok):
                eff_zd = min(zd, 1.5) if cpg_ok else zd
                sc = 1.35 - 0.16 * log1p(abs(delta) / 80.0) - abs(eff_gap) / 35.0 - eff_zd / 4.0
                if sc > 0:
                    yield strand, "v09_inv_turnaround_del", sc, delta, zd
                    continue

        # J2: Strictly abutting wide turnaround deletion (inv_del_moderate < delta <= inv_del_wide_abut)
        # Disallow pairs with two distinct diagnostic *_3end submodels (e.g. L1PA6_3end vs L1PA4_3end).
        if allow_wide_del and (same_orig_model or (allow_cross_model_turnaround and not distinct_3end)):
            abs_cap = short_arm_abs_div_cap(left, right, 3.2 if same_orig_model else 2.8) if allow_cpg_short else (3.2 if same_orig_model else 2.8)
            div_ok = (zd <= 2.0 and abs_div <= abs_cap)
            if (inv.wear3 >= 150 and inv.length >= 60 and direct.length >= 75
                    and -10 <= eff_gap <= 2 and raw_gap <= 5
                    and priors.inv_del_moderate < delta <= priors.inv_del_wide_abut
                    and mdiv <= min(8.5, priors.div_low_ceil - 0.5)
                    and max(left.div, right.div) <= min(10.5, priors.div_mid_ceil - 1.0)
                    and div_ok):
                sc = 1.25 - 0.14 * log1p(abs(delta) / 250.0) - abs(eff_gap) / 30.0 - zd / 4.0
                if sc > 0:
                    yield strand, "v091_inv_wide_del", sc, delta, zd
                    continue

        # I3b: 3'-truncated or internal-junction turnaround (direct.wear3 > 90)
        if allow_delta_wear3:
            div_ok = (zd <= 2.0 and abs_div <= 3.5) or cpg_ok
            if (inv.wear3 >= 150 and direct.wear3 > 90
                    and inv.length >= 60 and direct.length >= 100
                    and inv.wear3 >= direct.wear3 + 80
                    and -15 <= eff_gap <= 4 and -40 <= delta <= 40
                    and mdiv <= min(8.5, priors.div_low_ceil - 0.5) and div_ok):
                eff_zd = min(zd, 1.5) if cpg_ok else zd
                sc = 1.35 - 0.35 * log1p(abs(delta) / 16.0) - abs(eff_gap) / 35.0 - eff_zd / 4.0
                if sc > 0:
                    yield strand, "v09_inv_mid_or_trunc3", sc, delta, zd
                    continue


def colinear_internal_deletion_v091(a, b, eff_gap, same_orig_model=True,
                                    allow_cpg_cross=False, allow_refinements=False,
                                    priors=DEFAULT_PRIORS):
    """Enhanced I4 with J3 5'-UTR CpG cross-model & J5 refinements (exact-seam cross-model, short 3'-tip)."""
    if a.strand != b.strand or not v3.model_support(a, b):
        return None
    u, dn = (a, b) if a.strand == "+" else (b, a)
    if u.wear3 <= 35:
        return None
    if dn.c_start <= u.c_start + 15 or dn.c_end <= u.c_end + 15:
        return None
    c_gap = dn.c_start - u.c_end
    mdiv = mean_divergence(a, b)
    cpg_ok = (cpg_5utr_compatible_v091(u, dn, priors=priors, min_len=180 if allow_cpg_cross else 400)
              if (same_orig_model or allow_cpg_cross) else False)

    # Branch A: Exact-seam unmasked-insertion rescue
    # J5: allow same-clade cross-model (e.g. L1P1 + L1PA4) and widen |c_gap| <= 30 for long (>=400 bp) frags
    max_egap = 500 if allow_refinements else 450
    max_cgap = 30 if (allow_refinements and min(a.length, b.length) >= 400) else 15
    model_ok_a = same_orig_model or (allow_refinements and min(a.length, b.length) >= 400 and mdiv <= priors.div_low_ceil)
    if (model_ok_a and 10 < eff_gap <= max_egap and -max_cgap <= c_gap <= max_cgap
            and min(a.length, b.length) >= 350 and mdiv <= priors.div_mid_ceil - 1.0
            and (div_compatible(a, b, z_max=2.5, abs_max=4.0, cpg_abs_max=3.5) or cpg_ok)):
        zd = z_div_score(a, b)
        eff_zd = min(zd, 1.5) if cpg_ok else min(zd, 3.0)
        sc = 2.10 - 0.25 * log1p(eff_gap / 60.0) - abs(c_gap) / 22.0 - eff_zd / 6.0
        return (sc, c_gap, zd) if sc > 0 else None

    # Branch B: Abutting colinear internal deletion (-25 <= eff_gap <= 10, or <= 40 for long same-model >=500bp)
    long_same_filler = (
        allow_refinements and same_orig_model and 10 < eff_gap <= 40
        and min(a.length, b.length) >= 500 and mdiv <= 12.5
    )
    if not (-25 <= eff_gap <= 10) and not long_same_filler:
        return None
    short_3tip = (
        allow_refinements and 40 <= dn.length < 75 and dn.wear3 <= 15
        and u.length >= 200 and -10 <= eff_gap <= 2
        and mdiv <= 8.5 and div_compatible(a, b, z_max=2.0, abs_max=4.0)
    )
    if min(a.length, b.length) < 75 and not short_3tip:
        return None
    max_cgap_b = int(0.86 * priors.consensus_len) if (cpg_ok and allow_cpg_cross) else int(0.82 * priors.consensus_len)
    if not (50 <= c_gap <= max_cgap_b):
        return None

    mid_i4_ceil = min(11.0, priors.div_mid_ceil - 0.5) if priors.source != "default" else 11.0
    if not same_orig_model:
        if cpg_ok and -18 <= eff_gap <= 6 and mdiv <= priors.div_low_ceil:
            pass
        elif not (mdiv <= 7.5 and -18 <= eff_gap <= 2
                  and div_compatible(a, b, z_max=2.0, abs_max=3.5, cpg_abs_max=2.8)):
            return None
    elif mdiv > mid_i4_ceil:
        if not (mdiv <= priors.div_ancient_onset + 0.5 and (-10 <= eff_gap <= 1 or long_same_filler)
                and min(a.length, b.length) >= 150 and c_gap <= 3800
                and div_compatible(a, b, z_max=1.8, abs_max=3.5, cpg_abs_max=2.8)):
            return None
    else:
        if not (div_compatible(a, b, z_max=2.5, abs_max=4.8, cpg_abs_max=4.2) or cpg_ok):
            return None

    zd = z_div_score(a, b)
    gap_pen = max(0.0, eff_gap) / 20.0 + max(0.0, -eff_gap) / 90.0
    eff_zd = min(zd, 1.5) if cpg_ok else min(zd, 3.0)
    sc = 2.35 - 0.16 * log1p(c_gap / 100.0) - gap_pen - eff_zd / 6.0 - (0.0 if cpg_ok else abs(a.div - b.div) / 12.0)
    return (sc, c_gap, zd) if sc > 0 else None


def colinear_advancing_overlap_v091(a, b, eff_gap, allow_long_shift=False):
    """I5 + J5: Strictly advancing colinear overlap (guaranteed non-trap).

    Extends -220 <= c_gap < -55 down to -600 ONLY for long (>=800 bp) low-div (<=8.0%)
    strictly abutting pairs advancing by >=500 bp on BOTH 5' and 3' ends (e.g. L1HS+L1PA2
    own-frame shift). Mathematically disjoint from reverse-order traps.
    """
    if a.strand != b.strand or not v3.model_support(a, b):
        return None
    if not (-25 <= eff_gap <= 4) or min(a.length, b.length) < 75:
        return None
    u, dn = (a, b) if a.strand == "+" else (b, a)
    if u.wear3 <= 35:
        return None
    if dn.c_start <= u.c_start + 50 or dn.c_end <= u.c_end + 50:
        return None
    c_gap = dn.c_start - u.c_end
    mdiv = mean_divergence(a, b)
    if -220 <= c_gap < -55:
        if mdiv > 11.5:
            return None
        if not div_compatible(a, b, z_max=2.2, abs_max=4.2, cpg_abs_max=3.5):
            return None
    elif (allow_long_shift and -600 <= c_gap < -220
          and min(a.length, b.length) >= 800
          and dn.c_start > u.c_start + 500 and dn.c_end > u.c_end + 500
          and mdiv <= 8.0 and div_compatible(a, b, z_max=2.0, abs_max=3.5, cpg_abs_max=3.0)):
        pass
    else:
        return None
    zd = z_div_score(a, b)
    gap_pen = max(0.0, eff_gap) / 20.0 + max(0.0, -eff_gap) / 90.0
    sc = 1.80 - 0.20 * log1p(abs(c_gap) / 40.0) - gap_pen - min(zd, 3.0) / 5.0
    return (sc, c_gap, zd) if sc > 0 else None


def age_aware_colinear_penalty_v091(a, b, eff_gap, c_gap, priors=DEFAULT_PRIORS):
    """I7a parameterized by GenomePriors (div_ancient_onset & div_ancient_sat)."""
    mdiv = mean_divergence(a, b)
    if mdiv < priors.div_ancient_onset:
        return 0.0
    w = min(1.0, (mdiv - priors.div_ancient_onset) / 10.0)
    pen = 0.0
    if eff_gap > 25:
        pen += w * 0.90 * log1p((eff_gap - 25) / 25.0)
    if min(a.length, b.length) < 45:
        pen += w * 1.40 * (45 - min(a.length, b.length)) / 25.0
    if mdiv >= priors.div_ancient_sat and c_gap > 150:
        w2 = min(1.0, (mdiv - priors.div_ancient_sat) / 8.0)
        pen += w2 * 0.85 * log1p((c_gap - 150) / 100.0)
    return pen


def ancient_non_tsd_inv_reject_v091(a, b, eff_gap, delta, allow_cpg_exempt=False,
                                    allow_older_primate=False, priors=DEFAULT_PRIORS):
    """I7b with J3 directional 5'-UTR CpG exemption, J4 older-primate tight allowance, and GenomePriors."""
    mdiv = mean_divergence(a, b)
    cpg_ok = False
    if allow_cpg_exempt and a.model == b.model and -70 <= delta <= 105 and (a.strand, b.strand) == ("-", "+"):
        cpg_ok = (cpg_5utr_compatible_v091(a, b, priors=priors, min_len=250)
                  or cpg_5utr_compatible_v091(b, a, priors=priors, min_len=250))
    if abs(a.div - b.div) > 2.5 and z_div_score(a, b) > 3.0 and not cpg_ok:
        return True
    if mdiv >= priors.div_mid_ceil:
        # Preserve v0.9's exact tight same-model ancient allowance at ALL divergences!
        v09_ok = (-5 <= eff_gap <= 2 and -20 <= delta <= 20 and a.model == b.model and z_div_score(a, b) <= 1.5)
        max_g = 12 if a.model == b.model else 4
        older_ok = (allow_older_primate and -10 <= eff_gap <= max_g and -35 <= delta <= 35
                    and z_div_score(a, b) <= (1.6 if a.model == b.model else 1.8)
                    and mdiv <= priors.div_ancient_onset + 0.5)
        if not (v09_ok or older_ok):
            return True
    return False
