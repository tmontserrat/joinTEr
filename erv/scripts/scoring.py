#!/usr/bin/env python3
"""
Transparent, auditable seam scoring and exact K-best laminar provirus DP
for Agent Neon ("peel, then chain like exons") — v0.2.

Every score is a short written sum of named terms:
  S(A->B) = S_base + S_chance + S_age + S_family + S_peel
            + S_del + S_extra + S_restart + S_support
"""

import bisect
import math
from seq_utils import SingleConsensusAligner

_CONS_ALIGNERS, _LTR_COMPAT_INTS, _CROSS_SIBS = {}, {}, {}


def _get_cons_aligner(ev):
    cseqs = ev.get("cons_seqs")
    if not cseqs:
        return None
    aln = _CONS_ALIGNERS.get(id(cseqs))
    if aln is None:
        aln = _CONS_ALIGNERS[id(cseqs)] = SingleConsensusAligner(cseqs)
    return aln


def _get_ltr_age_cands(ev, ltr_model, int_model):
    lic = ev.get("ltr_int_compat")
    if lic and id(lic) not in _LTR_COMPAT_INTS:
        tmp = {}
        for (im, lm), lo in lic.items():
            tmp.setdefault(lm, []).append((lo, im))
        _LTR_COMPAT_INTS[id(lic)] = {lm: [im for _, im in sorted(v, reverse=True)] for lm, v in tmp.items()}
    cc = ev.get("cross_compat")
    if cc and id(cc) not in _CROSS_SIBS:
        tmp = {}
        for (ma, mb) in cc:
            tmp.setdefault(ma, set()).add(mb)
            tmp.setdefault(mb, set()).add(ma)
        _CROSS_SIBS[id(cc)] = {m: sorted(s) for m, s in tmp.items()}
    cands = list(_LTR_COMPAT_INTS.get(id(lic), {}).get(ltr_model, ())) if lic else []
    if cc:
        cands.extend(s for s in _CROSS_SIBS.get(id(cc), {}).get(int_model, ()) if s not in cands)
    return [c for c in cands if c != int_model]


def div_zscore(div_a, len_a, div_b, len_b, sigma_sys):
    pa = max(0.005, min(0.5, div_a / 100.0))
    pb = max(0.005, min(0.5, div_b / 100.0))
    pbar = 0.5 * (pa + pb)
    se = math.sqrt(pbar * (1.0 - pbar) * (1.0 / max(30, len_a) + 1.0 / max(30, len_b)) + sigma_sys ** 2)
    return abs(pa - pb) / se


def local_density(sorted_pos, pos, chrom_len, fam_total, genome_len, window):
    """Empirical-Bayes smoothed local Poisson rate (fragments / bp)."""
    if not sorted_pos:
        return max(1.0, fam_total) / max(1.0, genome_len)
    lo = bisect.bisect_left(sorted_pos, pos - window // 2)
    hi = bisect.bisect_right(sorted_pos, pos + window // 2)
    n_loc = max(0, (hi - lo) - 2)
    w_eff = min(chrom_len, window)
    lam_g = max(1.0, fam_total) / max(1.0, genome_len)
    prior_w = float(window)
    return (n_loc + lam_g * prior_w) / (w_eff + prior_w)


def _match_recurrent_junction(fa, fb, g_coll, ev, want_kind, allow_h2b=True, f2_hom=True,
                              fasta=None, chrom=None, ne_starts=None, ne_list=None,
                              m_val=0, c1_guard=False):
    """Unified lookup for recurrent junctions ('cross'->ni|None; 'del'->scale; 'ins'->(scale,tag); 'cross_ins'->(scale,tag,h4b))."""
    rj = ev.get("recurrent_junctions", {})
    ikc = (f2_hom and want_kind in ("ins", "cross_ins") and ev.get("ins_key_cons")) or None
    pairs = [((fa["frame_model"], fa["cons_end"], False), (fb["frame_model"], fb["cons_start"], False))]
    if want_kind == "cross_ins":
        afa, afb = fa.get("alt_frame"), fb.get("alt_frame")
        al = [pairs[0][0]] + ((afa and [(afa[0], afa[2], True)]) or [])
        bl = [pairs[0][1]] + ((afb and [(afb[0], afb[1], True)]) or [])
        pairs = [(a, b) for a in al for b in bl]
    best, best_tag, best_st = 1.0, "", None
    for (ma, ce_a, af), (mb, cs_b, bf) in pairs:
        for rec in rj.get((ma, mb), ()):
            kind, med_ce, med_cs, med_g, scale, ni = rec[:6]
            src = (len(rec) > 6 and rec[6]) or "count"
            has_cons = bool(ikc and (not c1_guard or src != "count") and (kind, ma, mb, med_ce, med_cs) in ikc)
            tol = 15 + 30 * has_cons
            if kind != want_kind or (want_kind == "ins" and src == "homology" and not allow_h2b) or (c1_guard and want_kind == "ins" and not has_cons and abs(m_val) > 50) or abs(ce_a - med_ce) > tol or abs(cs_b - med_cs) > tol:
                continue
            if want_kind != "del" and abs(g_coll - med_g) > max(20, int(0.20 * med_g)):
                continue
            if has_cons and not __import__("learn_h2b_homology").check_seam_hom_cached(fa, fb, ev, kind, ma, mb, med_ce, med_cs, fasta, chrom, ne_starts, ne_list):
                continue
            if want_kind == "cross":
                return ni
            if scale < best:
                best, best_st = scale, (len(rec) >= 11 and rec[7:11]) or None
                w_sfx = "_w45" * (has_cons and max(abs(ce_a - med_ce), abs(cs_b - med_cs)) > 15)
                best_tag = f"recur_{want_kind}:{src}{'_frame' * bool(af or bf)}{w_sfx}:{ni}"
    return {"cross": None, "del": best, "cross_ins": (best, best_tag, best_st)}.get(want_kind, (best, best_tag))


def _domain_order_fallback(fa, fb, g_coll, ev):
    """
    Use 2 fallback for non-sibling internal-internal seams: check whether same-strand
    retroviral protein domains advance in Gag->Pro->RT->RH->IN->Env-TM order at a
    compatible genomic distance (or split one profile forward with <=30% overlap).
    Strictly returns None (NA, no effect) if either side lacks a domain or does not advance;
    NEVER vetoes on duplication/inversion (keeps Use 1 audit 100% independent).
    """
    fdoms = ev.get("frag_domains")
    if not fdoms:
        return None
    st = fa["strand"]
    da = [h for h in fdoms.get(fa["fkey"], ()) if h["strand"] == st]
    db = [h for h in fdoms.get(fb["fkey"], ()) if h["strand"] == st]
    if not (da and db):
        return None
    ha = max(da, key=lambda h: (h["rank"], h["hmm_to"]))
    hb = min(db, key=lambda h: (h["rank"], h["hmm_from"]))
    if hb["rank"] > ha["rank"]:
        max_span = 1200 + 2500 * (hb["rank"] - ha["rank"])
        if g_coll <= max_span:
            return (f"{ha['domain']}->{hb['domain']}", max(0, g_coll))
    elif hb["rank"] == ha["rank"] and hb["profile"] == ha["profile"] and hb["hmm_from"] > ha["hmm_from"]:
        ov_aa = max(0, min(ha["hmm_to"], hb["hmm_to"]) - max(ha["hmm_from"], hb["hmm_from"]) + 1)
        min_l = max(1, min(ha["hmm_to"] - ha["hmm_from"] + 1, hb["hmm_to"] - hb["hmm_from"] + 1))
        if ov_aa / min_l <= 0.30 and g_coll <= 1500:
            return (f"{ha['domain']}_split", 0)
    return None


def check_partner_compat(int_model, ltr_model, ltr_len, ltr_cov, ev, params):
    """
    Check LTR <-> internal partner compatibility from the genome-learned tight-adjacency
    log-odds compatibility graph (no hand-made partner tables).
    Returns (compatible, compat_type, family_penalty, frame_disagree_flag, resolved_int_model).
    """
    lo = ev.get("ltr_int_compat", {}).get((int_model, ltr_model))
    if lo is None:
        return False, "incompatible", -99.0, False, int_model
    is_micro_ltr = (ltr_len < params["min_ltr_weak_partner_bp"] and ltr_cov < 0.15)
    if is_micro_ltr and lo < 2.0:
        return False, "micro_ltr_blocked", -99.0, False, int_model
    pen = -params["w_fam_compat"] * max(0.0, 3.0 - lo)
    return True, f"compat_lo({lo:.2f})", pen, False, int_model


def compute_peeled_insertions(gs, ge, max_host_div, ne_starts, ne_list,
                              peeled_erv_starts, peeled_erv_spans, params,
                              fasta=None, chrom=None, te_tsd_fn=None):
    """
    Compute supported excised insertion length I (union bp, zero double-counting)
    strictly inside gap [gs, ge] (1-based inclusive) using fast binary search.
    """
    if ge < gs:
        return {"I_nonerv": 0, "I_erv": 0, "I_total": 0, "n_nonerv": 0, "n_erv": 0, "peel_cost": 0.0, "peeled_erv_ids": [], "peel_sources": []}

    erv_intervals = []
    peeled_erv_ids = []
    peel_cost = 0.0
    peel_sources = []
    div_tol = params["div_peel_tol"]
    div_comp_tol = params.get("div_peel_complete_tol", 10.0)

    # 1. Already-peeled ERV elements inside [gs, ge] via binary search
    #    v0.4 strict containment: es >= gs - 2 and ee <= ge + 2 (eliminates nesting-geometry overhangs!)
    p1_dedup = bool(params.get("enable_v06_peel_skip_and_cost", False))
    cost_by_sup = {"tsd": params["w_peel_tsd"], "complete": params["w_peel_struct"]}
    if peeled_erv_spans:
        idx = bisect.bisect_left(peeled_erv_starts, gs - 40000)
        n_pe = len(peeled_erv_spans)
        raw_pe = []
        while idx < n_pe:
            es, ee, ediv, esup, eid = peeled_erv_spans[idx]
            if es > ge + 2:
                break
            if es >= gs - 2 and ee <= ge + 2:
                ov_s = max(es, gs)
                ov_e = min(ee, ge)
                if ov_e >= ov_s:
                    raw_pe.append((es, ee, esup, eid, ov_s, ov_e))
            idx += 1
        if p1_dedup and len(raw_pe) > 1:
            raw_pe.sort(key=lambda x: (x[0], -(x[1] - x[0])))
            kept_pe = []
            for rec in raw_pe:
                if not any(ks - 2 <= rec[0] and rec[1] <= ke + 2 for ks, ke, *_ in kept_pe):
                    kept_pe.append(rec)
            raw_pe = kept_pe
        for es, ee, esup, eid, ov_s, ov_e in raw_pe:
            erv_intervals.append((ov_s, ov_e))
            peeled_erv_ids.append(eid)
            peel_cost -= cost_by_sup.get(esup, params["w_peel_weak"])
            peel_sources.append(f"ERV:{eid}({esup})")

    erv_merged = []
    if erv_intervals:
        erv_intervals.sort()
        erv_merged = [list(erv_intervals[0])]
        for s, e in erv_intervals[1:]:
            if s <= erv_merged[-1][1] + 1:
                erv_merged[-1][1] = max(erv_merged[-1][1], e)
            else:
                erv_merged.append([s, e])
    I_erv = sum(e - s + 1 for s, e in erv_merged)

    # 2. Wave-0 non-ERV mobile TEs & bounded microsatellite expansions inside [gs, ge]
    ne_intervals = []
    n_ne_events = 0
    seen_rm_ids = set()
    if ne_list:
        idx = bisect.bisect_left(ne_starts, gs - 50)
        n_ne = len(ne_list)
        while idx < n_ne:
            beg, end, strand, rm_id, div, fam_top, cls, rep_name, cons_cov, rl, is_mobile, is_simple = ne_list[idx]
            if beg > ge + 50:
                break
            ov_s = max(beg, gs)
            ov_e = min(end, ge)
            if ov_e >= ov_s:
                ov_len = ov_e - ov_s + 1
                if ov_len / max(1, end - beg + 1) >= params["non_erv_min_ov_frac"]:
                    in_erv = False
                    for es, ee in erv_merged:
                        if beg >= es - 10 and end <= ee + 10:
                            in_erv = True
                            break
                    if not in_erv:
                        if is_mobile:
                            is_complete_te = (cons_cov >= 0.70 or (fam_top == "LINE" and rl <= 150))
                            age_ok = (
                                (div <= max_host_div + div_tol)
                                or (is_complete_te and div <= max_host_div + div_comp_tol)
                                or (fam_top in ("SINE", "Retroposon") and div <= 16.0)
                            )
                            has_tsd = False
                            if not age_ok and fasta is not None and te_tsd_fn is not None:
                                has_tsd = te_tsd_fn(fasta, chrom, beg, end, fam_top)
                                age_ok = has_tsd
                            if age_ok:
                                ne_intervals.append((ov_s, ov_e))
                                if rm_id not in seen_rm_ids:
                                    seen_rm_ids.add(rm_id)
                                    n_ne_events += 1
                                    if has_tsd or (is_complete_te and div <= max_host_div):
                                        peel_cost -= params["w_peel_tsd"]
                                    else:
                                        peel_cost -= params["w_peel_struct"]
                                    if len(peel_sources) < 5:
                                        peel_sources.append(f"TE:{fam_top}:{rep_name}")
                        elif is_simple and (end - beg + 1) <= params.get("simple_repeat_max_bp", 1500):
                            ne_intervals.append((ov_s, ov_e))
                            if rm_id not in seen_rm_ids:
                                seen_rm_ids.add(rm_id)
                                n_ne_events += 1
                                peel_cost -= params["w_peel_struct"] * 0.5
                                if len(peel_sources) < 5:
                                    peel_sources.append(f"SR:{rep_name}")
            idx += 1

    all_iv = [(s, e) for s, e in erv_merged] + ne_intervals
    if not all_iv:
        I_total = 0
        I_nonerv = 0
    else:
        all_iv.sort()
        merged = [list(all_iv[0])]
        for s, e in all_iv[1:]:
            if s <= merged[-1][1] + 1:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        I_total = sum(e - s + 1 for s, e in merged)
        I_nonerv = max(0, I_total - I_erv)

    peel_cost = max(-4.5, peel_cost)
    return {
        "I_nonerv": I_nonerv,
        "I_erv": I_erv,
        "I_total": I_total,
        "n_nonerv": n_ne_events,
        "n_erv": len(peeled_erv_ids),
        "peel_cost": round(peel_cost, 3),
        "peeled_erv_ids": peeled_erv_ids,
        "peel_sources": peel_sources,
        "erv_merged": erv_merged,
    }


def evaluate_seam(fa, fb, ev, params, ne_starts, ne_list,
                  peeled_erv_starts, peeled_erv_spans,
                  pos_by_model_strand, fam_counts, chrom_len, genome_len,
                  skipped_frags=(), fasta=None, chrom=None, te_tsd_fn=None,
                  self_tsd_cache=None, self_tsd_fn=None):
    """
    Evaluate a candidate transcriptional 5'->3' seam (fa -> fb) on the same chrom & strand.
    skipped_frags: tuple of unpeeled same-strand ERV fragments strictly between fa and fb.
    """
    if fa["strand"] != fb["strand"]:
        return None

    # v0.4 Transcription-order & containment guard (fixes NEON_E0010113 case):
    # Disallow joining two fragments where one is 100% genomically contained inside the other,
    # and enforce strict start-order monotonicity in transcriptional orientation.
    if (fb["start"] >= fa["start"] and fb["end"] <= fa["end"]) or (fa["start"] >= fb["start"] and fa["end"] <= fb["end"]):
        return None
    strand = fa["strand"]
    if strand == "+" and fb["start"] < fa["start"]:
        return None
    if strand == "-" and fb["start"] > fa["start"]:
        return None

    for fx in (fa, fb):
        if fx["is_non_erv"]:
            if not (fx["competition_relabel"]
                    and fx["relabel_host_bits"] >= params["relabel_min_host_bits"]
                    and (fx["relabel_host_bits"] - fx["relabel_own_bits"]) >= params["relabel_min_margin_bits"]):
                return None

    if strand == "+":
        g_raw = fb["start"] - fa["end"] - 1
        gs, ge = fa["end"] + 1, fb["start"] - 1
    else:
        g_raw = fa["start"] - fb["end"] - 1
        gs, ge = fb["end"] + 1, fa["start"] - 1

    if g_raw < -500 or g_raw > params["max_raw_span_cluster"]:
        return None

    pa, pb = fa["part"], fb["part"]
    if pa == "internal" and pb == "internal":
        seam_type = "int_int"
        max_g_coll = params["max_collapsed_gap_int"]
        s_base = params["S_base_int_int"]
    elif pa == "LTR" and pb == "internal":
        seam_type = "5LTR_int"
        max_g_coll = params["max_collapsed_gap_ltr_int"]
        s_base = params["S_base_ltr"]
    elif pa == "internal" and pb == "LTR":
        seam_type = "int_3LTR"
        max_g_coll = params["max_collapsed_gap_ltr_int"]
        s_base = params["S_base_ltr"]
    elif pa == "LTR" and pb == "LTR":
        seam_type = "LTR_LTR"
        max_g_coll = params["max_collapsed_gap_ltr_ltr"]
        s_base = params["S_base_ltr"]
    else:
        return None

    prom = (not params.get("disable_h3_promiscuous_models", False) and ev.get("promiscuous_models")) or ()
    is_prom_xcls = (fa["eff_class"] != fb["eff_class"] and seam_type == "int_int" and (fa["frame_model"] in prom or fb["frame_model"] in prom))
    if fa["eff_class"] != fb["eff_class"] and not is_prom_xcls:
        return None

    # 1. Compute peeled intervening insertions I (Wave-0 non-ERV + already-peeled ERVs) first
    #    so distant pairs exceeding max_g_coll are rejected before any sequence alignment!
    max_div = max(fa["div"], fb["div"])
    if params.get("disable_peeling", False):
        peel = {"I_nonerv": 0, "I_erv": 0, "I_total": 0, "n_nonerv": 0, "n_erv": 0, "peel_cost": 0.0, "peeled_erv_ids": [], "peel_sources": []}
    else:
        peel = compute_peeled_insertions(gs, ge, max_div, ne_starts, ne_list, peeled_erv_starts, peeled_erv_spans, params, fasta=fasta, chrom=chrom, te_tsd_fn=te_tsd_fn)
    g_coll = g_raw - peel["I_total"]
    if g_coll > max_g_coll:
        return None

    # 2. Family compatibility & consensus missing sequence m (with on-the-fly single-consensus alignment)
    fam_compat = ""
    s_family = 0.0
    frame_disagree = False
    div_a_eff, div_b_eff = fa["div"], fb["div"]
    cons_aln = _get_cons_aligner(ev)
    cross_compat = ev.get("cross_compat", {})

    if seam_type in ("int_int", "LTR_LTR"):
        ma, mb = fa["frame_model"], fb["frame_model"]
        if ma == mb:
            fam_compat = "same_model"
            ps = fb["cons_start"]
            m = ps - fa["cons_end"] - 1
        else:
            lo = cross_compat.get((ma, mb))
            lo_sym = lo if lo is not None else cross_compat.get((mb, ma))
            can_align = cons_aln is not None and (lo_sym is not None or g_coll <= 5000)
            r_ba = cons_aln.align_frag(fb, fasta, chrom, ma, "5p") if can_align else None
            r_ab = cons_aln.align_frag(fa, fasta, chrom, mb, "3p") if can_align else None
            if r_ba or r_ab:
                # Keep the single consensus that aligns both pieces best; measure m and divergence on it!
                if r_ba and (not r_ab or r_ba[0] >= r_ab[0]):
                    ps = r_ba[1]
                    m = ps - fa["cons_end"] - 1
                    div_b_eff = r_ba[3]
                    win_sc = r_ba[0]
                else:
                    ps = fb["cons_start"]
                    m = ps - r_ab[2] - 1
                    div_a_eff = r_ab[3]
                    win_sc = r_ab[0]
                s_family = -params["w_fam_compat"] * max(0.0, 3.0 - lo_sym) if lo_sym is not None else -params["w_fam_compat"] * 1.5
                fam_compat = f"single_cons({win_sc:.0f})"
                frame_disagree = True
            elif lo is not None and lo >= 2.0 and g_coll <= 1500:
                ps = 1
                m = 0
                s_family = -params["w_fam_compat"] * max(0.5, 3.0 - lo)
                fam_compat = f"cross_compat({lo:.2f})"
                frame_disagree = True
            else:
                if seam_type == "LTR_LTR":
                    return None
                dom_ok = _domain_order_fallback(fa, fb, g_coll, ev)
                if dom_ok is not None:
                    ps = 1
                    m = dom_ok[1]
                    s_family = -params["w_fam_compat"] * 1.5
                    fam_compat = f"dom_order({dom_ok[0]})"
                    frame_disagree = True
                else:
                    junc_n = _match_recurrent_junction(fa, fb, g_coll, ev, "cross")
                    ps = 1
                    m = 0
                    if junc_n is not None:
                        s_family = -params["w_fam_compat"] * 1.5
                        fam_compat = f"exact_junc({junc_n})"
                    else:
                        s_family = -params.get("w_fam_nonsib", 5.0)
                        fam_compat = "nonsib_fallback"
                    frame_disagree = True
        if seam_type == "LTR_LTR":
            ca = min(1.0, (fa["cons_end"] - fa["cons_start"] + 1) / max(1, fa["frame_model_len"]))
            cb = min(1.0, (fb["cons_end"] - fb["cons_start"] + 1) / max(1, fb["frame_model_len"]))
            if m < -max(params["ov_tol"], 80) or (fa["cons_end"] >= fa["frame_model_len"] - 10 and ps <= 15) or (ca >= 0.70 and cb >= 0.70) or ca + cb > 1.35:
                return None

    elif seam_type in ("5LTR_int", "int_3LTR"):
        f_ltr, f_int = (fa, fb) if seam_type == "5LTR_int" else (fb, fa)
        ltr_len = f_ltr["end"] - f_ltr["start"] + 1
        ltr_cov = (f_ltr["cons_end"] - f_ltr["cons_start"] + 1) / max(1, f_ltr["frame_model_len"])
        ok, fam_compat, s_family, frame_disagree, _ = check_partner_compat(
            f_int["frame_model"], f_ltr["frame_model"], ltr_len, ltr_cov, ev, params
        )
        cs_int, ce_int, int_len = f_int["cons_start"], f_int["cons_end"], f_int["frame_model_len"]
        if not ok:
            if ltr_len < params["min_ltr_weak_partner_bp"] and ltr_cov < 0.15:
                return None
            # On-the-fly single-consensus rescue against the LTR's genome-learned partner(s)
            rescued = None
            if cons_aln is not None and g_coll <= 3000:
                edge = "5p" if seam_type == "5LTR_int" else "3p"
                for cand_int in ev.get("ltr_top_ints", {}).get(f_ltr["frame_model"], ()):
                    ra = cons_aln.align_frag(f_int, fasta, chrom, cand_int, edge)
                    if ra is not None and ra[0] >= 70.0 and ra[3] <= 40.0:
                        if rescued is None or ra[0] > rescued[0]:
                            rescued = (ra[0], cand_int, ra)
            if rescued is not None:
                _, cand_int, ra = rescued
                cs_int, ce_int = ra[1], ra[2]
                int_len = len(ev["cons_seqs"].get(cand_int, "")) or f_int["frame_model_len"]
                if seam_type == "5LTR_int":
                    div_b_eff = ra[3]
                else:
                    div_a_eff = ra[3]
                fam_compat = f"single_cons_partner({cand_int}:{ra[0]:.0f})"
                s_family = -params["w_fam_compat"] * 1.5
                frame_disagree = True
            else:
                junc_n = _match_recurrent_junction(fa, fb, g_coll, ev, "cross")
                if junc_n is not None:
                    fam_compat = f"exact_junc({junc_n})"
                    s_family = -params["w_fam_compat"] * 1.5
                else:
                    fam_compat = "nonsib_fallback"
                    s_family = -params.get("w_fam_nonsib", 5.0)
                frame_disagree = True
        if seam_type == "5LTR_int":
            m = (f_ltr["frame_model_len"] - f_ltr["cons_end"]) + (cs_int - 1)
        else:
            m = max(0, int_len - ce_int) + (f_ltr["cons_start"] - 1)

    # 2b. Non-double-counting of unpeeled ERV fragments strictly inside (gs, ge):
    unpeeled_erv_bp = 0
    skip_int_penalty = 0.0
    p1_skip_guard = bool(params.get("enable_v06_peel_skip_and_cost", False))
    erv_m_ivs = peel.get("erv_merged", ())
    unpeeled_sk_frags = []
    if skipped_frags and ge >= gs:
        for sf in skipped_frags:
            ov_s = max(sf["start"], gs)
            ov_e = min(sf["end"], ge)
            if ov_e >= ov_s and not (p1_skip_guard and any(es - 2 <= sf["start"] and sf["end"] <= ee + 2 for es, ee in erv_m_ivs)):
                unpeeled_erv_bp += (ov_e - ov_s + 1)
                unpeeled_sk_frags.append((ov_s, ov_e, sf))
                if sf["part"] == "internal" and sf["eff_class"] == fa["eff_class"]:
                    skip_int_penalty -= params.get("w_skip_unpeeled_int", 3.0)

    # F1 (v0.8 overnight, behind internal_ltr_not_end=True): Fix (i) skip-as-insert.
    # When an int_int seam of the same model is continuous (|m| <= 50) across unpeeled LTR-only
    # fragment(s), subtract the merged skipped LTR span from g_coll for r_extra & S_chance and
    # charge standard frozen peel cost (no hand-made join bonus).
    f1_skipped_ltr = False
    f1_skip_peel_cost = 0.0
    f1_skipped_ltr_fkeys = ()
    g_coll_eff = g_coll
    if (
        params.get("internal_ltr_not_end", False)
        and seam_type == "int_int"
        and fa["frame_model"] == fb["frame_model"]
        and abs(m) <= 50
        and unpeeled_sk_frags
        and all(sf["part"] == "LTR" for _, _, sf in unpeeled_sk_frags)
    ):
        ivs_l = sorted((s_, e_) for s_, e_, _ in unpeeled_sk_frags)
        m_l = [list(ivs_l[0])]
        for s_, e_ in ivs_l[1:]:
            if s_ <= m_l[-1][1] + 1:
                m_l[-1][1] = max(m_l[-1][1], e_)
            else:
                m_l.append([s_, e_])
        ltr_skip_bp = sum(e_ - s_ + 1 for s_, e_ in m_l)
        g_coll_eff = max(0, g_coll - ltr_skip_bp)
        f1_skipped_ltr = True
        f1_skipped_ltr_fkeys = tuple(sf["fkey"] for _, _, sf in unpeeled_sk_frags)
        # Standard frozen peel cost: w_peel_tsd if skipped LTR carries own TSD, else w_peel_struct
        ltr_has_own_tsd = False
        if self_tsd_fn is not None and fasta is not None and chrom is not None:
            l_s0 = min(sf["start"] for _, _, sf in unpeeled_sk_frags)
            l_e0 = max(sf["end"] for _, _, sf in unpeeled_sk_frags)
            sf0 = unpeeled_sk_frags[0][2]
            sf1 = unpeeled_sk_frags[-1][2]
            w5_l = max(0, sf0["cons_start"] - 1) if sf0["strand"] == "+" else max(0, sf1["frame_model_len"] - sf1["cons_end"])
            w3_l = max(0, sf1["frame_model_len"] - sf1["cons_end"]) if sf0["strand"] == "+" else max(0, sf0["cons_start"] - 1)
            if max(w5_l, w3_l) <= params.get("self_tsd_max_wear", 10):
                ftsd = ev.get("family_tsd_len", {})
                k_tsd = int(ftsd.get(sf0["frame_model"], ftsd.get(f"CLASS:{sf0['eff_class']}", 5)))
                ltr_has_own_tsd, _ = self_tsd_fn(
                    fasta, chrom, l_s0, l_e0, w5_l, w3_l,
                    k=k_tsd,
                    delta_out=int(params.get("self_tsd_delta_out", 1)),
                    delta_in=int(params.get("self_tsd_delta_in", 0)),
                    max_wear=int(params.get("self_tsd_max_wear", 10)),
                )
        f1_skip_peel_cost = -float(params["w_peel_tsd"] if ltr_has_own_tsd else params["w_peel_struct"])

    g_unannot = max(0, g_coll - unpeeled_erv_bp)

    # 3. Gap accounting: residual r = g_raw - (m + I)
    m_pos = max(0, m)
    D_total = max(0, m_pos - g_unannot)
    if D_total <= params["d_free_jitter"]:
        s_del = 0.0
    else:
        s_del = -(params["w_del_open"] + params["w_del_log_kb"] * math.log(1.0 + D_total / 500.0))
        if seam_type != "LTR_LTR" and g_coll <= (300 if seam_type == "int_int" else 50):
            s_del *= _match_recurrent_junction(fa, fb, g_coll, ev, "del")

    r_extra = max(0, g_coll_eff - min(m_pos, g_unannot)) if f1_skipped_ltr else max(0, g_coll - min(m_pos, g_unannot))
    ins_support_tag, h4b_stats = "", None
    f2_on = not params.get("disable_f2_hom_key_apply", False)
    c1_on = bool(params.get("enable_v06_f2_per_key_guard", False))
    s_extra = 0.0 if r_extra <= params["r_extra_tol"] else -(params["w_extra_open"] + params["w_extra_per_kb"] * (r_extra - params["r_extra_tol"]) / 1000.0)
    ins_m_max = 50 + 10 * bool(f2_on and ev.get("ins_key_cons"))
    if s_extra < 0.0 and seam_type == "int_int" and fa["frame_model"] == fb["frame_model"] and abs(m) <= ins_m_max and g_coll >= 300 and unpeeled_erv_bp == 0 and not params.get("disable_h2_recurrent_ins", False):
        ins_scale, ins_tag = _match_recurrent_junction(fa, fb, g_coll, ev, "ins", allow_h2b=not params.get("disable_h2b_insert_homology", False), f2_hom=f2_on, fasta=fasta, chrom=chrom, ne_starts=ne_starts, ne_list=ne_list, m_val=m, c1_guard=c1_on)
        if ins_scale < 1.0:
            s_extra, ins_support_tag = s_extra * ins_scale, ins_tag
    elif (s_extra < 0.0 or f2_on) and seam_type == "int_int" and fa["frame_model"] != fb["frame_model"] and 300 <= g_coll <= 5000 and not params.get("disable_h4_cross_homology", False) and not any(sf["frame_model"] in (fa["frame_model"], fb["frame_model"]) for sf in skipped_frags):
        h4_sc, h4_tag, h4_st = _match_recurrent_junction(fa, fb, g_coll, ev, "cross_ins", f2_hom=f2_on, fasta=fasta, chrom=chrom, ne_starts=ne_starts, ne_list=ne_list, m_val=m, c1_guard=c1_on)
        if h4_sc < 1.0:
            s_extra, ins_support_tag, h4b_stats = s_extra * h4_sc, h4_tag, h4_st
            s_family = max(s_family, -params["w_fam_compat"] * 1.5)
            if fam_compat == "nonsib_fallback":
                fam_compat = f"cross_hom({h4_tag.rsplit(':', 1)[-1]})"

    residual = g_raw - (m + peel["I_total"])

    # Restart / consensus overlap penalty
    ov = max(0, -m)
    if ov <= params["ov_tol"]:
        s_restart = 0.0
    else:
        s_restart = -(params["w_restart_open"] + params["w_restart_per_500bp"] * (ov - params["ov_tol"]) / 500.0)

    lam = local_density(pos_by_model_strand.get((fb["frame_model"], strand), []), fa["start"], chrom_len, fam_counts.get((fb["frame_model"], strand), 1), genome_len, params["chance_window_bp"])
    d_eff = max(50, g_coll_eff if f1_skipped_ltr else g_coll)
    p_chance = 1.0 - math.exp(-lam * d_eff)
    neg_log_p = -math.log(max(1e-12, p_chance))
    s_chance = 0.0 if params.get("disable_chance", False) else max(params["chance_min"], min(params["chance_max"], neg_log_p - params["chance_tau"]))
    z_div = div_zscore(div_a_eff, fa["end"] - fa["start"] + 1, div_b_eff, fb["end"] - fb["start"] + 1, params["div_sigma_sys"])
    if seam_type in ("5LTR_int", "int_3LTR") and z_div > params["div_z_free"] and cons_aln is not None and not params.get("disable_h1_ltr_int_age", False):
        f_ltr, f_int = (fa, fb) if seam_type == "5LTR_int" else (fb, fa)
        cur_int_div = div_b_eff if seam_type == "5LTR_int" else div_a_eff
        if cur_int_div > f_ltr["div"]:
            edge, best_div = ("5p" if seam_type == "5LTR_int" else "3p"), cur_int_div
            for cand_int in _get_ltr_age_cands(ev, f_ltr["frame_model"], f_int["frame_model"]):
                ra = cons_aln.align_frag(f_int, fasta, chrom, cand_int, edge)
                if ra is not None and ra[0] >= 70.0 and ra[3] <= 40.0 and ra[3] < best_div:
                    best_div = ra[3]
            if best_div < cur_int_div:
                if seam_type == "5LTR_int": div_b_eff = best_div
                else: div_a_eff = best_div
                z_div = div_zscore(div_a_eff, fa["end"] - fa["start"] + 1, div_b_eff, fb["end"] - fb["start"] + 1, params["div_sigma_sys"])
    s_age = -params["w_age"] * max(0.0, z_div - params["div_z_free"])
    h4b_tag = ""
    if h4b_stats is not None and not params.get("disable_h4b_key_recentring", False):
        med_z, sp_z, med_m, sp_m = h4b_stats
        dz, dm = abs(z_div - med_z), abs(m - med_m)
        sa_new = -params["w_age"] * max(0.0, dz - params["div_z_free"]) if dz <= sp_z else s_age
        ov_r = max(0, -(m - med_m))
        sr_new = (0.0 if ov_r <= params["ov_tol"] else -(params["w_restart_open"] + params["w_restart_per_500bp"] * (ov_r - params["ov_tol"]) / 500.0)) if (med_m < 0 and dm <= sp_m) else s_restart
        if sa_new > s_age or sr_new > s_restart:
            s_age, s_restart, h4b_tag = max(s_age, sa_new), max(s_restart, sr_new), "h4b_recentre"

    # 6. Audit flags (no RepeatMasker rm_id bonus; reconstruction decoupled from RM chaining)
    s_support = 0.0
    support_sources = list(filter(None, (ins_support_tag, h4b_tag, "h3_promiscuous" * bool(is_prom_xcls))))
    same_rm_id = (fa["rm_id"] == fb["rm_id"])
    defect_id, defect_source, D_defect, I_defect, x1_own_bp = "", "", 0, 0, 0

    # 8. Task 2 Calibrated Self-TSD veto for LTR-internal joins (v0.4)
    #    If the LTR fragment carries its own flanking TSD on BOTH edges (k4_0mm_d1_w10,
    #    false-veto=1.33% on T1 proviral LTRs), apply empirical log-odds penalty (-w_self_tsd_veto)
    #    and mark self_tsd_veto=True so unsupported LTR-int joins yield to solo-LTR + alternative!
    self_tsd_veto = False
    self_tsd_tag = ""
    s_self_tsd = 0.0
    if seam_type in ("5LTR_int", "int_3LTR") and not params.get("disable_self_tsd_veto", False):
        f_ltr = fa if seam_type == "5LTR_int" else fb
        w5 = max(0, f_ltr["cons_start"] - 1)
        w3 = max(0, f_ltr["frame_model_len"] - f_ltr["cons_end"])
        if max(w5, w3) <= params.get("self_tsd_max_wear", 10):
            lk = f_ltr["fkey"]
            if self_tsd_cache is not None and lk in self_tsd_cache:
                self_tsd_veto, self_tsd_tag = self_tsd_cache[lk]
            elif self_tsd_fn is not None and fasta is not None and chrom is not None:
                ftsd = ev.get("family_tsd_len", {})
                k_tsd = int(ftsd.get(f_ltr["frame_model"], ftsd.get(f"CLASS:{f_ltr['eff_class']}", 5)))
                self_tsd_veto, self_tsd_tag = self_tsd_fn(
                    fasta, chrom, f_ltr["start"], f_ltr["end"], w5, w3,
                    k=k_tsd,
                    delta_out=int(params.get("self_tsd_delta_out", 1)),
                    delta_in=int(params.get("self_tsd_delta_in", 0)),
                    max_wear=int(params.get("self_tsd_max_wear", 10)),
                )
                if self_tsd_cache is not None:
                    self_tsd_cache[lk] = (self_tsd_veto, self_tsd_tag)
            if self_tsd_veto:
                s_self_tsd = -float(params.get("w_self_tsd_veto", 3.03))
                support_sources.append(f"self_tsd_veto:{self_tsd_tag}")

    s_peel = peel["peel_cost"] + skip_int_penalty + f1_skip_peel_cost
    if f1_skipped_ltr:
        support_sources.append("f1_skip_internal_ltr")
    total_score = s_base + s_chance + s_age + s_family + s_peel + s_del + s_extra + s_restart + s_support + s_self_tsd

    if fa["align_donor_eq_frame"] is False or fb["align_donor_eq_frame"] is False:
        frame_disagree = True

    return {
        "fa_key": fa["fkey"],
        "fb_key": fb["fkey"],
        "seam_type": seam_type,
        "score": round(total_score, 4),
        "S_base": round(s_base, 3),
        "S_chance": round(s_chance, 3),
        "S_age": round(s_age, 3),
        "S_family": round(s_family, 3),
        "S_peel": round(s_peel, 3),
        "S_del": round(s_del, 3),
        "S_extra": round(s_extra, 3),
        "S_restart": round(s_restart, 3),
        "S_support": round(s_support, 3),
        "S_self_tsd": round(s_self_tsd, 3),
        "self_tsd_veto": self_tsd_veto,
        "self_tsd_tag": self_tsd_tag,
        "f1_skipped_ltr": f1_skipped_ltr,
        "f1_skipped_ltr_fkeys": f1_skipped_ltr_fkeys,
        "g_raw": g_raw,
        "I_nonerv": peel["I_nonerv"],
        "I_erv": peel["I_erv"],
        "I_defect": I_defect,
        "g_coll": g_coll,
        "m": m,
        "D_total": D_total,
        "D_defect": D_defect,
        "r_extra": r_extra,
        "residual": residual,
        "z_div": round(z_div, 3),
        "p_chance": round(p_chance, 6),
        "same_rm_id": same_rm_id,
        "fam_compat": fam_compat,
        "defect_id": defect_id,
        "defect_source": defect_source,
        "x1_own_bp": x1_own_bp,
        "peeled_erv_ids": peel["peeled_erv_ids"],
        "peel_sources": ";".join(peel["peel_sources"]),
        "support_sources": ";".join(support_sources) if support_sources else "RM_geometry(v1.6)",
        "frame_disagree": frame_disagree,
    }


def lookup_boundary_llr(bnd_calib, seam_type, u_frac):
    """
    F1 Fix (ii) (v0.8 overnight): Look up genome-calibrated boundary plausibility LLR <= 0.0
    for an internal-LTR-bracketed 5LTR_int or int_3LTR seam with internal offset fraction
    u_frac = wear_int / int_len in [0, 1]. Penalty-only (never returns > 0.0).
    """
    if not bnd_calib or seam_type not in bnd_calib.get("tables", {}):
        return 0.0
    edges = bnd_calib["edges"]
    llrs = bnd_calib["tables"][seam_type]["llr_capped"]
    u = max(0.0, min(1.0, float(u_frac)))
    for i in range(len(llrs)):
        if edges[i] <= u < edges[i + 1]:
            return min(0.0, float(llrs[i]))
    return min(0.0, float(llrs[-1]))


def solve_locus_kbest_dp(cluster_frags, edges_by_i, end_bonus_fn, params):
    """
    Exact K-best laminar provirus-grammar partition DP on a local cluster of N fragments
    (ordered 0..N-1 in 5'->3' transcriptional order).
    """
    n = len(cluster_frags)
    K = params["alt_max_k"]
    margin = params["alt_margin"]

    if n == 1:
        f0 = cluster_frags[0]
        role = "int" if f0["part"] == "internal" else "LTR_unknown"
        return [(0.0, (((0,), (role,), 0.0, None),))]

    max_skip = params["dp_max_skip"] if n <= 35 else 1
    chains_from = [[] for _ in range(n)]

    TRANS = {
        (0, "LTR_LTR"): (0, "5LTR"),
        (0, "5LTR_int"): (1, "int"),
        (1, "int_int"): (1, "int"),
        (1, "int_3LTR"): (2, "3LTR"),
        (2, "LTR_LTR"): (2, "3LTR"),
        (3, "LTR_LTR"): (3, "LTR_unknown"),
    }

    for l in range(n):
        fl = cluster_frags[l]
        s_role = "int" if fl["part"] == "internal" else "LTR_unknown"
        chains_from[l].append(((l,), (s_role,), 0.0, None))

        frontier = []
        if fl["part"] == "LTR":
            frontier.append((l, 0, (l,), ("5LTR",), 0.0, False))
            frontier.append((l, 3, (l,), ("LTR_unknown",), 0.0, False))
        else:
            frontier.append((l, 1, (l,), ("int",), 0.0, False))

        best_prefix = {}
        while frontier:
            next_frontier = []
            for last_i, state, idxs, roles, sc, has_sveto in frontier:
                for j, seam in edges_by_i.get(last_i, ()):
                    if j - last_i - 1 > max_skip:
                        continue
                    nxt = TRANS.get((state, seam["seam_type"]))
                    if nxt is None:
                        continue
                    if seam["score"] < -7.5:
                        continue
                    nstate, nrole = nxt
                    if seam["seam_type"] == "LTR_LTR":
                        ltr_cov_sum = sum(min(1.0, (cluster_frags[k]["cons_end"] - cluster_frags[k]["cons_start"] + 1) / max(1, cluster_frags[k]["frame_model_len"])) for k, rl in zip(idxs, roles) if rl == nrole)
                        if ltr_cov_sum + min(1.0, (cluster_frags[j]["cons_end"] - cluster_frags[j]["cons_start"] + 1) / max(1, cluster_frags[j]["frame_model_len"])) > 1.35:
                            continue
                    nsc = sc + seam["score"]
                    if nsc < -8.5:
                        continue
                    nhas_sveto = has_sveto or bool(seam.get("self_tsd_veto", False))
                    key = (j, nstate)
                    prev_best = best_prefix.get(key)
                    if prev_best is not None and nsc < prev_best - margin:
                        continue
                    if prev_best is None or nsc > prev_best:
                        best_prefix[key] = nsc

                    nidxs = idxs + (j,)
                    nroles = roles + (nrole,)

                    if nstate in (1, 2, 3):
                        end_ev = None
                        tot_sc = nsc
                        has_outer_proof = False
                        if nstate == 2 and roles[0] == "5LTR":
                            end_ev = end_bonus_fn(cluster_frags, nidxs, nroles)
                            tot_sc = nsc + end_ev["end_bonus"]
                            has_outer_proof = bool(
                                end_ev.get("tsd5_tight")
                                or end_ev.get("tsd6_exact")
                                or end_ev.get("x2_id")
                                or end_ev.get("ltr_call") == "concordant"
                            )
                        # Task 2 Self-TSD veto: if an LTR-int seam carries a calibrated self-TSD
                        # and lacks outer-end proof, demote the joined reading below solo-LTR (0.0)
                        # while keeping it within alt_margin so it appears in alternatives.tsv!
                        if nhas_sveto and not has_outer_proof and tot_sc > -0.5:
                            tot_sc = -0.5
                        if tot_sc > -margin:
                            chains_from[l].append((nidxs, nroles, round(tot_sc, 4), end_ev))

                    if len(nidxs) < 25:
                        next_frontier.append((j, nstate, nidxs, nroles, nsc, nhas_sveto))
            if len(next_frontier) > 80:
                next_frontier.sort(key=lambda x: -x[4])
                next_frontier = next_frontier[:80]
            frontier = next_frontier

        dedup = {}
        for ch in chains_from[l]:
            k = (ch[0], ch[1])
            if k not in dedup or ch[2] > dedup[k][2]:
                dedup[k] = ch
        by_r = {}
        for ch in dedup.values():
            r_end = ch[0][-1]
            by_r.setdefault(r_end, []).append(ch)
        pruned = []
        for r_end, clist in by_r.items():
            clist.sort(key=lambda x: -x[2])
            pruned.extend(clist[:4])
        chains_from[l] = pruned

    memo = {}

    def merge_kbest(list_a, list_b, extra_score=0.0):
        out = []
        for sa, pa in list_a:
            for sb, pb in list_b:
                out.append((sa + sb + extra_score, pa + pb))
        out.sort(key=lambda x: -x[0])
        if not out:
            return []
        best_s = out[0][0]
        res = []
        seen = set()
        for s, p in out:
            if s < best_s - margin:
                break
            sig = tuple((c[0], c[1]) for c in p)
            if sig not in seen:
                seen.add(sig)
                res.append((round(s, 4), p))
                if len(res) >= K:
                    break
        return res

    def dp(l, r):
        if l > r:
            return [(0.0, ())]
        key = (l, r)
        if key in memo:
            return memo[key]

        candidates = []
        for ch in chains_from[l]:
            idxs, roles, csc, _ = ch
            if idxs[-1] > r:
                continue
            cur = [(csc, (ch,))]
            for a_idx, b_idx in zip(idxs[:-1], idxs[1:]):
                if b_idx > a_idx + 1:
                    inner = dp(a_idx + 1, b_idx - 1)
                    cur = merge_kbest(cur, inner)
                    if not cur:
                        break
            if not cur:
                continue
            if idxs[-1] < r:
                suf = dp(idxs[-1] + 1, r)
                cur = merge_kbest(cur, suf)
            candidates.extend(cur)

        candidates.sort(key=lambda x: -x[0])
        if not candidates:
            memo[key] = []
            return []
        best_s = candidates[0][0]
        res = []
        seen = set()
        for s, p in candidates:
            if s < best_s - margin:
                break
            sig = tuple((c[0], c[1]) for c in p)
            if sig not in seen:
                seen.add(sig)
                res.append((round(s, 4), p))
                if len(res) >= K:
                    break
        memo[key] = res
        return res

    return dp(0, n - 1)
