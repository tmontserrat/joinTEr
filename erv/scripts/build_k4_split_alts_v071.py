#!/usr/bin/env python3
"""
Build exact v0.6 -> v0.7 k4_fix_split transition alternatives & metadata tables
for TEjoiner-ERV (HERVarium) v0.7.1 §1a & §1b.

Uses exact local counterfactual verification (v0.6 vs fix_k4-only vs narrow_peel-only)
on every non-narrow-peel partition difference between frozen out_v06 and frozen out_v07
(human GRCh38 GW) and between frozen c5_mm39_v06_chr1_3 and frozen out_v07_mouse (mm39 chr1-3).

Outputs (all inside poc_reconstruction/neon_v05/work/):
  - work/v071_k4_split_alts_human.tsv
  - work/v071_k4_split_alts_mouse.tsv
  - work/v071_k4_split_meta_all.tsv
"""

import collections
import importlib
import json
import os
import pickle
import sys
import pandas as pd

V05_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(os.path.dirname(V05_DIR))
sys.path.insert(0, os.path.join(V05_DIR, "scripts"))

from seq_utils import IndexedFasta, check_erv_tsd, check_ltr_self_tsd
from watchdog import atomic_write_tsv, set_single_thread_blas

rec = importlib.import_module("03_reconstruct_neon")

V06_MM_DIR = os.path.join(ROOT, "poc_reconstruction", "v06_quick_audits", "out", "c5_mm39_v06_chr1_3")
HFA = os.path.join(ROOT, "data/GRCh38.primary_assembly.genome.fa")
MFA = os.path.join(V05_DIR, "data/mouse/mm39_all.fa")

CLASS_MAP = {
    "LTR/ERV1": "ERV1",
    "LTR/ERVK": "ERVK",
    "LTR/ERVL": "ERVL",
    "LTR/ERVL-MaLR": "MaLR",
}
DEV_CHROMS = {f"chr{i}" for i in range(1, 22, 2)}
HELDOUT_CHROMS = {f"chr{i}" for i in range(2, 23, 2)} | {"chrX"}


def find_exact_5bp_match(fasta, chrom, s, e):
    """Find the exact 5-mer & offsets that triggered tsd5_tight ([-8,0]/[0,+8]) or tsd5_exact ([-10,+2]/[-2,+10])."""
    clen = fasta.chrom_len(chrom)
    if s <= 15 or e >= clen - 15:
        return "", ""
    # Left window: [s-10 .. s+1] (1-based), Right window: [e-1 .. e+10] (1-based)
    # Match check_erv_tsd coordinate conventions:
    # Tight: left 5-mer ends at s-1-dL with dL in [0..3]? Actually check seq_utils.check_erv_tsd directly:
    # left_flank = fetch(s-10, s+1) [len 12], right_flank = fetch(e-1, e+10) [len 12]
    # Let's check exact tight window [s-8..s-1] vs [e+1..e+8] first, then exact [s-10..s+1] vs [e-1..e+10].
    lt = fasta.fetch(chrom, s - 8, s - 1).upper()
    rt = fasta.fetch(chrom, e + 1, e + 8).upper()
    best_tight = None
    for i in range(len(lt) - 4):
        mer = lt[i:i + 5]
        if "N" in mer:
            continue
        d_l = len(lt) - (i + 5)  # gap before s
        for j in range(len(rt) - 4):
            if rt[j:j + 5] == mer:
                d_r = j  # gap after e
                cand = (d_l + d_r, max(d_l, d_r), mer, f"tight:5bp:{mer}(dL={d_l},dR={d_r})")
                if best_tight is None or cand < best_tight:
                    best_tight = cand
    if best_tight is not None:
        return best_tight[2], best_tight[3]

    le = fasta.fetch(chrom, s - 10, s + 1).upper()
    re = fasta.fetch(chrom, e - 1, e + 10).upper()
    best_ex = None
    for i in range(len(le) - 4):
        mer = le[i:i + 5]
        if "N" in mer:
            continue
        d_l = (len(le) - 2) - (i + 5)  # offset relative to s-1
        for j in range(len(re) - 4):
            if re[j:j + 5] == mer:
                d_r = j - 2  # offset relative to e+1
                cand = (abs(d_l) + abs(d_r), max(abs(d_l), abs(d_r)), mer, f"std:5bp:{mer}(dL={d_l},dR={d_r})")
                if best_ex is None or cand < best_ex:
                    best_ex = cand
    if best_ex is not None:
        return best_ex[2], best_ex[3]
    return "", ""


def build_species(species, d6, d7, erv_pkl, ne_pkl, ev_pkl, fa_path, fdr_path=""):
    print(f"[k4_split_alts] Analyzing {species}: {d6} vs {d7} ...", flush=True)
    p_v6 = json.load(open(os.path.join(V05_DIR, "work/v06_params.json")))
    p_k4_only = dict(p_v6, enable_v07_fix_k4_tsd=True)
    p_np_only = dict(p_v6, enable_narrow_short_flank_peel=True)

    erv = pickle.load(open(erv_pkl, "rb"))
    ne = pickle.load(open(ne_pkl, "rb"))
    ev = pickle.load(open(ev_pkl, "rb"))
    fdr = json.load(open(fdr_path)).get("lookup", {}) if fdr_path else {}
    genome_len = sum(ev["chrom_len"].values())
    fam_counts = collections.Counter()
    fk_meta = {}
    for fl in erv.values():
        for f in fl:
            fk_meta[f["fkey"]] = f
            if not f["is_non_erv"]:
                fam_counts[(f["frame_model"], f["strand"])] += 1
    ev_lite = {
        k: ev.get(k, {} if k != "promiscuous_models" else set())
        for k in (
            "model_meta", "family_tsd_len", "ltr_int_compat", "ltr_top_ints",
            "cross_compat", "cons_seqs", "frag_domains", "recurrent_junctions",
            "ins_key_cons", "promiscuous_models",
        )
    }
    ftsd = ev.get("family_tsd_len", {})

    el6 = pd.read_csv(os.path.join(d6, "elements.tsv"), sep="\t", low_memory=False)
    mem6 = pd.read_csv(os.path.join(d6, "membership.tsv"), sep="\t", low_memory=False).sort_values(["element_id", "order_in_element"])
    ev6 = pd.read_csv(os.path.join(d6, "evidence.tsv"), sep="\t", low_memory=False)
    el7 = pd.read_csv(os.path.join(d7, "elements.tsv"), sep="\t", low_memory=False)
    mem7 = pd.read_csv(os.path.join(d7, "membership.tsv"), sep="\t", low_memory=False).sort_values(["element_id", "order_in_element"])
    ev7 = pd.read_csv(os.path.join(d7, "evidence.tsv"), sep="\t", low_memory=False)

    g6 = mem6.groupby("element_id")["fragment_key"].apply(tuple).to_dict()
    r6_roles = mem6.groupby("element_id")["role"].apply(tuple).to_dict()
    g7 = mem7.groupby("element_id")["fragment_key"].apply(tuple).to_dict()
    el6["fkt"] = el6["element_id"].map(g6)
    el7["fkt"] = el7["element_id"].map(g7)

    e6_map = {r.element_id: r for r in el6.itertuples(index=False)}
    e7_map = {r.element_id: r for r in el7.itertuples(index=False)}
    v6_by_fk = {r.fkt: r for r in el6.itertuples(index=False)}
    v7_by_fk = {r.fkt: r for r in el7.itertuples(index=False)}
    only_v6 = set(v6_by_fk) - set(v7_by_fk)
    only_v7 = set(v7_by_fk) - set(v6_by_fk)
    fk_to_v6 = {fk: r for r in el6.itertuples(index=False) for fk in r.fkt}
    fk_to_v7 = {fk: r for r in el7.itertuples(index=False) for fk in r.fkt}

    j6 = set(zip(ev6[ev6["decision"] == "joined"]["fragment_a"], ev6[ev6["decision"] == "joined"]["fragment_b"]))
    j7 = set(zip(ev7[ev7["decision"] == "joined"]["fragment_a"], ev7[ev7["decision"] == "joined"]["fragment_b"]))
    short_fks = set()
    for a, b in (j7 - j6):
        fa, fb = fk_meta.get(a), fk_meta.get(b)
        if fa and fb:
            la, lb = fa["end"] - fa["start"] + 1, fb["end"] - fb["start"] + 1
            if 15 <= min(la, lb) <= 39 and max(la, lb) >= 40:
                short_fks.add(a)
                short_fks.add(b)

    adj = collections.defaultdict(set)
    for k6 in only_v6:
        r6 = v6_by_fk[k6]
        for fk in r6.fkt:
            r7 = fk_to_v7[fk]
            adj[("6", r6.element_id)].add(("7", r7.element_id))
            adj[("7", r7.element_id)].add(("6", r6.element_id))
    for k7 in only_v7:
        r7 = v7_by_fk[k7]
        for fk in r7.fkt:
            r6 = fk_to_v6[fk]
            adj[("7", r7.element_id)].add(("6", r6.element_id))
            adj[("6", r6.element_id)].add(("7", r7.element_id))

    seen = set()
    non_short_comps = []
    for node in sorted(adj):
        if node in seen:
            continue
        q = [node]
        seen.add(node)
        comp = []
        while q:
            u = q.pop()
            comp.append(u)
            for v in adj[u]:
                if v not in seen:
                    seen.add(v)
                    q.append(v)
        c6 = sorted(x[1] for x in comp if x[0] == "6")
        c7 = sorted(x[1] for x in comp if x[0] == "7")
        fks = {fk for eid in c7 for fk in e7_map[eid].fkt}
        if fks & short_fks:
            continue
        non_short_comps.append((c6, c7, fks))

    fasta = IndexedFasta(fa_path)
    alt_rows = []
    meta_rows = []
    cause_cnt = collections.Counter()

    for comp_idx, (c6, c7, fks) in enumerate(non_short_comps, start=1):
        chrom = e6_map[c6[0]].chrom
        ws_loc = min(e6_map[x].start for x in c6) - 100000
        we_loc = max(e6_map[x].end for x in c6) + 100000
        # Include +-1.15 Mb for exact 2 Mb chance_window_bp density (pos_by_model_strand)
        ws = min(e6_map[x].start for x in c6) - 1150000
        we = max(e6_map[x].end for x in c6) + 1150000
        fl_w = [f for f in erv[chrom] if f["end"] >= ws and f["start"] <= we]
        ne_w = [x for x in ne.get(chrom, []) if x[1] >= ws_loc and x[0] <= we_loc]
        x2_w = [x for x in ev["x2_by_chrom"].get(chrom, []) if x["end"] >= ws_loc and x["start"] <= we_loc]
        clen = ev["chrom_len"].get(chrom, 100_000_000)

        def _run(par):
            # Only run DP/peeling on local +-100 kb window, while computing exact 2 Mb pos_by_model_strand from fl_w
            r = rec.process_chromosome((chrom, fl_w, ne_w, x2_w, ev_lite, par, fam_counts, clen, genome_len, fdr, {}, fa_path))
            return {tuple(f["fkey"] for f in e["frags"]) for e in r["elements"] if any(f["fkey"] in fks for f in e["frags"])}

        p6_s = _run(p_v6)
        pk4_s = _run(p_k4_only)
        pnp_s = _run(p_np_only)
        ch_k4 = (pk4_s != p6_s)
        ch_np = (pnp_s != p6_s)
        cause_cnt[(ch_k4, ch_np)] += 1
        if not ch_k4:
            continue

        # Determine component-level TSD bonus removal across all v0.6 elements in c6
        comp_removed_bonuses = {}
        for x6 in c6:
            r6 = e6_map[x6]
            efrags = [fk_meta[fk] for fk in r6.fkt]
            eroles = r6_roles[x6]
            s6, e6 = int(r6.start), int(r6.end)
            w5, w3 = rec.outer_wear(efrags, eroles, r6.strand)
            k_fam = int(ftsd.get(efrags[0]["frame_model"], ftsd.get(f"CLASS:{efrags[0]['eff_class']}", 5)))
            tsd = check_erv_tsd(fasta, chrom, s6, e6, compute_null=False)
            old_t, old_e = rec._eval_fam_tsd(fasta, chrom, s6, e6, w5, w3, tsd, k_fam, max_wear_4=15, fix_k4=False)
            new_t, new_e = rec._eval_fam_tsd(fasta, chrom, s6, e6, w5, w3, tsd, k_fam, max_wear_4=15, fix_k4=True)
            ok4, tag4 = check_ltr_self_tsd(fasta, chrom, s6, e6, w5, w3, k=4, delta_out=1, delta_in=0, max_wear=15)
            m5_seq, m5_tag = find_exact_5bp_match(fasta, chrom, s6, e6) if (old_t or old_e) and not (new_t or new_e) else ("", "")

            old_b = (p_v6["w_end_tsd_tight"] if old_t else (p_v6["w_end_tsd_std"] if old_e else 0.0)) if r6.structure == "5LTR-int-3LTR" else 0.0
            new_b = (p_v6["w_end_tsd_tight"] if new_t else (p_v6["w_end_tsd_std"] if new_e else 0.0)) if r6.structure == "5LTR-int-3LTR" else 0.0
            rem_b = round(old_b - new_b, 4)
            mech = "direct_end_bonus" if rem_b > 0 else ""
            if rem_b == 0.0 and r6.structure == "solo_LTR" and k_fam == 4 and old_t and not new_t:
                rem_b = round(p_v6["w_peel_struct"] - p_v6["w_peel_tsd"], 4)  # 0.55 peel support loss
                mech = "peel_support_loss"
            comp_removed_bonuses[x6] = (rem_b, mech, k_fam, w5, w3, bool(ok4), tag4 if ok4 else "", m5_seq, m5_tag, bool(old_t), bool(new_t))

        max_comp_rem_b = max((v[0] for v in comp_removed_bonuses.values()), default=0.0)
        comp_v06_score = round(sum(float(e6_map[x].score) for x in c6), 4)
        comp_v07_score = round(sum(float(e7_map[y].score) for y in c7), 4)

        for x6 in c6:
            r6 = e6_map[x6]
            t7_ids = []
            for fk in r6.fkt:
                tid = fk_to_v7[fk].element_id
                if tid not in t7_ids:
                    t7_ids.append(tid)
            # Only publish v0.6 elements whose partition actually changed (all x6 in c6 changed!)
            t7_objs = [e7_map[y] for y in t7_ids]
            is_split = (len(t7_ids) >= 2)
            change_kind = "split" if is_split else ("merged" if len(c6) > len(c7) else "rearranged")
            rem_b, mech, k_fam, w5, w3, has_4bp, tag4, m5_seq, m5_tag, old_t, new_t = comp_removed_bonuses[x6]
            if rem_b == 0.0 and max_comp_rem_b > 0.0:
                rem_b = max_comp_rem_b
                mech = "locus_partner_tsd_bonus_loss"
            elif rem_b == 0.0:
                # Nested k=4 child inside this host lost peel tsd support (0.55)
                rem_b = round(p_v6["w_peel_struct"] - p_v6["w_peel_tsd"], 4)
                mech = "nested_k4_child_peel_support_loss"

            v06_sc = round(float(r6.score), 4)
            v07_pieces_sc = round(sum(float(y.score) for y in t7_objs), 4)
            delta_sc = round(v07_pieces_sc - v06_sc, 4)

            eroles = r6_roles[x6]
            part_str = "[" + ",".join(f"{fk}:{rl}" for fk, rl in zip(r6.fkt, eroles)) + "]"
            lid = f"K4_SPLIT_{x6}"
            fval = f"v06_score={v06_sc:.4f};v07_score={v07_pieces_sc:.4f};removed_tsd_bonus={rem_b:.2f};mech={mech}"
            first_f = fk_meta[r6.fkt[0]]
            erv_cls = CLASS_MAP.get(first_f["eff_class"], first_f["eff_class"])
            split_lbl = (
                "dev" if chrom in DEV_CHROMS else ("heldout" if chrom in HELDOUT_CHROMS else "other_contig")
            ) if species == "human" else "mouse_chr1_3"

            alt_rows.append({
                "chrom": chrom,
                "locus_id": lid,
                "alternative_id": f"{lid}_v06_joined",
                "v06_element_id": x6,
                "v06_fkeys": ",".join(r6.fkt),
                "v07_element_ids": ";".join(t7_ids),
                "reason_code": "k4_fix_split",
                "alt_source": "v06_to_v07_transition",
                "flagged_term": "k4_tsd_bonus_removed",
                "flagged_term_value": fval,
                "partition": part_str,
                "score": v06_sc,
                "delta_to_best": delta_sc,
            })

            meta_rows.append({
                "species": species,
                "component_id": f"{species}_C{comp_idx:03d}",
                "component_shape": f"{len(c6)}->{len(c7)}",
                "change_kind": change_kind,
                "chrom": chrom,
                "chrom_split": split_lbl,
                "start": int(r6.start),
                "end": int(r6.end),
                "strand": r6.strand,
                "erv_class": erv_cls,
                "families": r6.families,
                "k_fam": k_fam,
                "v06_element_id": x6,
                "v06_structure": r6.structure,
                "v06_tier": r6.tier,
                "v06_n_fragments": int(r6.n_fragments),
                "v06_score": v06_sc,
                "v06_fkeys": ",".join(r6.fkt),
                "v06_roles": ",".join(eroles),
                "v07_element_ids": ";".join(t7_ids),
                "v07_structures": ";".join(y.structure for y in t7_objs),
                "v07_tiers": ";".join(y.tier for y in t7_objs),
                "v07_n_pieces": len(t7_ids),
                "v07_pieces_score": v07_pieces_sc,
                "v06_comp_score": comp_v06_score,
                "v07_comp_score": comp_v07_score,
                "removed_tsd_bonus": rem_b,
                "bonus_mechanism": mech,
                "wear_5": w5,
                "wear_3": w3,
                "has_proper_4bp_tsd": has_4bp,
                "proper_4bp_tsd_tag": tag4,
                "old_5bp_tsd_seq": m5_seq,
                "old_5bp_tsd_detail": m5_tag,
                "v06_lost_complete": bool(r6.structure == "5LTR-int-3LTR" and not any(y.structure == "5LTR-int-3LTR" for y in t7_objs)),
            })

    fasta.close()
    df_alt = pd.DataFrame(alt_rows)
    df_meta = pd.DataFrame(meta_rows)
    n_v6_el = len(df_meta)
    n_v6_split = int((df_meta["change_kind"] == "split").sum()) if len(df_meta) else 0
    n_v6_comp = int((df_meta["v06_structure"] == "5LTR-int-3LTR").sum()) if len(df_meta) else 0
    n_v6_lost_comp = int(df_meta["v06_lost_complete"].sum()) if len(df_meta) else 0
    uniq_v7 = len({eid for s in df_meta["v07_element_ids"] for eid in str(s).split(";") if eid}) if len(df_meta) else 0
    print(f"  [{species}] causes (ch_k4, ch_np): {dict(cause_cnt)}", flush=True)
    print(f"  [{species}] TRUE k4_fix: {df_meta['component_id'].nunique() if len(df_meta) else 0} loci | {n_v6_el} v0.6 elems (split={n_v6_split}, complete={n_v6_comp}, lost_complete={n_v6_lost_comp}) -> {uniq_v7} unique v0.7 pieces", flush=True)
    return df_alt, df_meta


def main():
    set_single_thread_blas()
    df_ah, df_mh = build_species(
        "human",
        os.path.join(V05_DIR, "out_v06"),
        os.path.join(V05_DIR, "out_v07"),
        os.path.join(V05_DIR, "../neon/work/erv_fragments.pkl"),
        os.path.join(V05_DIR, "../neon/work/non_erv_insertions.pkl"),
        os.path.join(V05_DIR, "work/v06_ev_h39_wg.pkl"),
        HFA,
        os.path.join(V05_DIR, "config/fdr_lookup_v05.json"),
    )
    df_am, df_mm = build_species(
        "mouse",
        V06_MM_DIR,
        os.path.join(V05_DIR, "out_v07_mouse"),
        os.path.join(V05_DIR, "data/mouse/mouse_all_erv.pkl"),
        os.path.join(V05_DIR, "data/mouse/mouse_all_non_erv.pkl"),
        os.path.join(V05_DIR, "work/v07_ev_mm_chr1_3.pkl"),
        MFA,
    )
    atomic_write_tsv(df_ah, os.path.join(V05_DIR, "work/v071_k4_split_alts_human.tsv"))
    atomic_write_tsv(df_am, os.path.join(V05_DIR, "work/v071_k4_split_alts_mouse.tsv"))
    atomic_write_tsv(pd.concat([df_mh, df_mm], ignore_index=True), os.path.join(V05_DIR, "work/v071_k4_split_meta_all.tsv"))
    print("Saved work/v071_k4_split_alts_{human,mouse}.tsv and work/v071_k4_split_meta_all.tsv", flush=True)


if __name__ == "__main__":
    main()
