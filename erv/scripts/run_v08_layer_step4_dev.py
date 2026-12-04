#!/usr/bin/env python3
"""
TEjoiner-ERV Second-Pass Layer Pilot v0 — Step 4: Development Checks on h39_dev.

Strictly BEFORE reading R3 halfB! Runs ONLY on `h39_dev` (11 odd autosomes):
  1. Layer OFF byte-identity invariance check on `chr21` and `h39_dev`.
  2. Full layer ON (`e3,f1,tandem,r2`) -> writes `out_layer/h39_dev/` and verifies
     that every element NOT acted on by F1 `corrected` has 0 byte diffs in
     `elements.tsv` and `membership.tsv` (partition, seams, tier identical to v0.7.1).
  3. Opposite-strand control through the exact same F1 module -> `logs/v08_layer/h39_dev_opp_control.tsv`.
  4. 2-fold cross-fit (`halfA` <-> `halfB`) for learned F1/E3 tables (`k_model`, `f0` PIT)
     -> compares every action vs in-sample (`logs/v08_layer/h39_dev_xfit_comparison.tsv`).
  5. Stratified counts (class x tier) and evaluation-only recovery (`named3`, `chat15`,
     `split44`, `k4_fix_splits` on `h39_dev`, zero tuning).
  6. Records SHA-256 manifest of ALL files in `out_layer/h39_dev/` to
     `logs/v08_layer/h39_dev_outputs.sha256` and `out_layer/h39_dev/outputs.sha256`.
"""

import collections
import json
import os
import pickle
import shutil
import sys
import tempfile
import time
import pandas as pd

V05_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if os.path.join(V05_DIR, "scripts") not in sys.path:
    sys.path.insert(0, os.path.join(V05_DIR, "scripts"))

import second_pass_layer as spl
import v08_ovn_common as ovn
from seq_utils import IndexedFasta
from watchdog import atomic_write_json, atomic_write_tsv


def _check_untouched_byte_identity(ref_dir, new_dir, corr_eids):
    """Verify 0 byte diffs on every element NOT in `corr_eids` in elements.tsv and membership.tsv."""
    with open(os.path.join(ref_dir, "elements.tsv"), "rb") as f1, open(os.path.join(new_dir, "elements.tsv"), "rb") as f2:
        h1, h2 = f1.readline(), f2.readline()
        assert h1 == h2, "elements.tsv header mismatch"
        ref_el = {ln.split(b"\t", 1)[0].decode(): ln for ln in f1}
        new_el = {ln.split(b"\t", 1)[0].decode(): ln for ln in f2}
    el_diffs = [eid for eid, ln in ref_el.items() if eid not in corr_eids and new_el.get(eid) != ln]

    with open(os.path.join(ref_dir, "membership.tsv"), "rb") as f1, open(os.path.join(new_dir, "membership.tsv"), "rb") as f2:
        h1, h2 = f1.readline(), f2.readline()
        assert h1 == h2, "membership.tsv header mismatch"
        ref_mem = collections.defaultdict(list)
        new_mem = collections.defaultdict(list)
        for ln in f1:
            ref_mem[ln.split(b"\t", 1)[0].decode()].append(ln)
        for ln in f2:
            new_mem[ln.split(b"\t", 1)[0].decode()].append(ln)
    mem_diffs = [eid for eid, lns in ref_mem.items() if eid not in corr_eids and new_mem.get(eid) != lns]
    return {
        "n_ref_elements": len(ref_el),
        "n_new_elements": len(new_el),
        "n_corr_eids_excluded": len(corr_eids),
        "n_untouched_elements_checked": len(ref_el) - len(corr_eids & set(ref_el)),
        "n_untouched_element_byte_diffs": len(el_diffs),
        "n_untouched_membership_byte_diffs": len(mem_diffs),
        "pass": (len(el_diffs) == 0 and len(mem_diffs) == 0),
    }


def _eval_only_recovery(df_f1_all):
    """Report evaluation-only recovery (named3, chat15, split44, k4_fix_splits on h39_dev)."""
    atlas_path = os.path.join(V05_DIR, "logs/v08_f1_design/f1_atlas_cases.tsv")
    df_at = pd.read_csv(atlas_path, sep="\t", low_memory=False)

    # Index F1 candidates by element_id pairs AND genomic span overlap
    f1_by_eid = {}
    f1_spans = []
    for r in df_f1_all.itertuples(index=False):
        act = str(r.action)
        for eid in (str(r.element_id_a), str(r.element_id_b)):
            if eid:
                prev = f1_by_eid.get(eid)
                if prev != "corrected":
                    f1_by_eid[eid] = act
        f1_spans.append((str(r.chrom), int(r.start), int(r.end), act))

    def _match_atlas_slice(col_flag):
        sub = df_at[df_at[col_flag] == True]
        cnt = collections.Counter()
        rows = []
        for r in sub.itertuples(index=False):
            a_id = "" if pd.isna(r.elem_a_id) else str(r.elem_a_id)
            b_id = "" if pd.isna(r.elem_b_id) else str(r.elem_b_id)
            hit = None
            for eid in (a_id, b_id):
                if eid in f1_by_eid:
                    if hit != "corrected":
                        hit = f1_by_eid[eid]
            if hit is None and not pd.isna(r.ltr_start) and not pd.isna(r.ltr_end):
                c, s, e = str(r.chrom), int(r.ltr_start), int(r.ltr_end)
                for fc, fs, fe, fact in f1_spans:
                    if fc == c and min(e, fe) - max(s, fs) >= 0:
                        if hit != "corrected":
                            hit = fact
            status = hit or "not_candidate"
            cnt[status] += 1
            rows.append({"case_id": r.case_id, "igv_coords_2kb": r.igv_coords_2kb, "status": status})
        return {"n": int(len(sub)), "counts": dict(cnt), "cases": rows}

    # k4_fix_splits on h39_dev
    k4_path = os.path.join(V05_DIR, "logs/v071/k4_fix_splits.tsv")
    df_k4 = pd.read_csv(k4_path, sep="\t", low_memory=False)
    df_k4_dev = df_k4[(df_k4["species"] == "human") & (df_k4["chrom_split"] == "dev")].copy()
    k4_cnt = collections.Counter()
    for r in df_k4_dev.itertuples(index=False):
        eids = [x.strip() for x in str(r.v071_element_ids).split(";") if x.strip()]
        hit = None
        for eid in eids:
            if eid in f1_by_eid and hit != "corrected":
                hit = f1_by_eid[eid]
        k4_cnt[hit or "not_candidate"] += 1

    return {
        "named3": _match_atlas_slice("in_named3"),
        "chat15": _match_atlas_slice("in_chat15"),
        "split44": _match_atlas_slice("in_split44"),
        "k4_fix_splits_h39_dev": {"n": int(len(df_k4_dev)), "counts": dict(k4_cnt)},
    }


def main():
    t0 = time.time()
    wd = spl.make_daytime_watchdog()
    log_dir = os.path.join(V05_DIR, "logs/v08_layer")
    out_dev = os.path.join(V05_DIR, "out_layer/h39_dev")
    os.makedirs(log_dir, exist_ok=True)
    os.makedirs(out_dev, exist_ok=True)

    dev_chroms = list(ovn.DEV_CHROMS_H39)
    ha = sorted(ovn.HALF_A_H39)
    hb = sorted(ovn.HALF_B_H39)

    print("=== Step 4.1: Layer OFF byte-identity invariance (chr21 & h39_dev) ===", flush=True)
    with tempfile.TemporaryDirectory(prefix="v08_layer_s4_") as td:
        d_c21_off = os.path.join(td, "c21_off")
        d_c21_emp = os.path.join(td, "c21_emp")
        spl.run_second_pass_layer("out_v071", d_c21_off, ["chr21"], second_pass_layer_v0=False, wd=wd)
        spl.run_second_pass_layer("out_v071", d_c21_emp, ["chr21"], second_pass_layer_v0=True, modules=(), wd=wd)
        c21_off_ok = all(
            spl.file_sha256(os.path.join(d_c21_off, fn)) == spl.file_sha256(os.path.join(d_c21_emp, fn))
            for fn in ("elements.tsv", "membership.tsv", "relations.tsv", "alternatives.tsv")
        )
        assert c21_off_ok, "chr21 layer OFF byte-identity failed!"

        d_dev_off = os.path.join(td, "dev_off")
        d_dev_emp = os.path.join(td, "dev_emp")
        spl.run_second_pass_layer("out_v071", d_dev_off, dev_chroms, second_pass_layer_v0=False, wd=wd)
        spl.run_second_pass_layer("out_v071", d_dev_emp, dev_chroms, second_pass_layer_v0=True, modules=(), wd=wd)
        dev_off_ok = all(
            spl.file_sha256(os.path.join(d_dev_off, fn)) == spl.file_sha256(os.path.join(d_dev_emp, fn))
            for fn in ("elements.tsv", "membership.tsv", "relations.tsv", "alternatives.tsv")
        )
        assert dev_off_ok, "h39_dev layer OFF byte-identity failed!"
        print("  Layer OFF byte-identity (chr21 & h39_dev): PASS", flush=True)

        print("\n=== Step 4.2: Run full second_pass_layer_v0 (e3,f1,tandem,r2) on h39_dev ===", flush=True)
        res_full = spl.run_second_pass_layer(
            in_dir=os.path.join(V05_DIR, "out_v071"),
            out_dir=out_dev,
            chroms=dev_chroms,
            second_pass_layer_v0=True,
            modules=("e3", "f1", "tandem", "r2"),
            species="human",
            f1_mode="correct_flag",
            wd=wd,
        )
        df_f1_in = pd.read_csv(os.path.join(out_dev, "f1_candidates_all.tsv"), sep="\t")
        corr_df = df_f1_in[df_f1_in["action"] == "corrected"]
        corr_eids = set(corr_df["element_id_a"].astype(str)) | set(corr_df["element_id_b"].astype(str))
        inv_on = _check_untouched_byte_identity(d_dev_off, out_dev, corr_eids)
        assert inv_on["pass"], f"Untouched-element invariance failed: {inv_on}"
        print(f"  Layer ON untouched-element byte-identity: PASS ({inv_on['n_untouched_elements_checked']} untouched elements, 0 diffs)", flush=True)

        # Copy layer_actions.tsv into logs/v08_layer/ for quick access
        shutil.copy2(os.path.join(out_dev, "layer_actions.tsv"), os.path.join(log_dir, "layer_actions_h39_dev.tsv"))

        print("\n=== Step 4.3: Opposite-strand control through exact same F1 layer ===", flush=True)
        paths = spl.resolve_species_paths("human")
        with open(paths["erv_pkl"], "rb") as fh:
            erv_all = pickle.load(fh)
        with open(paths["ne_pkl"], "rb") as fh:
            ne_all = pickle.load(fh)
        with open(paths["ev_pkl"], "rb") as fh:
            ev = pickle.load(fh)
        with open(paths["params_json"], "r") as fh:
            params = json.load(fh)
        erv_dev = {c: erv_all.get(c, []) for c in dev_chroms}
        ne_dev = {c: ne_all.get(c, []) for c in dev_chroms}
        del erv_all, ne_all

        v071_dev = spl.stream_filter_v071_raw(paths["in_dir"], dev_chroms)
        fasta = IndexedFasta(paths["fasta"])
        try:
            _, _, accepted_e3_keys, _ = spl.run_module_e3(v071_dev, dev_chroms, erv_dev, ne_dev, ev, fasta)
            opp_res = spl.run_f1_opposite_strand_control(
                v071_dev, dev_chroms, erv_dev, ne_dev, ev, params, fasta, accepted_e3_keys
            )
        finally:
            fasta.close()
        df_opp = pd.DataFrame(opp_res["rows"])
        atomic_write_tsv(df_opp, os.path.join(log_dir, "h39_dev_opp_control.tsv"))
        print(
            f"  Opp-strand control: n_pseudo={opp_res['n_opp_pseudo_candidates_m50']}, "
            f"corrected={opp_res['n_opp_corrected']}, flagged={opp_res['n_opp_flagged']}, "
            f"untouched={opp_res['n_opp_untouched']}",
            flush=True,
        )

        print("\n=== Step 4.4: 2-fold cross-fit (halfA <-> halfB) ===", flush=True)
        d_xf_a = os.path.join(td, "xf_eval_halfA")
        d_xf_b = os.path.join(td, "xf_eval_halfB")
        res_xf_a = spl.run_second_pass_layer(
            in_dir=paths["in_dir"], out_dir=d_xf_a, chroms=ha, train_chroms=hb,
            second_pass_layer_v0=True, modules=("e3", "f1"), species="human", wd=wd,
        )
        res_xf_b = spl.run_second_pass_layer(
            in_dir=paths["in_dir"], out_dir=d_xf_b, chroms=hb, train_chroms=ha,
            second_pass_layer_v0=True, modules=("e3", "f1"), species="human", wd=wd,
        )
        df_f1_xf = pd.concat([
            pd.read_csv(os.path.join(d_xf_a, "f1_candidates_all.tsv"), sep="\t"),
            pd.read_csv(os.path.join(d_xf_b, "f1_candidates_all.tsv"), sep="\t"),
        ], ignore_index=True)

        # Compare every F1 candidate in-sample vs cross-fit
        key_cols = ["chrom", "element_id_a", "element_id_b", "host_model", "ltr_model"]
        m_cmp = df_f1_in[key_cols + ["igv_coords_2kb", "action", "reason_code", "h_end_a_pit", "h_end_a_pit_ge75", "h_inside_recurrent"]].merge(
            df_f1_xf[key_cols + ["action", "reason_code", "h_end_a_pit", "h_end_a_pit_ge75", "h_inside_recurrent"]],
            on=key_cols, how="outer", suffixes=("_insample", "_xfit"),
        )
        m_cmp["action_changed"] = m_cmp["action_insample"].fillna("") != m_cmp["action_xfit"].fillna("")
        atomic_write_tsv(m_cmp, os.path.join(log_dir, "h39_dev_xfit_comparison.tsv"))
        n_f1_xf_diffs = int(m_cmp["action_changed"].sum())

        # Compare E3 labelled loci in-sample vs cross-fit
        df_act_in = pd.read_csv(os.path.join(out_dev, "layer_actions.tsv"), sep="\t", low_memory=False)
        e3_in_set = set(df_act_in[df_act_in["module"] == "E3"]["element_id_a"].astype(str))
        df_act_xfa = pd.read_csv(os.path.join(d_xf_a, "layer_actions.tsv"), sep="\t", low_memory=False)
        df_act_xfb = pd.read_csv(os.path.join(d_xf_b, "layer_actions.tsv"), sep="\t", low_memory=False)
        e3_xf_set = set(df_act_xfa[df_act_xfa["module"] == "E3"]["element_id_a"].astype(str)) | set(
            df_act_xfb[df_act_xfb["module"] == "E3"]["element_id_a"].astype(str)
        )
        e3_xf_symdiff = len(e3_in_set ^ e3_xf_set)
        print(
            f"  2-fold cross-fit F1 action diffs vs in-sample: {n_f1_xf_diffs} / {len(m_cmp)} "
            f"(xfit corrected={int((df_f1_xf['action']=='corrected').sum())} vs insample={int((df_f1_in['action']=='corrected').sum())})",
            flush=True,
        )
        if n_f1_xf_diffs > 0:
            print(m_cmp[m_cmp["action_changed"]].to_string(index=False), flush=True)
        print(
            f"  2-fold cross-fit E3 labelled loci: insample={len(e3_in_set)}, xfit={len(e3_xf_set)}, symdiff={e3_xf_symdiff}",
            flush=True,
        )

    print("\n=== Step 4.5: Evaluation-only recovery & SHA-256 manifest ===", flush=True)
    eval_rec = _eval_only_recovery(df_f1_in)
    manifest_files = [
        "elements.tsv", "membership.tsv", "relations.tsv", "alternatives.tsv",
        "layer_actions.tsv", "e3_keys.tsv", "f1_candidates_all.tsv", "layer_summary.json",
    ]
    sha_lines = []
    sha_dict = {}
    for fn in manifest_files:
        p = os.path.join(out_dev, fn)
        if os.path.exists(p):
            dg = spl.file_sha256(p)
            sha_dict[fn] = dg
            sha_lines.append(f"{dg}  {fn}\n")
    for mpath in (os.path.join(out_dev, "outputs.sha256"), os.path.join(log_dir, "h39_dev_outputs.sha256")):
        with open(mpath, "w") as fh:
            fh.writelines(sha_lines)

    step4_summary = {
        "invariance": {
            "chr21_layer_off_byte_identical": c21_off_ok,
            "h39_dev_layer_off_byte_identical": dev_off_ok,
            "h39_dev_layer_on_untouched": inv_on,
        },
        "layer_full_summary": res_full,
        "opposite_strand_control": {k: v for k, v in opp_res.items() if k != "rows"},
        "crossfit_2fold": {
            "f1_n_candidates": int(len(m_cmp)),
            "f1_n_action_diffs": n_f1_xf_diffs,
            "f1_insample_counts": dict(collections.Counter(df_f1_in["action"])),
            "f1_xfit_counts": dict(collections.Counter(df_f1_xf["action"])),
            "f1_changed_rows": m_cmp[m_cmp["action_changed"]].to_dict(orient="records"),
            "e3_insample_loci": len(e3_in_set),
            "e3_xfit_loci": len(e3_xf_set),
            "e3_symdiff": e3_xf_symdiff,
            "e3_halfA_train_keys": res_xf_b["module_summaries"]["e3"]["n_keys_null_calibrated"],
            "e3_halfB_train_keys": res_xf_a["module_summaries"]["e3"]["n_keys_null_calibrated"],
        },
        "eval_only_recovery": eval_rec,
        "sha256_manifest": sha_dict,
        "r3_halfB_read": False,
        "elapsed_s": round(time.time() - t0, 2),
    }
    atomic_write_json(step4_summary, os.path.join(log_dir, "step4_dev_summary.json"))
    print("\nSTEP 4 COMPLETE. SHA-256 manifest written to logs/v08_layer/h39_dev_outputs.sha256", flush=True)
    print(json.dumps({
        "invariance_pass": inv_on["pass"],
        "f1_summary": res_full["module_summaries"]["f1"],
        "opp_control": step4_summary["opposite_strand_control"],
        "xfit_f1_diffs": n_f1_xf_diffs,
        "eval_only": {k: v["counts"] for k, v in eval_rec.items()},
    }, indent=2), flush=True)


if __name__ == "__main__":
    main()
