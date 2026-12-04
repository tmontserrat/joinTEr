#!/usr/bin/env python3
"""
TEjoiner-ERV v0.8 Production Build Runner:
  v0.8 = v0.7.1 (frozen core, unchanged) + second_pass_layer_v0 (E3, F1 correct+flag, tandem, R2)

Builds 3 new output folders (never overwrites anything):
  1. out_v08/             : human GRCh38 GW (ALL chroms), from out_v071/, trained on h39_dev ONLY
  2. out_v08_noalign/     : human GRCh38 GW (ALL chroms), from out_v071_noalign/, trained on h39_dev ONLY
  3. out_v08_mouse_chr1_3/: mouse mm39 chr1-3 ONLY, from out_v071_mouse/ (never touches chr4-19/chrX)

Pre-tag checks enforced:
  - Unit tests (`scripts/test_second_pass_layer.py`) pass;
  - Two independent runs on `chr21` produce identical SHA-256 across all output tables;
  - With layer OFF, every output table equals its v0.7.1 source byte-for-byte;
  - With layer ON, every element not acted on by F1 `corrected` is byte-identical to v0.7.1;
  - `summary.json` and `outputs.sha256` written & verified in every output folder;
  - All frozen `out_v071*` manifests verified intact.
"""

import collections
import json
import os
import subprocess
import sys
import tempfile
import time
import pandas as pd

V05_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if os.path.join(V05_DIR, "scripts") not in sys.path:
    sys.path.insert(0, os.path.join(V05_DIR, "scripts"))

import second_pass_layer as spl
import v08_ovn_common as ovn
from run_v08_layer_step4_dev import _check_untouched_byte_identity
from watchdog import atomic_write_json

MANIFEST_FILES = [
    "elements.tsv",
    "membership.tsv",
    "relations.tsv",
    "alternatives.tsv",
    "layer_actions.tsv",
    "e3_keys.tsv",
    "f1_candidates_all.tsv",
    "layer_summary.json",
    "summary.json",
]


def _write_and_verify_sha256(out_dir):
    lines = []
    sha_map = {}
    for fn in MANIFEST_FILES:
        p = os.path.join(out_dir, fn)
        if os.path.exists(p):
            dg = spl.file_sha256(p)
            sha_map[fn] = dg
            lines.append(f"{dg}  {fn}\n")
    mpath = os.path.join(out_dir, "outputs.sha256")
    with open(mpath, "w") as fh:
        fh.writelines(lines)
    r = subprocess.run(["sha256sum", "-c", "outputs.sha256"], cwd=out_dir, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"sha256sum -c failed in {out_dir}:\n{r.stdout}\n{r.stderr}")
    return sha_map


def _summarize_release_tables(out_dir, ref_dir, dev_chroms_set=None):
    """Compute post-layer element, structure, tier, relation, and action counts (GW and optional h39_dev)."""
    df_el = pd.read_csv(os.path.join(out_dir, "elements.tsv"), sep="\t", low_memory=False)
    df_ref = pd.read_csv(os.path.join(ref_dir, "elements.tsv"), sep="\t", low_memory=False, usecols=["element_id", "chrom", "structure", "tier"])
    df_act = pd.read_csv(os.path.join(out_dir, "layer_actions.tsv"), sep="\t", low_memory=False)
    df_rel = pd.read_csv(os.path.join(out_dir, "relations.tsv"), sep="\t", low_memory=False, usecols=["relation"])
    df_f1 = pd.read_csv(os.path.join(out_dir, "f1_candidates_all.tsv"), sep="\t", low_memory=False)

    def _slice_stats(el_sub, ref_sub, act_sub, f1_sub):
        by_mod_act = collections.defaultdict(lambda: collections.Counter())
        by_mod_cls = collections.defaultdict(lambda: collections.Counter())
        by_mod_tier = collections.defaultdict(lambda: collections.Counter())
        for r in act_sub.itertuples(index=False):
            m = str(r.module)
            a = str(r.action)
            c = "" if pd.isna(r.erv_class) else str(r.erv_class)
            t = "" if pd.isna(r.v071_tier_a) else str(r.v071_tier_a)
            by_mod_act[m][a] += 1
            by_mod_cls[f"{m}:{a}"][c] += 1
            by_mod_tier[f"{m}:{a}"][t] += 1

        f1_by_cls = collections.defaultdict(lambda: collections.Counter())
        f1_by_tier = collections.defaultdict(lambda: collections.Counter())
        for r in f1_sub.itertuples(index=False):
            f1_by_cls[str(r.erv_class)][str(r.action)] += 1
            f1_by_tier[str(r.v071_tier_a)][str(r.action)] += 1

        return {
            "n_elements_v071": int(len(ref_sub)),
            "n_elements_v08": int(len(el_sub)),
            "n_complete_v071": int((ref_sub["structure"] == "5LTR-int-3LTR").sum()),
            "n_complete_v08": int((el_sub["structure"] == "5LTR-int-3LTR").sum()),
            "structures_v08": el_sub["structure"].value_counts().to_dict(),
            "tiers_v071": ref_sub["tier"].value_counts().to_dict(),
            "tiers_v08": el_sub["tier"].value_counts().to_dict(),
            "n_actions_total": int(len(act_sub)),
            "actions_by_module": {k: dict(v) for k, v in sorted(by_mod_act.items())},
            "actions_by_class": {k: dict(v) for k, v in sorted(by_mod_cls.items())},
            "actions_by_v071_tier_a": {k: dict(v) for k, v in sorted(by_mod_tier.items())},
            "f1_all_candidates_m50": int(len(f1_sub)),
            "f1_all_by_class": {k: dict(v) for k, v in sorted(f1_by_cls.items())},
            "f1_all_by_v071_tier_a": {k: dict(v) for k, v in sorted(f1_by_tier.items())},
        }

    out = {
        "all_chroms": _slice_stats(df_el, df_ref, df_act, df_f1),
        "relations_v08": df_rel["relation"].value_counts().to_dict(),
    }
    if dev_chroms_set is not None:
        out["h39_dev"] = _slice_stats(
            df_el[df_el["chrom"].isin(dev_chroms_set)],
            df_ref[df_ref["chrom"].isin(dev_chroms_set)],
            df_act[df_act["chrom"].isin(dev_chroms_set)],
            df_f1[df_f1["chrom"].isin(dev_chroms_set)],
        )
    return out


def main():
    t0 = time.time()
    wd = spl.make_daytime_watchdog()
    log_dir = os.path.join(V05_DIR, "logs/v08_layer")
    os.makedirs(log_dir, exist_ok=True)

    print("=== 1. Unit tests (`scripts/test_second_pass_layer.py`) ===", flush=True)
    r_ut = subprocess.run([sys.executable, "-m", "unittest", "scripts/test_second_pass_layer.py", "-v"], cwd=V05_DIR)
    if r_ut.returncode != 0:
        sys.exit("ABORT: Unit tests failed!")

    print("\n=== 2. Determinism check: two independent runs on chr21 (trained on h39_dev) ===", flush=True)
    dev_chroms = list(ovn.DEV_CHROMS_H39)
    with tempfile.TemporaryDirectory(prefix="v08_det_chr21_") as td:
        d1 = os.path.join(td, "run1")
        d2 = os.path.join(td, "run2")
        spl.run_second_pass_layer(
            in_dir=os.path.join(V05_DIR, "out_v071"), out_dir=d1, chroms=["chr21"],
            train_chroms=dev_chroms, second_pass_layer_v0=True,
            modules=("e3", "f1", "tandem", "r2"), species="human", f1_mode="correct_flag", wd=wd,
        )
        spl.run_second_pass_layer(
            in_dir=os.path.join(V05_DIR, "out_v071"), out_dir=d2, chroms=["chr21"],
            train_chroms=dev_chroms, second_pass_layer_v0=True,
            modules=("e3", "f1", "tandem", "r2"), species="human", f1_mode="correct_flag", wd=wd,
        )
        det_files = ("elements.tsv", "membership.tsv", "relations.tsv", "alternatives.tsv", "layer_actions.tsv", "e3_keys.tsv", "f1_candidates_all.tsv")
        det_sha = {}
        for fn in det_files:
            p1, p2 = os.path.join(d1, fn), os.path.join(d2, fn)
            if os.path.exists(p1) or os.path.exists(p2):
                s1, s2 = spl.file_sha256(p1), spl.file_sha256(p2)
                assert s1 == s2, f"Determinism FAILED on chr21/{fn}: {s1} != {s2}"
                det_sha[fn] = s1
        print(f"  chr21 2x determinism check: PASS ({len(det_sha)} files identical SHA-256)", flush=True)

    builds = [
        {
            "name": "out_v08",
            "in_dir": os.path.join(V05_DIR, "out_v071"),
            "out_dir": os.path.join(V05_DIR, "out_v08"),
            "species": "human",
            "chroms": "ALL",
            "train_chroms": dev_chroms,
            "no_align_evidence": False,
            "dev_set": set(dev_chroms),
        },
        {
            "name": "out_v08_noalign",
            "in_dir": os.path.join(V05_DIR, "out_v071_noalign"),
            "out_dir": os.path.join(V05_DIR, "out_v08_noalign"),
            "species": "human",
            "chroms": "ALL",
            "train_chroms": dev_chroms,
            "no_align_evidence": True,
            "dev_set": set(dev_chroms),
        },
        {
            "name": "out_v08_mouse_chr1_3",
            "in_dir": os.path.join(V05_DIR, "out_v071_mouse"),
            "out_dir": os.path.join(V05_DIR, "out_v08_mouse_chr1_3"),
            "species": "mouse",
            "chroms": list(ovn.MM39_CHROMS),
            "train_chroms": None,
            "no_align_evidence": False,
            "dev_set": None,
        },
    ]

    build_report = {
        "version": "v0.8",
        "core_engine": "v0.7.1 (frozen, unmodified)",
        "layer_flag": "second_pass_layer_v0=True",
        "f1_mode": "correct+flag",
        "modules": ["e3", "f1", "tandem", "r2"],
        "chr21_determinism_pass": True,
        "chr21_determinism_sha256": det_sha,
        "releases": {},
    }

    for b in builds:
        name = b["name"]
        in_dir = b["in_dir"]
        out_dir = b["out_dir"]
        print(f"\n=== 3. Building {name} ({b['species']}, chroms={b['chroms']}, train={b['train_chroms']}, no_align={b['no_align_evidence']}) ===", flush=True)

        # 3a. Layer-OFF direct byte-identity vs v0.7.1 source
        with tempfile.TemporaryDirectory(prefix=f"v08_off_{name}_") as td_off:
            spl.run_second_pass_layer(
                in_dir=in_dir, out_dir=td_off, chroms=b["chroms"],
                second_pass_layer_v0=False, species=b["species"], wd=wd,
            )
            off_per_file = {}
            for fn in ("elements.tsv", "membership.tsv", "relations.tsv", "alternatives.tsv"):
                s_src = spl.file_sha256(os.path.join(in_dir, fn))
                s_off = spl.file_sha256(os.path.join(td_off, fn))
                off_per_file[fn] = (s_src == s_off)
                assert s_src == s_off, f"Layer-OFF byte mismatch on {name}/{fn}!"
            print(f"  [{name}] Layer-OFF byte-identity vs v0.7.1 source: PASS {off_per_file}", flush=True)

        # 3b. Run full v0.8 layer ON
        res_on = spl.run_second_pass_layer(
            in_dir=in_dir,
            out_dir=out_dir,
            chroms=b["chroms"],
            train_chroms=b["train_chroms"],
            second_pass_layer_v0=True,
            modules=("e3", "f1", "tandem", "r2"),
            species=b["species"],
            f1_mode="correct_flag",
            no_align_evidence=b["no_align_evidence"],
            wd=wd,
        )

        # 3c. Layer-ON untouched-element byte-identity vs v0.7.1 source
        df_f1 = pd.read_csv(os.path.join(out_dir, "f1_candidates_all.tsv"), sep="\t", low_memory=False)
        corr_df = df_f1[df_f1["action"] == "corrected"]
        corr_eids = set(corr_df["element_id_a"].astype(str)) | set(corr_df["element_id_b"].astype(str))
        inv_on = _check_untouched_byte_identity(in_dir, out_dir, corr_eids)
        assert inv_on["pass"], f"Layer-ON untouched invariance FAILED for {name}: {inv_on}"
        print(
            f"  [{name}] Layer-ON untouched byte-identity: PASS "
            f"({inv_on['n_untouched_elements_checked']:,} untouched elements, 0 diffs)",
            flush=True,
        )

        # 3d. Write rich release summary.json
        with open(os.path.join(in_dir, "summary.json"), "r") as fh:
            v071_sum = json.load(fh)
        rel_stats = _summarize_release_tables(out_dir, in_dir, dev_chroms_set=b["dev_set"])
        summary_v08 = {
            "version": "v0.8",
            "source_v071_dir": os.path.basename(in_dir),
            "core_dp_engine": "v0.7.1 (frozen, unmodified)",
            "second_pass_layer_v0": True,
            "f1_mode": "correct_flag",
            "modules": ["e3", "f1", "tandem", "r2"],
            "species": b["species"],
            "chroms": b["chroms"],
            "train_chroms": b["train_chroms"],
            "no_align_evidence": b["no_align_evidence"],
            "layer_off_byte_identical_to_v071": True,
            "layer_on_untouched_invariance": inv_on,
            "counts": rel_stats,
            "module_summaries": res_on["module_summaries"],
            "inherited_v071_input_contract": v071_sum.get("input_contract", {}),
            "evidence_tsv_note": f"Inherited unchanged from {os.path.basename(in_dir)}/evidence.tsv",
            "elapsed_s": res_on["elapsed_s"],
        }
        atomic_write_json(summary_v08, os.path.join(out_dir, "summary.json"))

        # 3e. Write and verify outputs.sha256
        sha_map = _write_and_verify_sha256(out_dir)
        print(f"  [{name}] outputs.sha256 written and verified ({len(sha_map)} files OK)", flush=True)

        build_report["releases"][name] = {
            "layer_off_byte_identical": off_per_file,
            "layer_on_untouched": inv_on,
            "counts": rel_stats,
            "module_summaries": res_on["module_summaries"],
            "outputs_sha256": sha_map,
        }

    # 4. Verify all frozen v0.7.1 manifests remain intact
    print("\n=== 4. Verifying frozen v0.7.1 source manifests untouched ===", flush=True)
    for src_name in ("out_v071", "out_v071_noalign", "out_v071_mouse"):
        r_v = subprocess.run(["sha256sum", "-c", "outputs.sha256"], cwd=os.path.join(V05_DIR, src_name), capture_output=True, text=True)
        if r_v.returncode != 0:
            raise RuntimeError(f"Frozen {src_name} SHA-256 check FAILED:\n{r_v.stdout}\n{r_v.stderr}")
        print(f"  [{src_name}] outputs.sha256: OK", flush=True)

    build_report["elapsed_total_s"] = round(time.time() - t0, 2)
    atomic_write_json(build_report, os.path.join(log_dir, "v08_build_summary.json"))
    print(f"\nALL 3 v0.8 BUILDS COMPLETE & VERIFIED in {build_report['elapsed_total_s']}s!", flush=True)


if __name__ == "__main__":
    main()
