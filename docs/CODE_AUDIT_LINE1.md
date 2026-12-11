# LINEpedia v0.9.1 — Code & Integrity Audit

**Date:** 2026-12-07 (completed prior to held-out `exam9` evaluation)  
**Scope:** Function-by-function audit of all LINE-1 `v0.9.1` modules (`line1/v091/`) relative to frozen `v0.9` and `v8`, plus automated invariance, determinism, static forbidden-input, unit-test, and synthetic-negative checks.

---

## 1. Automated Verification Summary

| Verification Check | Result | Evidence |
|---|---|---|
| **Byte-identical invariance vs frozen `v0.9`** (`all V091Switches=False`, `chr21` & `chr22`) | **PASS (`12 / 12` SHA-256 exact match)** | `elements.tsv`, `membership.tsv`, `evidence.tsv`, `alternatives.tsv`, `relations.tsv`, `v09_evidence.tsv` |
| **Determinism** (two independent `v091_full` runs on `chr21`) | **PASS (`6 / 6` SHA-256 identical)** | Identical output digests across independent runs |
| **Forbidden-input static audit** (`line1/v091/*.py`) | **PASS (`0` violations)** | Scanned all modules for `.rm_id`, `L1Base`, `L1Farm`, primate species names, `sealed`/`halfB`, and hardcoded subfamily name literals. Only the runtime `assert all(not f.rm_id for f in fs)` firewall in `runner_v09.py`/`runner_v091.py` references `.rm_id`. |
| **Unit tests** (`line1/tests/test_v09.py` + `line1/tests/test_v091.py`) | **PASS (`35 / 35` green in `< 0.1 s`)** | All 6 baseline toy scenarios plus positive, negative, and regression tests for every v0.9 and v0.9.1 switch, `DfamBridge`, and `GenomePriors`. |
| **Structural invariants** (`verify_structural_invariants`) | **PASS (`0` assertion failures)** | Partition completeness, single `(-, +)` inversion edge per mixed element, zero reverse-order traps, acyclic nesting graph verified on every chromosome. |
| **Synthetic negative simulations** (`900` replicates / model) | **PASS (`0 / 900` false joins)** | `0 / 300` `independent_tandem`, `0 / 300` `independent_opposite`, `0 / 300` `inversion_flank_decoy`. |
| **Frozen base isolation** | **PASS** | `line1/v8/` and earlier frozen modules remain untouched; all v0.9 and v0.9.1 logic is cleanly layered in `line1/v091/`. |

---

## 2. Module-by-Module Summary (`line1/v091/`)

- **`dfam_bridge.py` + `dfam39_bridge.json`:** Runs all-vs-all plus-strand `blastn` on the Dfam LINE consensus FASTA (193 models, ~3.3 s), builds direct submodel HSPs (`pident ≥ 74 %`, `length ≥ 100 bp`) and 1-hop shared-ORF2 links (`pident ≥ 80 %`, `length ≥ 120 bp`), and provides O(1) homology lookups (`models_homologous(min_pident=85.0)`). Zero RM IDs, zero hand-written family tables.
- **`genome_priors.py`:** Learns empirical divergence regime boundaries (`q10`, `q15`, `q25`, `q30`) and median full consensus length purely from unlabeled RepeatMasker L1 fragments. Cross-fold Fold A vs Fold B estimates agree within `0.0–0.1 %` and `0 bp`. Small synthetic inputs (`n < 500`) fall back cleanly to mammalian defaults.
- **`rules_v091.py`:** Implements the 7 switch-gated v0.9.1 biological rules (`V091Switches`): directional 5′-UTR CpG deamination compatibility, binomial-scaled short-arm divergence cap (inversions only), pure-Dfam disjoint `*_3end` terminal-submodel clash check, Dfam-bridged older-primate native tips, colinear internal-deletion / advancing-overlap refinements, and `GenomePriors`-parameterized density guards.
- **`engine_v091.py` & `runner_v091.py`:** Subclasses `ReconstructorV09`; when all v0.9.1 switches are `False`, every method delegates directly to `super()`. Adds strictly Pass-2 micro-overlap/TSD-sliver bypass, enforces Pass-1 same-model discipline, adds post-peel sibling singleton re-solve strictly inside shared host gaps, and preserves T1 protection (any element using a v0.9/v0.9.1 rule is capped at `T3`, keeping `100.0 %` T1 precision).
