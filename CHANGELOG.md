# Changelog

## v0.9.1 (Pre-release — 2026-12-11)

This pre-release upgrades the **LINE-1 reconstruction module (`line1/`, powering LINEpedia)** from `v8` to **`v0.9.1`** while keeping the **ERV / LTR module (`erv/`, powering HERVarium)** at frozen **`v0.8`**.

### LINE-1 Module (`line1/v091/`, upgraded from `v8` → `v0.9` → `v0.9.1`)
- **Held-out benchmark leap (9 chromosomes, `3,419` independent 7-primate truth loci):**
  - Span IoU ≥ 0.90 **F1 jumps from `77.12%` (`v0.8`) → `86.07%` (`v0.9`) → `88.01%` (`v0.9.1`)** standard, and **`88.93%`** tree-aware — nearly **+7 pp** above RepeatMasker ID (`81.33%` / `82.07%`) and **+11 pp** above `v0.8`.
  - Maintains **`99.70%`** multi-species primate precision (`2,682/2,690`, only `8` vetoes), **`100.0%`** `T1` precision (`670/670`), **`0`** reverse-order trap fusions (`0/2,242`), and **`0`** false extensions of intact L1s (`0/1,920`).
  - Now significantly beats RepeatMasker ID on **both** colinear (`p = 0.0465`) and 5′-inverted (`p = 1.79 × 10⁻⁵⁷`) insertions.
- **New biologically grounded mechanisms (`line1/v091/`):**
  - **Genome-learned empirical priors (`genome_priors.py`):** learns divergence regimes and characteristic L1 consensus length directly from unlabeled RepeatMasker fragments — removing human-specific magic constants and improving held-out specificity (`opp_inv p = 0.126` vs `0.029` for fixed thresholds).
  - **Pure Dfam consensus self-alignment bridge (`dfam_bridge.py` + `dfam39_bridge.json`):** derives cross-model homology directly from Dfam consensus sequences via all-vs-all `blastn` with zero hand-written family tables.
  - **Wide abutting 5′-inversion turnaround deletions** with disjoint terminal-submodel (`*_3end`) clash protection.
  - **Directional 5′-UTR CpG deamination modeling** and binomial-variance-scaled divergence bounds for short inversion arms.
  - **Post-peel sibling re-solve:** rescues younger multi-fragment L1 insertions nested inside older peeled host gaps.
  - **RepeatMasker TSD-sliver bypass** and colinear cross-model seam refinements.
- **Verification & portability:**
  - Added **35 self-contained unit tests** (`line1/tests/test_v09.py` and `line1/tests/test_v091.py`), verified byte-identical `v0.9` invariance when all `v0.9.1` switches are OFF, and full portability via `JOINTER_DATA_ROOT` / `JOINTER_FASTA`.
  - Updated 23-chromosome GRCh38 summary: `673,674` reconstructed L1 elements, `10,795` explicit 5′ inversions (`+2,275` vs `v0.8`), `8,132` full-consensus-span L1s, and `246,555` parent→child nesting links.

### ERV / LTR Module (`erv/`)
- Unchanged from **`v0.8`** (`482,568` GRCh38 elements, `16,725` complete proviruses, `99.51%` overall / `99.81%` complete `T1–T3` primate precision).

---

## v0.8 (Pre-release Preview — 2026-12-04)

Initial public preview (`v0.8`) of **joinTEr**, bundling both class-specific reconstruction modules under a unified 5-table contract and zero-hand-made-table philosophy:

### ERV / LTR Retrotransposon Module (`erv/`, powering HERVarium)
- **Frozen `v0.7.1` core DP engine**: iterative inside-out peeling of younger mobile elements and nested ERVs, exact K-best laminar exon-chaining dynamic programming under the provirus grammar (`5′LTR → int → 3′LTR`), genome-learned compatibility graphs and per-family TSD lengths, and automated end-of-run self-audit (`A2`–`A6`).
- **`v0.8` Second-Pass Layer (`scripts/second_pass_layer.py`, flag-gated)**: recurrent internal LTR-like insertions, competing-hypotheses resolution for internal LTRs mistaken as proviral ends, shared-LTR tandem provirus labeling, and L1-mediated retrotransposed ERV detection.
- **`v0.8` Pure Non-ERV Nesting Relations Layer (`scripts/layer_relations_nonERV.py`)**: emits explicit `nested_in` relations for non-ERV interspersed insertions (`Alu`, `L1`, `SVA`, DNA transposons, etc.) inside ERV host gaps (`88,703` human genome-wide non-ERV nesting relations alongside `24,349` ERV-in-ERV nesting relations).

### LINE-1 Module (`line1/v8/`, powering LINEpedia)
- **Frozen `LINEpedia v8` reconstruction engine**: six switch-gated mechanisms, zero RepeatMasker IDs, zero primate data in calibration, zero hand-made lookup tables.
- **Whole-genome production workflow (`line1/workflow/`)**: `923,172` GRCh38 fragments assigned into `672,483` reconstructed L1 elements (`8,657` 5′ inversions, `249,748` nesting links) with zero reverse-order structural violations.

---

### Planned for `v1.0` (Manuscript Release)
- Unified single-command CLI across ERV, LINE-1, and additional TE classes.
- Expanded cross-species validation (mouse, macaque, and *de novo* RepeatModeler libraries) and final manuscript benchmark freeze.
