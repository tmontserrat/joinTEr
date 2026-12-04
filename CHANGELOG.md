# Changelog

## v0.8 (Pre-release Preview — 2026-12-04)

This is the **public preview (`v0.8`)** of **joinTEr** shared ahead of the upcoming manuscript (`v1.0`). It bundles both class-specific reconstruction modules under a unified 5-table contract and zero-hand-made-table philosophy:

### ERV / LTR Retrotransposon Module (`erv/`, powering HERVarium)
- **Frozen `v0.7.1` core DP engine**: iterative inside-out peeling of younger mobile elements and nested ERVs, exact K-best laminar exon-chaining dynamic programming under the provirus grammar (`5′LTR → int → 3′LTR`), genome-learned compatibility graphs and per-family TSD lengths, and automated end-of-run self-audit (`A2`–`A6`).
- **`v0.8` Second-Pass Layer (`scripts/second_pass_layer.py`, flag-gated)**:
  - **Module E3**: detects recurrent internal LTR-like insertions (`recurrent_internal_ltr_like`) with null-calibrated per-model recurrence thresholds and 3-tier segmental-duplication independence.
  - **Module F1**: competing-hypotheses resolution (`correct+flag`) for internal LTRs mistaken as proviral ends, preserving all supported complete proviruses and byte-for-byte identity on untouched elements.
  - **Module `tandem`**: labels boundary-consistent full shared-LTR tandem proviruses (`shared_ltr`).
  - **Module R2**: strictly structural, family-name-free detector for L1-mediated retrotransposed ERV copies (`l1_mediated_copy_candidate`).
- **`v0.8` Pure Non-ERV Nesting Relations Layer (`scripts/layer_relations_nonERV.py`)**: emits explicit `nested_in` relations for non-ERV interspersed insertions (`Alu`, `L1`, `SVA`, DNA transposons, etc.) inside ERV host gaps without modifying any ERV join, partition, or tier (`88,703` human genome-wide non-ERV nesting relations alongside `24,349` ERV-in-ERV nesting relations).

### LINE-1 Module (`line1/`, powering LINEpedia)
- **Frozen `LINEpedia v8` reconstruction engine (`line1/v8/`)**: reconstructs fragmented human LINE-1 insertions directly from RepeatMasker fragments without using RepeatMasker IDs, primate data, family names, or hand-made lookup tables.
- **Six switch-gated, biologically grounded mechanisms**: `tsd_mismatch_inversion`, `twin_priming_geometry`, `utr3_tip_rescue`, `tsd_colinear_rescue`, `near3_inversion`, and `anchored_unknown_frame_inversion` (`T4`-only with explicit split alternative).
- **Whole-genome production workflow (`line1/workflow/`)**: assigns `923,172` GRCh38 fragments into `672,483` reconstructed L1 elements (`8,657` 5′ inversions, `249,748` parent→child nesting links) with zero reverse-order structural violations.

### Planned for `v1.0` (Manuscript Release)
- Unified single-command CLI across ERV, LINE-1, and additional TE classes.
- Expanded cross-species adapters (including generic *de novo* RepeatModeler libraries) and held-out benchmark freeze.
