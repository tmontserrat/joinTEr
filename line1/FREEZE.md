# Frozen LINEpedia v8

Frozen on 2026-11-24 Europe/Madrid before inspecting or running on any held-out
chromosome (`chrX` or the 8 even autosomes `chr2, chr4, chr6, chr8, chr10, chr12, chr14, chr16`).

## Development Validation Summary (`dev14`, `n = 3,337` independent 7-primate loci)
- Frozen `v7`: `1,577/3,337` (47.26%) exact, `1,860/3,337` (55.74%) IoU, `1,715/1,877` (91.37%, V=162) precision, F1 exact `62.30%`, F1 IoU `69.24%`.
- `v8` `combo_all5` (Switches 1–5): `1,821/3,337` (54.57%) exact, `2,037/3,337` (61.04%) IoU, `1,966/2,128` (92.39%, V=162) precision, F1 exact `68.61%`, F1 IoU `73.51%`.
- `v8` `combo_all5 + unk_inv` (Switches 1–6): `1,839/3,337` (55.11%, `+262` over `v7`) exact, `2,055/3,337` (61.58%) IoU, `1,984/2,146` (92.45%, V=162) precision, F1 exact `69.06%`, F1 IoU `73.92%`.
- All 12 hard acceptance gates for Switch 6 (`--enable-anchored-unknown-frame-inversion`, T4-only with explicit split alternative) passed on `dev14`:
  - `reverse_order = 0/1,998`, `true_non_twin = 0/505`, `independent_tandem = 806/806`, `independent_opposite = 806/806`, `L1Farm` 1-row `ext = 3` (`+0` new), `T1 = 580/582`, `T3 = 1,305/1,455` (0 loss), `junction_swapped = 335/4,597` (7.29% <= 8.0%), `inversion_flank_decoy = 310/806` (0 loss), `unk_inv` marginal seam precision = `18/18` (100.0%), net exact gain = `+18 >= +15`.

## Core Firewalls
- Zero RepeatMasker IDs anywhere in reconstruction (`reconstruct.py` strips `rm_id` and ignores SINE ID columns).
- Zero primate data inside reconstruction or calibration.
- Zero family names or hand-made lookup tables.
- Every v8 mechanism is gated behind an explicit CLI flag (`--enable-*`, or `--default-v8` loading `v8/v8_policy.json`).
- Manifest locked at `v8/frozen_v8.sha256`. Do not modify `v8/frozen_v8/` after freezing.
