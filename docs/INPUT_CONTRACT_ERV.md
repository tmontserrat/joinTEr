# TEjoiner-ERV (HERVarium) v0.7.1 — Input Contract

This document defines the exact input schema required by `scripts/03_reconstruct_neon.py` (`erv_fragments.pkl`, `non_erv_insertions.pkl`, `evidence_index.pkl`, and reference FASTA) and separates **required RepeatMasker `.out` / UCSC `rmsk` fields** from **optional `.align`-derived fields** (`fragment_align_evidence_v1.1`). The input contract is unchanged from v0.7; v0.7.1 adds only an optional `--k4-split-alts-tsv` transition table for publishing `v06_to_v07_transition` (`reason_code=k4_fix_split`) rows into `alternatives.tsv`.

---

## 1. Required ERV Fragment Fields (from RepeatMasker `.out` or UCSC `rmsk.txt.gz`)

Every record in `erv_by_chrom[chrom]` MUST provide these 19 fields. Any adapter consuming a standard RepeatMasker `.out` file or UCSC `rmsk.txt.gz` table can populate all of them without needing `.align` files:

| Field | Type | Coordinate / Value Convention | Source in `.out` / UCSC `rmsk` |
|---|---|---|---|
| `fkey` | `str` | Unique fragment identifier (e.g. `rm:<row>.<piece>` or `mm39:<row>.0`) | Row index + split piece index |
| `rm_row` | `int` | 1-based RepeatMasker row index (deterministic tie-breaker) | `.out` / `rmsk` line number |
| `piece` | `int` | Sub-piece index (`0` for unsplit `.out`/`rmsk` rows) | `0` (or overlap split index) |
| `chrom` | `str` | Contig/chromosome name matching reference FASTA | `.out` col 5 / `rmsk` `genoName` |
| `start` | `int` | **1-based inclusive** genomic start (`start >= 1`, `start <= end`) | `.out` col 6 / `rmsk` `genoStart + 1` |
| `end` | `int` | **1-based inclusive** genomic end | `.out` col 7 / `rmsk` `genoEnd` |
| `strand` | `str` | `"+"` or `"-"` (RepeatMasker `"C"` normalized to `"-"`) | `.out` col 9 / `rmsk` `strand` |
| `rm_name` | `str` | RepeatMasker repeat model name | `.out` col 10 / `rmsk` `repName` |
| `rm_class` | `str` | RepeatMasker `class/family` (e.g. `LTR/ERV1`, `LTR/ERVK`, `LTR/ERVL`, `LTR/ERVL-MaLR`) | `.out` col 11 / `rmsk` `repClass/repFamily` |
| `eff_class` | `str` | Effective ERV class used for compatibility grouping (equals `rm_class` for ERV rows) | `rm_class` |
| `is_non_erv` | `bool` | `False` for ERV-class rows (`True` only for optional competition-relabelled non-ERV rows) | `rm_class not in ERV_CLASSES` |
| `rm_id` | `int` | RepeatMasker chain ID (audit/provenance only; never rewarded in scoring) | `.out` col 15 / `rmsk` `id` |
| `div` | `float` | RepeatMasker `.out` raw percent mismatch divergence (`0.0`–`100.0`) | `.out` col 2 / `rmsk` `milliDiv / 10.0` |
| `sw_score` | `int` | RepeatMasker Smith–Waterman alignment score | `.out` col 1 / `rmsk` `swScore` |
| `part` | `str` | `"LTR"` or `"internal"` (derived from Dfam metadata or model-name adapter) | Dfam metadata / adapter |
| `frame_model` | `str` | Working consensus model name used for coordinates and compatibility | `rm_name` (or Dfam frame model) |
| `frame_model_len` | `int` | Consensus model length in bp (`>= 1`) | Dfam consensus length or `rep_end + rep_left` |
| `cons_start` | `int` | 1-based inclusive alignment start in `frame_model` consensus | `.out` cols 12–14 / `rmsk` `repStart/repEnd/repLeft` |
| `cons_end` | `int` | 1-based inclusive alignment end in `frame_model` consensus | `.out` cols 12–14 / `rmsk` `repStart/repEnd/repLeft` |

---

## 2. Optional `.align`-Derived Layer (`fragment_align_evidence_v1.1`)

These fields come from RepeatMasker `.align` post-processing (`fragment_align_evidence_v1.1` / competition relabelling) and are **strictly optional**. The engine runs cleanly without them (as on mouse `mm39`, or on human when `--no-align-evidence` is passed):

| Field | Type | Default when absent (`--no-align-evidence` / mouse) | Effect when present |
|---|---|---|---|
| `align_donor_model` | `str` | `""` | Provenance of best `.align` donor model |
| `align_donor_eq_frame` | `bool \| None` | `None` | When `False`, sets audit flag `frame_disagree = True` on seams touching this fragment (`scoring.py:603`) |
| `align_compatible_models` | `list[str]` | `[]` | Alternative models compatible with `.align` score |
| `competition_relabel` | `bool` | `False` | Allows `is_non_erv=True` rows with sufficient bitscore margin to join an ERV host (`scoring.py:315-319`) |
| `relabel_host_bits` | `float` | `0.0` | Host ERV nhmmer bitscore for competition relabel check (`>= relabel_min_host_bits`) |
| `relabel_own_bits` | `float` | `0.0` | Own non-ERV nhmmer bitscore for margin check (`host - own >= relabel_min_margin_bits`) |

Additional non-scoring provenance fields defaulted when absent: `subfamily` (`frame_model`), `ambiguous_model` (`False`), `unexplained_frame` (`False`), `frame_fallback` (`False`), `v11_element_id` (`""`).

### `--no-align-evidence` Behaviour

Passing `--no-align-evidence` to `03_reconstruct_neon.py` empties every optional `.align` field above identically to `scripts/build_mouse_x2.py` (`competition_relabel=False`, `relabel_host_bits=0.0`, `relabel_own_bits=0.0`, `align_donor_model=""`, `align_donor_eq_frame=None`, `align_compatible_models=[]`, `ambiguous_model=False`, `unexplained_frame=False`, `frame_fallback=False`, `v11_element_id=""`). Any `is_non_erv=True` competition rows fail the `competition_relabel` gate in `evaluate_seam`, become `non_ERV` singletons, and are dropped cleanly when `enable_v06_drop_non_erv_singletons=True`.

---

## 3. Required & Optional Auxiliary Inputs

- **Required:**
  - `non_erv_insertions.pkl`: per-chromosome sorted list of 12-tuples `(start, end, strand, rm_id, div, fam_top, cls, rep_name, cons_cov, rep_left, is_mobile, is_simple)` from RepeatMasker `.out`/`rmsk` for Wave-0 peeling.
  - `evidence_index.pkl`: genome-learned priors (`chrom_order`, `chrom_len`, `model_meta`, `family_tsd_len`, `ltr_int_compat`, `ltr_top_ints`, `cross_compat`, `recurrent_junctions`, `promiscuous_models`).
  - Reference genome FASTA (`--fasta`, with `.fai` index) for TSD scans, 5′–3′ LTR identity, and single-consensus alignment.
- **Optional layers inside `evidence_index.pkl` (recorded at start-up):**
  - `x2_by_chrom` (de novo LTRharvest/LTR_FINDER outer-end corroboration);
  - `cons_seqs` (Dfam consensus FASTA for on-the-fly single-consensus alignment);
  - `frag_domains` (retro-domain HMM hits for `dom_order` fallback);
  - `ins_key_cons` (BLASTN-verified recurrent insertion consensus extensions).

---

## 4. Startup Validation & Recording

At start-up, `03_reconstruct_neon.py` validates every fragment on the target chromosomes against the required contract (raising `ValueError` on missing required fields, invalid strand, or `start > end`), counts populated optional `.align` and evidence layers, and writes the full `input_contract` report into both `summary.json` and `self_audit/run_status.tsv` / `self_audit/run_status.json`.
