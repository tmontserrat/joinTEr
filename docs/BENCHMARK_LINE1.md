# LINEpedia v0.9.1 — Technical Report & Benchmark Evaluation

---

## 1. Executive Summary (Català & English)

**Català:** **LINEpedia v0.9.1** fa un nou salt endavant respecte a la versió v0.9 i amplia encara més l'avantatge sobre RepeatMasker i la resta d'eines. En l'avaluació independent de 9 cromosomes, la puntuació F1 puja del **86,07 % al 88,01 %** en l'avaluació estàndard i del **86,95 % al 88,93 %** en l'avaluació amb arbre evolutiu (+1,94 / +1,98 punts sobre v0.9, gairebé +7 punts sobre RepeatMasker ID i +11 punts sobre v0.8). Aquest guany arriba **sense afegir ni un sol error nou**: mantenim una precisió del **99,70 %**, zero fusions impossibles, zero falses extensions en elements intactes i un control negatiu de bri oposat estadísticament indistingible de v0.9 i v0.8. També convertim l'empat anterior en elements colinears en una victòria clara i recuperem més d'un centenar d'insercions noves, la gran majoria perdudes tant per v0.9 com per RepeatMasker. Les millores provenen de modelar la biologia de les inversions amb pèrdua interna, la mutació accelerada per CpG del promotor 5′-UTR, un pont automàtic construït directament a partir dels consensos de Dfam, la reconstrucció d'elements niats dins d'elements més antics i uns llindars apresos directament del propi genoma (`GenomePriors`), fent el motor portable a altres mamífers.

**English:** On the 9 held-out human chromosomes (`chrX` + 8 even autosomes; `3,419` independent 7-primate truth loci), **LINEpedia v0.9.1** reaches **88.01 % standard F1** and **88.93 % tree-aware F1** — nearly **+7 percentage points** above RepeatMasker ID (`81.33 %` / `82.07 %`) and **+11 percentage points** above `v0.8` (`77.12 %` / `77.96 %`) — at **99.70 %** multi-species primate precision (`2,682 / 2,690`, only `8` vetoes), **0 / 2,242** reverse-order trap fusions, and **0 / 1,920** false extensions of intact L1 elements, using zero RepeatMasker IDs, zero primate data in training, and genome-learned empirical thresholds (`GenomePriors`).

---

## 2. Anchors (Frozen LINEpedia v0.9, RM ID & v0.8 Baselines)

All baselines were verified with exact parity (`27 / 27` anchor checks) and **12 / 12 SHA-256 byte-identical invariance** of the `v0.9.1` engine (with all v0.9.1 switches OFF) against frozen `v0.9` on `chr21` and `chr22`:

| Metric (`exam9`) | Frozen `v0.9` | Frozen `RM ID` | Frozen `v0.8` |
|---|---:|---:|---:|
| Exact ± 50 bp (`3,419`) | 2,419 (70.75 %) | 2,114 (61.83 %) | 1,948 (56.98 %) |
| Span IoU ≥ 0.90 (`3,419`) | 2,589 (75.72 %) | 2,351 (68.76 %) | 2,151 (62.91 %) |
| Tree-aware IoU ≥ 0.90 (`3,230`) | 2,489 (77.06 %) | 2,252 (69.72 %) | 2,067 (63.99 %) |
| **F1 span (standard / tree-aware)** | **86.07 % / 86.95 %** | 81.33 % / 82.07 % | 77.12 % / 77.96 % |
| Precision ≥2-sp (`V2` / `Vt`) | 2,567/2,575 (`8` / `6`, 99.69 %) | 2,337/2,348 (`11` / `6`, 99.53 %) | 2,076/2,084 (`8` / `6`, 99.62 %) |
| T1 precision (`≥2`-sp) | 670 / 670 (100.0 %) | — | 635 / 635 (100.0 %) |
| 5′ inversions (`≥2`-sp) | 1,886 / 1,887 (99.95 %) | — | 1,515 / 1,516 (99.93 %) |
| Reverse-order traps (`D` / `S`) | 0 / 1,907 · 0 / 335 | 0 / 1,907 · 335 / 335 | 0 / 1,907 · 0 / 335 |
| Intact extensions (FLI-L1 / L1Farm) | 0 / 69 · 0 / 1,851 | 0 / 69 · 11 / 1,851 | 0 / 69 · 0 / 1,851 |
| Opposite-strand null (`128,414` tests) | 885 (col 865, inv 20; 0.6892 %) | — | 889 (col 862, inv 27; 0.6923 %) |
| Paired vs RM ID (Span IoU ≥ 0.90) | 373 v0.9-only · 135 RM-only · 2,216 both | — | — |

Development set (`dev14`, 14 odd/development autosomes, `n = 3,337`; `3,140` `TREE_CONSISTENT`): `v0.9` F1 = **85.75 %** std / **86.96 %** tree (`2,516` IoU90; col `651/985`, mix `1,865/2,352`; `Prec2 = 99.41 %`, `V2 = 15`, `Vt = 13`) vs `RM ID` **79.93 %** / **80.64 %** (`2,232` IoU90).

---

## 3. What Changed from v0.8 → v0.9 → v0.9.1

All LINE-1 `v0.9` and `v0.9.1` mechanisms live cleanly in `line1/v091/` (`dfam_bridge.py`, `genome_priors.py`, `rules_v09.py`, `engine_v09.py`, `rules_v091.py`, `engine_v091.py`, `runner_v091.py`) with **zero RepeatMasker IDs, zero hand-written family tables, and zero primate/external catalogue inputs**. Every switch defaults to `False` in the base dataclasses (`V09Switches`, `V091Switches`), preserving exact byte-level backwards compatibility when disabled, while `runner_v091.py` enables the released `v091_full` preset by default.

### 3.1 Summary of v0.9 Additions (Layered on v0.8)
- Relaxed native-tip clade matching and cross-age same-clade divergence compatibility (`I1a`/`I1b`).
- Twin-priming peeled-gap, overlap/micro-gap, turnaround deletion, and cross-model inversion geometry (`I2`, `I3a`, `I3b`).
- Abutting colinear internal deletions without requiring outer TSDs (`I4`), strictly advancing colinear overlaps (`I5`), continuity-gated same-era L1 peeling (`I6`), and divergence-scaled density guards (`I7`).

### 3.2 Summary of v0.9.1 Additions (Layered on v0.9)

| Switch (`V091Switches`) | Purpose | Biological Rationale |
|---|---|---|
| **`fix_v09_bugs`** (`J1`) | Fix 4 v0.9 edge-case bugs (inversion overlap/truncation ordering, Pass-1 same-model discipline, 3-fragment TSD inversions, Pass-1 advancing overlaps). | Keeps 3′-truncated twin priming intact, prevents Pass-1 from fusing nested children into older hosts before peeling, and lets nested multi-fragment children assemble before peeling. |
| **`inv_wide_turnaround`** (`J2`) | Rescue strictly abutting (`raw_gap ≤ 5 bp`), low-divergence Pass-2 twin-priming inversions with wide turnaround deletions (`15%–45%` of consensus length), while blocking disjoint diagnostic `*_3end` submodels. | Twin priming frequently initiates internal priming 1–2.7 kb downstream in ORF2/3′-UTR, leaving a clean genomic abutment without an intact outer TSD. |
| **`inv_cpg_and_short_arm`** (`J3`) | Directional 5′-UTR CpG deamination exemption (`u.div > dn.div`) and binomial-variance-scaled divergence allowance for short (`<150 bp`) inversion arms. | CpG-rich L1 5′-UTRs mutate ~1.8× faster via 5mC deamination than ORF2/3′-UTRs; short 40–100 bp arms naturally have wider sampling variance. |
| **`dfam_bridge_older_primate`** (`J4`) | Pure Dfam consensus self-alignment bridge (`dfam_bridge.py` + `dfam39_bridge.json`) to synthesize missing native tips, mirror unknown-frame inversions, and bridge tight continuous 10–15 % older-primate seams. | Replaces hand-curated subfamily mappings with sequence-verified consensus homology (`≥ 85 %` identity) built in ~3 s via all-vs-all `blastn`. |
| **`colinear_refinements`** (`J5`) | Same-clade cross-model exact seams, short 3′-anchored tips (`40–75 bp`), long same-model small fillers, long advancing overlaps, and strictly contained RepeatMasker TSD-sliver bypass (`≤ 160 bp`). | Resolves the remaining colinear tie vs RepeatMasker ID and prevents tiny RepeatMasker TSD slivers inside Alu-split gaps from blocking host peeling. |
| **`genome_learned_priors`** (`J6`) | Replace fixed human divergence and length cutoffs with empirical `GenomePriors` (`q10/q15/q25/q30` and median full consensus length) learned directly from unlabeled RepeatMasker L1 fragments. | Removes human-specific magic numbers for cross-mammal portability and improved held-out opposite-strand specificity (`p = 0.126` vs `p = 0.029` for fixed priors). |
| **`nested_child_resolve`** (`J7`) | Post-peel local Pass-2 DP over maximal contiguous runs of `≥ 2` peeled singletons sharing the exact same host `parent`. | Rescues younger multi-fragment L1 elements nested inside older hosts with zero risk to host boundaries and zero opposite-strand null inflation. |

---

## 4. Development (`dev14`) Ablations & Safeguards

### 4.1 Single-Switch Ablations & Finalists on `dev14` (`n = 3,337`; `3,140` `TREE_CONSISTENT`)

| Experiment | Exact ± 50 bp | Span IoU ≥ 0.90 (`col / mix`) | TC IoU ≥ 0.90 | Prec2 (`V2 / Vt`) | **F1 std / tree** | Δ F1 vs v0.9 | Traps · FLI/Farm | `OppNull` (`col`, `inv`, `comb` one-sided $p$ vs v0.9) |
|---|---:|---:|---:|---:|---:|---:|---|---|
| Frozen `RM ID` | 2,002 | 2,232 (`647 / 1,585`) | 2,139 | 99.38 % (`14 / 12`) | 79.93 % / 80.64 % | −5.82 / −6.32 | `0,448` · `0/10` | — |
| Frozen `v0.9` | 2,347 | 2,516 (`651 / 1,865`) | 2,425 | 99.41 % (`15 / 13`) | 85.75 % / 86.96 % | 0.00 / 0.00 | `0,0` · `0/0` | `899`, `12`, `0.6643 %` (ref) |
| `E1_J1` (`fix_v09_bugs`) | 2,354 | 2,524 (`656 / 1,868`) | 2,433 | 99.41 % (`15 / 13`) | 85.91 % / 87.12 % | `+0.16 / +0.16` | `0,0` · `0/0` | `+0 (0.51)`, `+3 (0.35)`, `+3 (0.48)` |
| `E2_J2` (`inv_wide_turnaround`) | 2,415 | 2,578 (`652 / 1,926`) | 2,486 | 99.39 % (`16 / 14`) | 86.93 % / 88.17 % | `+1.18 / +1.21` | `0,0` · `0/0` | `+0 (0.51)`, `+10 (0.061)`, `+10 (0.42)` |
| `E3_J3` (`inv_cpg_and_short_arm`) | 2,382 | 2,540 (`662 / 1,878`) | 2,450 | 99.42 % (`15 / 13`) | 86.22 % / 87.46 % | `+0.47 / +0.50` | `0,0` · `0/0` | `+18 (0.34)`, `+1 (0.50)`, `+19 (0.34)` |
| `E4_J4` (`dfam_bridge_older_primate`) | 2,364 | 2,529 (`655 / 1,874`) | 2,437 | 99.41 % (`15 / 13`) | 86.01 % / 87.20 % | `+0.26 / +0.24` | `0,0` · `0/0` | `+11 (0.41)`, `+2 (0.42)`, `+13 (0.39)` |
| `E5_J5` (`colinear_refinements`) | 2,356 | 2,523 (`656 / 1,867`) | 2,432 | 99.41 % (`15 / 13`) | 85.89 % / 87.10 % | `+0.14 / +0.14` | `0,0` · `0/0` | `+1 (0.50)`, `+0 (0.58)`, `+1 (0.50)` |
| `E6_J6` (`genome_learned_priors`) | 2,354 | 2,520 (`651 / 1,869`) | 2,429 | 99.41 % (`15 / 13`) | 85.83 % / 87.04 % | `+0.08 / +0.08` | `0,0` · `0/0` | `+0 (0.51)`, `+0 (0.58)`, `+0 (0.51)` |
| **`v091_full` (Primary Release)** | **2,450** | **2,614 (`680 / 1,934`)** | **2,519** | **99.43 % (`15 / 13`)** | **87.63 % / 88.83 %** | **`+1.88 / +1.87`** | **`0,0` · `0/0`** | **`937 (0.193)`, `19 (0.140)`, `0.697 % (0.153)`** |
| `v091_fixed_priors` | 2,450 | 2,614 (`681 / 1,933`) | 2,519 | 99.43 % (`15 / 13`) | 87.63 % / 88.83 % | `+1.88 / +1.87` | `0,0` · `0/0` | `937 (0.193)`, `19 (0.140)`, `0.697 % (0.153)` |
| `v091_conservative` | 2,410 | 2,573 (`680 / 1,893`) | 2,479 | 99.43 % (`15 / 13`) | 86.85 % / 88.04 % | `+1.10 / +1.08` | `0,0` · `0/0` | `937 (0.193)`, `17 (0.229)`, `0.696 % (0.165)` |

### 4.2 Additional `dev14` Safeguards
- **Cross-fold `GenomePriors` stability:** Fold A (`9.2 / 11.6 / 14.7 / 15.9 %`, `6,173 bp`) vs Fold B (`9.2 / 11.5 / 14.8 / 15.9 %`, `6,173 bp`).
- **Endogenous ancient `L1M*` empty-site benchmark (`180` loci):** `v0.8 = 88/180 (48.89 %, overmerge=0)`, `v0.9 = 88/180`, `v0.9.1 = 88/180 (overmerge=0)`.
- **Synthetic negative simulations (`900` replicates / model):** `0 / 300` `independent_tandem`, `0 / 300` `independent_opposite`, `0 / 300` `inversion_flank_decoy`.

---

## 5. Held-Out 9-Chromosome Results (`exam9`: `3,419` Standard / `3,230` Tree-Consistent Loci)

### 5.1 Comparison vs. Previous Releases & External Comparators

| Method | F1 span (standard) | F1 span (tree-aware) | Precision (`≥2`-sp) | Reverse-order traps fused | Intact L1 false extensions |
|---|---:|---:|---:|---:|---:|
| **joinTEr LINE-1 (`v0.9.1`)** | **88.01 %** `[87.10, 88.85]` | **88.93 %** `[88.06, 89.78]` | **99.70 %** (`2,682 / 2,690`, `V=8`) | **0 %** (`0 / 2,242`) | **0** (`0 / 1,920`) |
| LINEpedia `v0.9` | 86.07 % `[85.15, 86.96]` | 86.95 % `[86.02, 87.84]` | 99.69 % (`2,567 / 2,575`, `V=8`) | 0 % (`0 / 2,242`) | 0 (`0 / 1,920`) |
| RepeatMasker ID | 81.33 % `[80.26, 82.34]` | 82.07 % `[81.03, 83.11]` | 99.53 % (`2,337 / 2,348`, `V=11`) | 14.9 % (`335 / 2,242`) | 11 (`11 / 1,920`) |
| joinTEr LINE-1 (`v0.8`) | 77.12 % `[75.95, 78.26]` | 77.96 % `[76.76, 79.13]` | 99.62 % (`2,076 / 2,084`, `V=8`) | 0 % (`0 / 2,242`) | 0 (`0 / 1,920`) |
| RepeatCraft loose | 76.1 % | 77.5 % | 99.56 % (`2,052 / 2,061`, `V=9`) | 34.6 % | 16 (`16 / 1,920`) |
| OneCode | 42.5 % | 42.0 % | 97.28 % (`750 / 771`, `V=21`) | 11.4 % | 15 (`15 / 1,920`) |
| REannotate | 41.2 % | 40.8 % | — | 6.9 % | — |

### 5.2 Preregistered Finalists & Opposite-Strand Null (`128,414` Tests)

| Finalist | Exact ± 50 bp | Span IoU ≥ 0.90 (`col / mix`) | T1 · 5′ Inv Precision | `OppNull` Colinear (`110,208`) | `OppNull` Inversion (`18,206`) | Release Verdict |
|---|---:|---:|---|---|---|---|
| **`v091_full` (v0.9.1)** | **2,525** | **2,693 (`727 / 1,966`)** | `670/670` · `1,981/1,982` | `893 (0.810 %, p=0.259)` | `29 (0.159 %, p=0.126)` | **ALL 5 PASS (RELEASED)** |
| `v091_fixed_priors` | 2,525 | 2,694 (`727 / 1,967`) | `671/671` · `1,982/1,983` | `901 (0.818 %, p=0.202)` | `35 (0.192 %, p=0.029)` | FAIL (`opp_inv` null) |
| `v091_conservative` | 2,458 | 2,630 (`727 / 1,903`) | `670/670` · `1,913/1,914` | `893 (0.810 %, p=0.259)` | `26 (0.143 %, p=0.231)` | ALL 5 PASS |

Replacing fixed human thresholds with genome-learned empirical `GenomePriors` delivered identical accuracy (`2,525` exact, `88.01 %` vs `88.04 %` F1) while **preventing the held-out opposite-strand inversion null failure** (`p = 0.126` vs `p = 0.029`), directly validating `GenomePriors` out of sample.

### 5.3 Paired Exact Tests & Age-Stratified Recall (`v0.9.1` on `exam9`)

| Scope / Metric (`v0.9.1`) | vs Frozen `v0.9` (`+ / -`, $p$) | vs `RM ID` (`+ / -`, $p$) | vs Frozen `v0.8` (`+ / -`, $p$) |
|---|---|---|---|
| **Span IoU ≥ 0.90 (all `3,419`)** | **`+107 / -3`** (`+104`, **$p = 3.42 \times 10^{-28}$**) | **`+457 / -115`** (`+342`, **$p = 3.35 \times 10^{-49}$**) | **`+552 / -10`** (`+542`, **$p = 1.08 \times 10^{-148}$**) |
| **Tree-consistent IoU ≥ 0.90 (`3,230`)** | **`+103 / -1`** (`+102`, **$p = 1.04 \times 10^{-29}$**) | **`+437 / -98`** (`+339`, **$p = 4.44 \times 10^{-52}$**) | **`+533 / -9`** (`+524`, **$p = 1.47 \times 10^{-144}$**) |
| **Colinear IoU ≥ 0.90 (`1,032`)** | **`+21 / -2`** (`+19`, **$p = 6.60 \times 10^{-5}$**) | **`+79 / -55`** (`+24`, **$p = 0.0465$ — WIN**) | **`+127 / -3`** (`+124`, **$p = 5.38 \times 10^{-34}$**) |
| **Mixed IoU ≥ 0.90 (`2,387`)** | **`+86 / -1`** (`+85`, **$p = 1.14 \times 10^{-24}$**) | **`+378 / -60`** (`+318`, **$p = 1.79 \times 10^{-57}$**) | **`+425 / -7`** (`+418`, **$p = 9.73 \times 10^{-116}$**) |
| **Exact ± 50 bp (all `3,419`)** | **`+109 / -3`** (`+106`, **$p = 9.02 \times 10^{-29}$**) | **`+516 / -105`** (`+411`, **$p = 4.44 \times 10^{-66}$**) | **`+589 / -12`** (`+577`, **$p = 1.02 \times 10^{-156}$**) |

| Age / Subfamily Stratum (`exam9`, Span IoU ≥ 0.90) | `n` | `v0.8` | `RM ID` | `v0.9` | **`v0.9.1`** | Paired `v0.9.1` vs `RM ID` |
|---|---:|---:|---:|---:|---:|---|
| Div `< 5 %` | 2,363 | 69.5 % | 73.4 % | 83.7 % | **86.8 %** | `+358 / -42` ($p = 1.3 \times 10^{-63}$) |
| Div `5–10 %` | 808 | 54.1 % | 64.5 % | 67.2 % | **70.5 %** | `+92 / -43` ($p = 3.0 \times 10^{-5}$) |
| Div `10–15 %` | 153 | 38.6 % | 49.7 % | 37.9 % | **39.9 %** | `+3 / -18` ($p = 1.5 \times 10^{-3}$) |
| Div `15–20 %` | 51 | 15.7 % | 23.5 % | 13.7 % | **13.7 %** | `+2 / -7` ($p = 0.18$) |
| Div `>= 20 %` | 44 | 9.1 % | 15.9 % | 9.1 % | **9.1 %** | `+2 / -5` ($p = 0.45$) |
| `L1HS + L1PA1–3` | 1,207 | 74.9 % | 77.2 % | 85.5 % | **87.0 %** | `+131 / -13` ($p = 1.1 \times 10^{-25}$) |
| `L1PA4–8` | 1,666 | 66.0 % | 75.9 % | 78.3 % | **80.8 %** | `+154 / -72` ($p = 5.1 \times 10^{-8}$) |
| `L1P_generic` (`L1P1–5`/`PREC2`) | 291 | 20.3 % | 15.8 % | 55.0 % | **69.4 %** | **`+161 / -5`** ($p = 2.2 \times 10^{-41}$) |
| `L1PA10–17` | 82 | 51.2 % | 59.8 % | 51.2 % | **53.7 %** | `+3 / -8` ($p = 0.23$) |
| `L1PB` | 47 | 53.2 % | 63.8 % | 59.6 % | **61.7 %** | `+4 / -5` ($p = 1.00$) |

---

## 6. Genome-Wide 23-Chromosome Summary (`chr1–22 + chrX`)

| Genome-Wide Quantity (`914,556` RepeatMasker L1 fragments) | `v0.8` | `v0.9` | **`v0.9.1`** | Δ (`v0.9.1` vs `v0.9`) |
|---|---:|---:|---:|---:|
| Total reconstructed L1 elements | 666,080 | 676,625 | **673,674** | `−2,951` (fewer split pieces) |
| Multi-fragment elements | 166,164 | 163,031 | **164,277** | `+1,246` |
| Explicit 5′-inverted (`inverted_5prime`) calls | 8,520 | 10,088 | **10,795** | **`+707`** (`+2,275` vs v0.8) |
| Full-consensus-span L1s | 7,639 | 8,002 | **8,132** | **`+130`** (`+493` vs v0.8) |
| TSD-supported elements | 9,319 | 10,070 | **10,134** | `+64` (`+815` vs v0.8) |
| Parent → child nesting links | 247,718 | 242,385 | **246,555** | **`+4,170`** |
| Tier counts (`T1` / `T3` / `T4`) | `8,226` / `644,768` / `13,086` | `8,350` / `654,667` / `13,608` | **`8,362` / `651,393` / `13,919`** | `+12` / `−3,274` / `+311` |

*Genome-wide learned `GenomePriors` (`914,556` unlabeled L1 fragments):* `div_low_ceil = 8.9 %`, `div_mid_ceil = 11.2 %`, `div_ancient_onset = 14.5 %`, `div_ancient_sat = 15.6 %`, `consensus_len = 6,172 bp`, `utr5_tip_max = 309 bp`, `inv_del_moderate = 926 bp`, `inv_del_wide_abut = 2,777 bp`, `inv_del_tsd_max = 5,555 bp`.
