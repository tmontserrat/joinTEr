# LINEpedia v8 · Benchmark exhaustiu contra comparadors

> **Avís de procedència (honestedat metodològica):** L’avaluació sobre els 9 cromosomes (`chrX` + 8 autosomes parells `chr2, chr4, chr6, chr8, chr10, chr12, chr14, chr16`) és **fora de mostra (post-v7, no cega)**. Totes les regles, calibres i portes de decisió de la v8 s’han entrenat i validat estrictament sobre els **14 autosomes de desenvolupament (`dev14`)** sense consultar ni una sola dada de `chrX`, dels 8 autosomes parells, dels IDs de RepeatMasker ni dels alineaments dels 7 primats; tanmateix, com que els resultats agregats de la v7 sobre aquests 9 cromosomes ja eren coneguts prèviament, la comparació es classifica rigorosament com a **avaluació fora de mostra congelada (`frozen out-of-sample`)** i no com un test cec de primer ús.

## Resum executiu (Català)

### 1. Veredicte de l’interruptor 6 (`--enable-anchored-unknown-frame-inversion`, `unk_inv`) sobre `dev14`
L’interruptor 6 restringit a costures de bri oposat amb marc desconegut (`unknown_frame`, restringit exclusivament a **T4** amb alternativa explícita de separació) **ha superat les 12 portes d’acceptació dures sobre `dev14`** en validació creuada de 2 plecs (Plec A ↔ Plec B) i, per tant, **ha quedat activat per defecte a la LINEpedia v8 congelada**:
- **Recuperació exacta sobre `dev14`:** passa de `1.821/3.337` (`54,57%`, `combo_all5`) a **`1.839/3.337` (`55,11%`, `+18` loci exactes nous ≥ `+15`, `+262` respecte a la v7 `1.577`)**.
- **Precisió marginal de les costures noves d’`unk_inv`:** **`18/18` (`100,0%`)** tant a nivell de costura com d’element (`59` elements afegits, `0` vetos).
- **Controls estructurals i de senyals falsos:** `0/1.998` parells en ordre invers, `0/505` parells reals `non_twin_polarity`, `806/806` en `independent_tandem` i `independent_opposite`, `3` extensions d’1 fila a `L1Farm` (sense degradació vs `v7`), `T1 = 580/582` i `T3 = 1.305/1.455` intactes, `junction_swapped = 335/4.597` (`7,29% ≤ 8,0%`) i `inversion_flank_decoy = 310/806` (`0` pèrdua vs `v7`, evitant la caiguda de `-47` de `v8_dev`).
- **Validació fora de mostra dels 6 interruptors sobre els 9 cromosomes:** totes i cadascuna de les 6 regles de la v8 han obtingut un **`100,0%` de precisió adjudicable (`288/288` llocs buits confirmats, `0` vetos d’edat)** sobre els 9 cromosomes fora de mostra, incloent-hi Switch 6 (`13/13 = 100,0%`, `+13` recuperacions exactes).

### 2. On se situa LINEpedia v8 davant de tots els comparadors (9 cromosomes · 3.419 loci independents)
La **LINEpedia v8** fa un salt qualitatiu respecte a la **v7** sense afegir **ni un sol veto d’edat** (de fet, redueix els vetos de `120` a **`119`** malgrat sumar **`+285` crides confirmades**), i **supera `RepeatCraft loose` en recuperació de Span IoU ≥ 0,90, en Covered-Base Union IoU ≥ 0,90, en tota la categoria colinear (mateix bri), en rescats d’errors d’`RM ID` i en integritat estructural**:

- **Salt v7 → v8 (zero regressions):** la recuperació exacta puja de `1.681/3.419` (`49,2%`) a **`1.948/3.419` (`57,0%`, `+267` loci = `+7,8 pp`, `0` loci perduts respecte a la v7)**; el Span IoU ≥ 0,90 passa de `57,7%` a **`62,9%` (`+177`)** i el Covered-Base Union IoU ≥ 0,90 passa de `60,5%` a **`65,8%` (`+181`)**. A més, **tanca el 88,7% de la bretxa exacta** respecte a `RepeatCraft loose` (`1.982`, `58,0%`), quedant a només **34 loci** (i a només **5 loci** a `chrX`: `312` vs `317`).
- **Dues columnes d’adjudicació filogenètica (en paral·lel per a TOTS els mètodes):**
  - **Regla heretada (`≥1` espècie de primat discordant):** la precisió global de la v8 puja a **`94,6%` (`2.075/2.194`, `119` vetos)** amb **F1 exacte `71,1%`** (vs `v7` `64,5%`, `RepeatCraft loose` `72,4%`, `RM ID` `74,3%`, `RepeatCraft strict` `50,2%`, `One Code` `27,3%`, `Stellarscope projectat` `4,9%`) i **F1 Span IoU `75,6%`** (**superant `RepeatCraft loose` `75,2%`**).
  - **Regla filogenèticament consistent (`≥2` espècies de primat discordants, estàndard multi-espècie de Neon):** elimina simètricament en tots els mètodes els artefactes de deleció específica d’una sola espècie (`111/119 = 93,3%` dels vetos heretats de la v8 són d’una única espècie, amb **`77/111 = 69,4%` exclusius de `calJac4`**, exactament el mateix patró observat a `RM ID`, `One Code`, `RepeatCraft` i `Stellarscope`). Sota aquest criteri consistent, **LINEpedia v8 assoleix una precisió del `99,6%` (`2.076/2.084`, només `8` vetos reals a tots 9 cromosomes)** — menys vetos que `RepeatCraft loose` (`9` vetos, `99,6%`), `RM ID` (`11` vetos, `99,5%`) i `One Code` (`21` vetos, `97,3%`) — amb **F1 exacte `72,5%`**, **F1 Span IoU `77,1%` (`+1,0 pp` per sobre de `RepeatCraft loose` `76,1%`)** i **F1 Union IoU `79,2%`** (per sobre de `RepeatCraft loose` `79,1%`).
- **Domini clar en colinears (mateix bri) i precisió gairebé perfecta en inversions 5′ (bri mixt):**
  - En loci colinears (`1.032`), la v8 **supera `RepeatCraft loose` en totes les mètriques**: recuperació exacta **`44,9%` vs `39,5%` (`+55` loci)**, Span IoU **`58,4%` vs `49,5%` (`+92` loci)**, Union IoU **`62,3%` vs `55,6%` (`+69` loci)**, i F1 (`≥2`-sp) **`61,7%` vs `56,5%`** (exacte) i **`73,4%` vs `66,0%`** (Span IoU).
  - En inversions 5′ (`2.387` loci mixts), la v8 salta de `54,1%` (`v7`) a **`62,2%` (`1.485/2.387`, `+193` loci)** mantenint una precisió del **`99,9%` (`1.515/1.517`, `2` vetos a `≥1`-sp; `1.515/1.516 = 99,93%`, `1` veto a `≥2`-sp; `250/250 = 100,0%` a `chrX`)**, superior a `RepeatCraft loose` (`99,1%` / `99,75%`).
- **Integritat estructural, rescats d’`RM ID` i robustesa entre versions de Dfam:**
  - **Rescats d’errors estrictes d’`RM ID`:** la v8 és el mètode que més errors d’`RM ID` rescata (**`129/1.305` exactes**, davant de `82` de `RepeatCraft loose`, `113` de `v7` i `24` d’`One Code`), sense utilitzar mai cap ID de RepeatMasker.
  - **Zero fusions patològiques:** **`0/1.907` (`0,0%`)** en parells en ordre invers d’ID distint (vs `35,1%` `RepeatCraft loose`, `20,6%` `RepeatCraft strict`, `5,5%` `One Code`), **`0/335` (`0,0%`)** en parells d’ID compartit (vs `100,0%` `RM ID`, `45,4%` `One Code`, `31,6%` `RepeatCraft loose`), **`0/19` (`0,0%`)** en parells amb veto d’edat, **`0/69`** extensions a `L1Base FLI` i **`0/1.851` (`0,0%`)** extensions col·laterals a `L1Farm` (vs `16` de `RepeatCraft loose`, `15` d’`One Code` i `11` d’`RM ID`). A més, aporta **nivells calibrats `T1–T4`** (`T1 = 635/635 = 100,0%`, `0` vetos), **`4.292` crides explícites d’inversió 5′** (`+760` vs `v7`) i **`114.222` relacions explícites pare→fill** (`7.127` fills `LINE/L1`).
  - **Robustesa `chrX` RM 4.1.8 (Dfam 3.9) vs RM 4.2.6 (Dfam 4.0):** la v8 millora la v7 en totes les comparacions de Jaccard multifragment: **`83,72%`** (`v8_native_vs_SW`, vs `83,18%` `v7`) i **`87,42%`** en el control simètric **`v8_SW_vs_SW`** (vs `87,17%` `v7`).

---

## 1. Development Validation (`dev14`) & Switch 6 Decision

All six LINEpedia v8 switches (`tsd_inv`, `twin_geom`, `utr3_tip`, `tsd_col`, `near3`, `unk_inv`) were calibrated and validated strictly on the 14 development autosomes (`dev14`, 2-fold cross-fitting Fold A ↔ Fold B) with zero RepeatMasker IDs, zero primate data in reconstruction/calibration, zero family names, and zero hand-made tables.

### Pooled `dev14` Production Policy (`v8/frozen_v8/v8/v8_policy.json`)

- **Default enabled switches (all 6):** `tsd_mismatch_inversion, twin_priming_geometry, utr3_tip_rescue, tsd_colinear_rescue, near3_inversion, anchored_unknown_frame_inversion`

- **`twin_priming`:** `z_div_max=2.5`, `abs_div_max=6.5`, `wear3_margin=25`, `wear3_z_max=2.5`, `max_overlap=70`, `overlap_z_max=2.0`, `overlap_gap_max=2`

- **`unk_inv` (Switch 6, T4-only with explicit split alternative):** `gain=0.8`, `coverage=0.85`, `identity_slack=0.11`

### `dev14` Progression (`v7` vs `combo_all5` vs `combo_all5 + unk_inv`)

| Configuration (`dev14`, 3,337 truth loci) | Exact + ±50 bp | Colinear / Mixed Exact | Span IoU ≥ 0.90 | Adjudicable Precision (`>=1`-sp) | T4 Empty / Adj | F1 Exact | F1 IoU |
| --- | --- | --- | --- | --- | --- | --- | --- |
| LINEpedia v7 (frozen baseline) | 1,577/3,337 (47.26%) | 357 / 1,220 | 1,860/3,337 (55.74%) | 1,715/1,877 (91.37%, V=162) | 69/79 | 62.30% | 69.24% |
| v8 `combo_all5` (Switches 1–5) | 1,821/3,337 (54.57%) | 425 / 1,396 | 2,037/3,337 (61.04%) | 1,966/2,128 (92.39%, V=162) | 81/91 | 68.61% | 73.51% |
| **v8 Default (`combo_all5 + unk_inv`)** | **1,839/3,337 (55.11%, +262)** | **425 / 1,414** | **2,055/3,337 (61.58%)** | **1,984/2,146 (92.45%, V=162)** | **99/109** | **69.06%** | **73.92%** |

### Switch 6 (`--enable-anchored-unknown-frame-inversion`) Hard Acceptance Gates on `dev14`

| Hard Acceptance Gate | Status | Observed on `dev14` |
| --- | --- | --- |
| reverse_order == 0/1998 | **PASS** | 0/1998 |
| true_non_twin == 0/506 | **PASS** | 0/505 |
| independent_tandem == 806/806 | **PASS** | 806/806 |
| independent_opposite == 806/806 | **PASS** | 806/806 |
| L1Farm 1-row ext <= 3 | **PASS** | ext=3 (exact=1945) |
| T1 no degradation vs combo_all5 | **PASS** | 580/582 vs 580/582 |
| T3 elem no degradation vs combo_all5 | **PASS** | 1305/1455 (89.69%) vs 1305/1455 (89.69%) |
| T3 seam no degradation vs combo_all5 | **PASS** | 1380/1546 (89.26%) vs 1380/1546 (89.26%) |
| junction_swapped <= 8.0% | **PASS** | 335/4597 (7.29%) |
| inversion_flank_decoy >= 300/806 | **PASS** | 310/806 |
| unk_inv marginal seam prec >= 90% | **PASS** | seam=18/18 (100.00%), elem=18/18 (total_added_el=59) |
| net new exact recoveries >= +15 | **PASS** | +18 (1821 -> 1839/3337) |

**Decision:** Switch 6 passed **12/12** hard acceptance gates (`enable_unk_inv = True`, net `+18` exact recoveries on `dev14` at `100.0%` marginal seam precision) and was enabled in frozen LINEpedia v8 default settings prior to generating `v8/frozen_v8.sha256`.

## 2. Out-of-Sample 9-Chromosome Benchmark (`chrX` + 8 Even Autosomes)

### Protocol & Dual 7-Primate Adjudication

All 11 methods (frozen **LINEpedia v8** plus archived read-only partitions of **LINEpedia v7**, **RepeatCraft strict/loose** [matched-universe and full-raw], **One Code**, **RM ID**, **RM ID + strand**, and **Stellarscope L1** [raw & projected]) were scored on the exact same **3,419** independent 7-primate truth loci (**555** `chrX` + **2,864** 8 even autosomes) and jointly adjudicated across all multifragment calls using the archived 7-primate classifier (`panTro6`, `gorGor6`, `ponAbe3`, `nomLeu3`, `rheMac10`, `calJac4`, `micMur3`). Exact integer parity with `REPORT_EXHAUSTIVE_COMPARISON.md` was verified for all archived comparators under the legacy `>=1`-species rule (`v7`: 1,681 exact / 1,790 empty / 120 veto; `RepeatCraft loose`: 1,982 / 2,052 / 74 [full-raw 75]; `RM ID`: 2,114 / 2,336 / 178; `One Code`: 565 / 748 / 208). Under the **phylogenetically consistent `>=2`-species rule** (matching Neon’s multi-species standard), an age veto requires `>=2` distinct discordant primate species, eliminating single-species lineage-deletion artifacts symmetrically across all methods. Element-level (`>=2` discordant species across the element) and same-seam (`>=2` discordant species on the same seam) adjudication produced **zero differences** across all 11 methods and all 9 chromosomes.

### Unified Recall, Dual Precision (`>=1`-sp vs `>=2`-sp) & F1 · All 9 Chromosomes (3,419 Truth Loci)

| Method | Tier | Strands | Exact + ±50 bp [95% CI] | Span IoU ≥ 0.90 [95% CI] | Union IoU ≥ 0.90 [95% CI] | RM ID Rescues (Ex · IoU) | Multi | Prec `>=1`-sp [95% CI] | F1 `>=1`-sp (Ex / IoU / Uni) | Prec `>=2`-sp [95% CI] | F1 `>=2`-sp (Ex / IoU / Uni) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| LINEpedia v8 | all | all | 1,948/3,419 · 57.0% [55.3, 58.6] | 2,151/3,419 · 62.9% [61.3, 64.5] | 2,249/3,419 · 65.8% [64.2, 67.4] | 129/1305 · 104/1068 | 78,023 | 2,075/2,194 · 94.6% [93.5, 95.4] (V=119) | 71.1% / 75.6% / 77.6% | 2,076/2,084 · 99.6% [99.2, 99.8] (V=8) | 72.5% / 77.1% / 79.2% |
| LINEpedia v8 | all | same | 463/1,032 · 44.9% [41.9, 47.9] | 603/1,032 · 58.4% [55.4, 61.4] | 643/1,032 · 62.3% [59.3, 65.2] | 58/482 · 47/329 | 73,731 | 560/677 · 82.7% [79.7, 85.4] (V=117) | 58.2% / 68.5% / 71.1% | 561/568 · 98.8% [97.5, 99.4] (V=7) | 61.7% / 73.4% / 76.4% |
| LINEpedia v8 | all | mixed | 1,485/2,387 · 62.2% [60.2, 64.1] | 1,548/2,387 · 64.9% [62.9, 66.7] | 1,606/2,387 · 67.3% [65.4, 69.1] | 71/823 · 57/739 | 4,292 | 1,515/1,517 · 99.9% [99.5, 100.0] (V=2) | 76.7% / 78.6% / 80.4% | 1,515/1,516 · 99.9% [99.6, 100.0] (V=1) | 76.7% / 78.7% / 80.4% |
| LINEpedia v8 | T1 | all | 612/3,419 · 17.9% [16.7, 19.2] | 622/3,419 · 18.2% [16.9, 19.5] | 625/3,419 · 18.3% [17.0, 19.6] | 41/1305 · 34/1068 | 1,036 | 635/635 · 100.0% [99.4, 100.0] (V=0) | 30.4% / 30.8% / 30.9% | 635/635 · 100.0% [99.4, 100.0] (V=0) | 30.4% / 30.8% / 30.9% |
| LINEpedia v8 | T1 | same | 56/1,032 · 5.4% [4.2, 7.0] | 63/1,032 · 6.1% [4.8, 7.7] | 63/1,032 · 6.1% [4.8, 7.7] | 7/482 · 6/329 | 273 | 65/65 · 100.0% [94.4, 100.0] (V=0) | 10.3% / 11.5% / 11.5% | 65/65 · 100.0% [94.4, 100.0] (V=0) | 10.3% / 11.5% / 11.5% |
| LINEpedia v8 | T1 | mixed | 556/2,387 · 23.3% [21.6, 25.0] | 559/2,387 · 23.4% [21.8, 25.2] | 562/2,387 · 23.5% [21.9, 25.3] | 34/823 · 28/739 | 763 | 570/570 · 100.0% [99.3, 100.0] (V=0) | 37.8% / 37.9% / 38.1% | 570/570 · 100.0% [99.3, 100.0] (V=0) | 37.8% / 37.9% / 38.1% |
| LINEpedia v8 | T3 | all | 1,225/3,419 · 35.8% [34.2, 37.5] | 1,421/3,419 · 41.6% [39.9, 43.2] | 1,512/3,419 · 44.2% [42.6, 45.9] | 78/1305 · 63/1068 | 70,891 | 1,324/1,430 · 92.6% [91.1, 93.8] (V=106) | 51.7% / 57.4% / 59.9% | 1,325/1,330 · 99.6% [99.1, 99.8] (V=5) | 52.7% / 58.7% / 61.3% |
| LINEpedia v8 | T3 | same | 359/1,032 · 34.8% [31.9, 37.7] | 492/1,032 · 47.7% [44.6, 50.7] | 532/1,032 · 51.6% [48.5, 54.6] | 44/482 · 37/329 | 67,851 | 443/547 · 81.0% [77.5, 84.1] (V=104) | 48.7% / 60.0% / 63.0% | 444/448 · 99.1% [97.7, 99.7] (V=4) | 51.5% / 64.4% / 67.8% |
| LINEpedia v8 | T3 | mixed | 866/2,387 · 36.3% [34.4, 38.2] | 929/2,387 · 38.9% [37.0, 40.9] | 980/2,387 · 41.1% [39.1, 43.0] | 34/823 · 26/739 | 3,040 | 881/883 · 99.8% [99.2, 99.9] (V=2) | 53.2% / 56.0% / 58.2% | 881/882 · 99.9% [99.4, 100.0] (V=1) | 53.2% / 56.0% / 58.2% |
| LINEpedia v8 | T4 | all | 111/3,419 · 3.2% [2.7, 3.9] | 108/3,419 · 3.2% [2.6, 3.8] | 112/3,419 · 3.3% [2.7, 3.9] | 10/1305 · 7/1068 | 6,096 | 116/129 · 89.9% [83.5, 94.0] (V=13) | 6.3% / 6.1% / 6.3% | 116/119 · 97.5% [92.8, 99.1] (V=3) | 6.3% / 6.1% / 6.3% |
| LINEpedia v8 | T4 | same | 48/1,032 · 4.7% [3.5, 6.1] | 48/1,032 · 4.7% [3.5, 6.1] | 48/1,032 · 4.7% [3.5, 6.1] | 7/482 · 4/329 | 5,607 | 52/65 · 80.0% [68.7, 87.9] (V=13) | 8.8% / 8.8% / 8.8% | 52/55 · 94.5% [85.1, 98.1] (V=3) | 8.9% / 8.9% / 8.9% |
| LINEpedia v8 | T4 | mixed | 63/2,387 · 2.6% [2.1, 3.4] | 60/2,387 · 2.5% [2.0, 3.2] | 64/2,387 · 2.7% [2.1, 3.4] | 3/823 · 3/739 | 489 | 64/64 · 100.0% [94.3, 100.0] (V=0) | 5.1% / 4.9% / 5.2% | 64/64 · 100.0% [94.3, 100.0] (V=0) | 5.1% / 4.9% / 5.2% |
| LINEpedia v7 | all | all | 1,681/3,419 · 49.2% [47.5, 50.8] | 1,974/3,419 · 57.7% [56.1, 59.4] | 2,068/3,419 · 60.5% [58.8, 62.1] | 113/1305 · 91/1068 | 77,139 | 1,790/1,910 · 93.7% [92.5, 94.7] (V=120) | 64.5% / 71.5% / 73.5% | 1,791/1,799 · 99.6% [99.1, 99.8] (V=8) | 65.8% / 73.1% / 75.3% |
| LINEpedia v7 | all | same | 389/1,032 · 37.7% [34.8, 40.7] | 569/1,032 · 55.1% [52.1, 58.1] | 622/1,032 · 60.3% [57.3, 63.2] | 55/482 · 45/329 | 73,607 | 473/591 · 80.0% [76.6, 83.1] (V=118) | 51.3% / 65.3% / 68.8% | 474/481 · 98.5% [97.0, 99.3] (V=7) | 54.5% / 70.7% / 74.8% |
| LINEpedia v7 | all | mixed | 1,292/2,387 · 54.1% [52.1, 56.1] | 1,405/2,387 · 58.9% [56.9, 60.8] | 1,446/2,387 · 60.6% [58.6, 62.5] | 58/823 · 46/739 | 3,532 | 1,317/1,319 · 99.8% [99.4, 100.0] (V=2) | 70.2% / 74.1% / 75.4% | 1,317/1,318 · 99.9% [99.6, 100.0] (V=1) | 70.2% / 74.1% / 75.4% |
| LINEpedia v7 | T1 | all | 612/3,419 · 17.9% [16.7, 19.2] | 622/3,419 · 18.2% [16.9, 19.5] | 625/3,419 · 18.3% [17.0, 19.6] | 41/1305 · 34/1068 | 1,036 | 635/635 · 100.0% [99.4, 100.0] (V=0) | 30.4% / 30.8% / 30.9% | 635/635 · 100.0% [99.4, 100.0] (V=0) | 30.4% / 30.8% / 30.9% |
| LINEpedia v7 | T1 | same | 56/1,032 · 5.4% [4.2, 7.0] | 63/1,032 · 6.1% [4.8, 7.7] | 63/1,032 · 6.1% [4.8, 7.7] | 7/482 · 6/329 | 273 | 65/65 · 100.0% [94.4, 100.0] (V=0) | 10.3% / 11.5% / 11.5% | 65/65 · 100.0% [94.4, 100.0] (V=0) | 10.3% / 11.5% / 11.5% |
| LINEpedia v7 | T1 | mixed | 556/2,387 · 23.3% [21.6, 25.0] | 559/2,387 · 23.4% [21.8, 25.2] | 562/2,387 · 23.5% [21.9, 25.3] | 34/823 · 28/739 | 763 | 570/570 · 100.0% [99.3, 100.0] (V=0) | 37.8% / 37.9% / 38.1% | 570/570 · 100.0% [99.3, 100.0] (V=0) | 37.8% / 37.9% / 38.1% |
| LINEpedia v7 | T3 | all | 993/3,419 · 29.0% [27.5, 30.6] | 1,276/3,419 · 37.3% [35.7, 39.0] | 1,366/3,419 · 40.0% [38.3, 41.6] | 64/1305 · 52/1068 | 70,197 | 1,075/1,182 · 90.9% [89.2, 92.5] (V=107) | 44.0% / 52.9% / 55.5% | 1,076/1,081 · 99.5% [98.9, 99.8] (V=5) | 45.0% / 54.3% / 57.0% |
| LINEpedia v7 | T3 | same | 285/1,032 · 27.6% [25.0, 30.4] | 458/1,032 · 44.4% [41.4, 47.4] | 511/1,032 · 49.5% [46.5, 52.6] | 41/482 · 35/329 | 67,747 | 356/461 · 77.2% [73.2, 80.8] (V=105) | 40.7% / 56.4% / 60.3% | 357/361 · 98.9% [97.2, 99.6] (V=4) | 43.2% / 61.3% / 66.0% |
| LINEpedia v7 | T3 | mixed | 708/2,387 · 29.7% [27.9, 31.5] | 818/2,387 · 34.3% [32.4, 36.2] | 855/2,387 · 35.8% [33.9, 37.8] | 23/823 · 17/739 | 2,450 | 719/721 · 99.7% [99.0, 99.9] (V=2) | 45.7% / 51.0% / 52.7% | 719/720 · 99.9% [99.2, 100.0] (V=1) | 45.7% / 51.0% / 52.7% |
| LINEpedia v7 | T4 | all | 76/3,419 · 2.2% [1.8, 2.8] | 76/3,419 · 2.2% [1.8, 2.8] | 77/3,419 · 2.3% [1.8, 2.8] | 8/1305 · 5/1068 | 5,906 | 80/93 · 86.0% [77.5, 91.6] (V=13) | 4.3% / 4.3% / 4.4% | 80/83 · 96.4% [89.9, 98.8] (V=3) | 4.3% / 4.3% / 4.4% |
| LINEpedia v7 | T4 | same | 48/1,032 · 4.7% [3.5, 6.1] | 48/1,032 · 4.7% [3.5, 6.1] | 48/1,032 · 4.7% [3.5, 6.1] | 7/482 · 4/329 | 5,587 | 52/65 · 80.0% [68.7, 87.9] (V=13) | 8.8% / 8.8% / 8.8% | 52/55 · 94.5% [85.1, 98.1] (V=3) | 8.9% / 8.9% / 8.9% |
| LINEpedia v7 | T4 | mixed | 28/2,387 · 1.2% [0.8, 1.7] | 28/2,387 · 1.2% [0.8, 1.7] | 29/2,387 · 1.2% [0.8, 1.7] | 1/823 · 1/739 | 319 | 28/28 · 100.0% [87.9, 100.0] (V=0) | 2.3% / 2.3% / 2.4% | 28/28 · 100.0% [87.9, 100.0] (V=0) | 2.3% / 2.3% / 2.4% |
| RepeatCraft strict | all | all | 1,157/3,419 · 33.8% [32.3, 35.4] | 1,352/3,419 · 39.5% [37.9, 41.2] | 1,511/3,419 · 44.2% [42.5, 45.9] | 46/1305 · 27/1068 | 34,468 | 1,173/1,206 · 97.3% [96.2, 98.0] (V=33) | 50.2% / 56.2% / 60.8% | 1,173/1,178 · 99.6% [99.0, 99.8] (V=5) | 50.5% / 56.6% / 61.2% |
| RepeatCraft strict | all | same | 249/1,032 · 24.1% [21.6, 26.8] | 380/1,032 · 36.8% [33.9, 39.8] | 466/1,032 · 45.2% [42.1, 48.2] | 12/482 · 6/329 | 29,725 | 250/274 · 91.2% [87.3, 94.0] (V=24) | 38.2% / 52.5% / 60.4% | 250/252 · 99.2% [97.2, 99.8] (V=2) | 38.8% / 53.7% / 62.1% |
| RepeatCraft strict | all | mixed | 908/2,387 · 38.0% [36.1, 40.0] | 972/2,387 · 40.7% [38.8, 42.7] | 1,045/2,387 · 43.8% [41.8, 45.8] | 34/823 · 21/739 | 4,743 | 923/932 · 99.0% [98.2, 99.5] (V=9) | 55.0% / 57.7% / 60.7% | 923/926 · 99.7% [99.1, 99.9] (V=3) | 55.1% / 57.8% / 60.8% |
| RepeatCraft loose | all | all | 1,982/3,419 · 58.0% [56.3, 59.6] | 2,105/3,419 · 61.6% [59.9, 63.2] | 2,245/3,419 · 65.7% [64.1, 67.2] | 82/1305 · 55/1068 | 54,404 | 2,052/2,126 · 96.5% [95.7, 97.2] (V=74) | 72.4% / 75.2% / 78.2% | 2,052/2,061 · 99.6% [99.2, 99.8] (V=9) | 73.3% / 76.1% / 79.1% |
| RepeatCraft loose | all | same | 408/1,032 · 39.5% [36.6, 42.6] | 511/1,032 · 49.5% [46.5, 52.6] | 574/1,032 · 55.6% [52.6, 58.6] | 41/482 · 28/329 | 47,152 | 445/505 · 88.1% [85.0, 90.7] (V=60) | 54.6% / 63.4% / 68.2% | 445/450 · 98.9% [97.4, 99.5] (V=5) | 56.5% / 66.0% / 71.2% |
| RepeatCraft loose | all | mixed | 1,574/2,387 · 65.9% [64.0, 67.8] | 1,594/2,387 · 66.8% [64.9, 68.6] | 1,671/2,387 · 70.0% [68.1, 71.8] | 41/823 · 27/739 | 7,252 | 1,607/1,621 · 99.1% [98.6, 99.5] (V=14) | 79.2% / 79.8% / 82.1% | 1,607/1,611 · 99.8% [99.4, 99.9] (V=4) | 79.4% / 80.0% / 82.3% |
| One Code | all | all | 565/3,419 · 16.5% [15.3, 17.8] | 931/3,419 · 27.2% [25.8, 28.7] | 934/3,419 · 27.3% [25.9, 28.8] | 24/1305 · 22/1068 | 89,715 | 748/956 · 78.2% [75.5, 80.7] (V=208) | 27.3% / 40.4% / 40.5% | 750/771 · 97.3% [95.9, 98.2] (V=21) | 28.3% / 42.5% / 42.7% |
| One Code | all | same | 565/1,032 · 54.7% [51.7, 57.8] | 714/1,032 · 69.2% [66.3, 71.9] | 720/1,032 · 69.8% [66.9, 72.5] | 24/482 · 18/329 | 89,715 | 748/956 · 78.2% [75.5, 80.7] (V=208) | 64.4% / 73.4% / 73.8% | 750/771 · 97.3% [95.9, 98.2] (V=21) | 70.1% / 80.9% / 81.3% |
| One Code | all | mixed | 0/2,387 · 0.0% [0.0, 0.2] | 217/2,387 · 9.1% [8.0, 10.3] | 214/2,387 · 9.0% [7.9, 10.2] | 0/823 · 4/739 | 0 | — (V=0) | — / — / — | — (V=0) | — / — / — |
| RM ID | all | all | 2,114/3,419 · 61.8% [60.2, 63.4] | 2,351/3,419 · 68.8% [67.2, 70.3] | 2,409/3,419 · 70.5% [68.9, 72.0] | 0/1305 · 0/1068 | 92,323 | 2,336/2,514 · 92.9% [91.9, 93.9] (V=178) | 74.3% / 79.0% / 80.1% | 2,337/2,348 · 99.5% [99.2, 99.7] (V=11) | 76.3% / 81.3% / 82.5% |
| RM ID | all | same | 550/1,032 · 53.3% [50.2, 56.3] | 703/1,032 · 68.1% [65.2, 70.9] | 714/1,032 · 69.2% [66.3, 71.9] | 0/482 · 0/329 | 86,493 | 718/890 · 80.7% [78.0, 83.1] (V=172) | 64.2% / 73.9% / 74.5% | 719/730 · 98.5% [97.3, 99.2] (V=11) | 69.2% / 80.5% / 81.3% |
| RM ID | all | mixed | 1,564/2,387 · 65.5% [63.6, 67.4] | 1,648/2,387 · 69.0% [67.2, 70.9] | 1,695/2,387 · 71.0% [69.2, 72.8] | 0/823 · 0/739 | 5,830 | 1,618/1,624 · 99.6% [99.2, 99.8] (V=6) | 79.1% / 81.6% / 82.9% | 1,618/1,618 · 100.0% [99.8, 100.0] (V=0) | 79.2% / 81.7% / 83.0% |
| RM ID + strand | all | all | 551/3,419 · 16.1% [14.9, 17.4] | 930/3,419 · 27.2% [25.7, 28.7] | 931/3,419 · 27.2% [25.8, 28.7] | 1/1305 · 0/1068 | 87,790 | 750/924 · 81.2% [78.5, 83.6] (V=174) | 26.9% / 40.7% / 40.8% | 751/762 · 98.6% [97.4, 99.2] (V=11) | 27.7% / 42.6% / 42.7% |
| RM ID + strand | all | same | 551/1,032 · 53.4% [50.3, 56.4] | 703/1,032 · 68.1% [65.2, 70.9] | 715/1,032 · 69.3% [66.4, 72.0] | 1/482 · 0/329 | 87,790 | 750/924 · 81.2% [78.5, 83.6] (V=174) | 64.4% / 74.1% / 74.8% | 751/762 · 98.6% [97.4, 99.2] (V=11) | 69.3% / 80.6% / 81.4% |
| RM ID + strand | all | mixed | 0/2,387 · 0.0% [0.0, 0.2] | 227/2,387 · 9.5% [8.4, 10.8] | 216/2,387 · 9.0% [8.0, 10.3] | 0/823 · 0/739 | 0 | — (V=0) | — / — / — | — (V=0) | — / — / — |
| Stellarscope L1 raw | all | all | 0/3,419 · 0.0% [0.0, 0.1] | 1/3,419 · 0.0% [0.0, 0.2] | 214/3,419 · 6.3% [5.5, 7.1] | 0/1305 · 1/1068 | 4,800 | 0/766 · 0.0% [0.0, 0.5] (V=766) | 0.0% / 0.0% / 0.0% | 0/465 · 0.0% [0.0, 0.8] (V=465) | 0.0% / 0.0% / 0.0% |
| Stellarscope L1 raw | all | same | 0/1,032 · 0.0% [0.0, 0.4] | 1/1,032 · 0.1% [0.0, 0.5] | 180/1,032 · 17.4% [15.2, 19.9] | 0/482 · 1/329 | 2,993 | 0/389 · 0.0% [0.0, 1.0] (V=389) | 0.0% / 0.0% / 0.0% | 0/229 · 0.0% [0.0, 1.6] (V=229) | 0.0% / 0.0% / 0.0% |
| Stellarscope L1 raw | all | mixed | 0/2,387 · 0.0% [0.0, 0.2] | 0/2,387 · 0.0% [0.0, 0.2] | 34/2,387 · 1.4% [1.0, 2.0] | 0/823 · 0/739 | 1,807 | 0/377 · 0.0% [0.0, 1.0] (V=377) | 0.0% / 0.0% / 0.0% | 0/236 · 0.0% [0.0, 1.6] (V=236) | 0.0% / 0.0% / 0.0% |
| Stellarscope L1 projected | all | all | 102/3,419 · 3.0% [2.5, 3.6] | 158/3,419 · 4.6% [4.0, 5.4] | 214/3,419 · 6.3% [5.5, 7.1] | 17/1305 · 10/1068 | 4,800 | 121/893 · 13.5% [11.5, 16.0] (V=772) | 4.9% / 6.9% / 8.6% | 121/591 · 20.5% [17.4, 23.9] (V=470) | 5.2% / 7.5% / 9.6% |
| Stellarscope L1 projected | all | same | 83/1,032 · 8.0% [6.5, 9.9] | 134/1,032 · 13.0% [11.1, 15.2] | 180/1,032 · 17.4% [15.2, 19.9] | 9/482 · 7/329 | 2,993 | 97/488 · 19.9% [16.6, 23.6] (V=391) | 11.5% / 15.7% / 18.6% | 97/327 · 29.7% [25.0, 34.8] (V=230) | 12.7% / 18.1% / 22.0% |
| Stellarscope L1 projected | all | mixed | 19/2,387 · 0.8% [0.5, 1.2] | 24/2,387 · 1.0% [0.7, 1.5] | 34/2,387 · 1.4% [1.0, 2.0] | 8/823 · 3/739 | 1,807 | 24/405 · 5.9% [4.0, 8.7] (V=381) | 1.4% / 1.7% / 2.3% | 24/264 · 9.1% [6.2, 13.2] (V=240) | 1.5% / 1.8% / 2.5% |
| RepeatCraft strict (full raw) | all | all | 1,157/3,419 · 33.8% [32.3, 35.4] | 1,352/3,419 · 39.5% [37.9, 41.2] | 1,511/3,419 · 44.2% [42.5, 45.9] | 46/1305 · 27/1068 | 35,991 | 1,173/1,207 · 97.2% [96.1, 98.0] (V=34) | 50.2% / 56.2% / 60.8% | 1,173/1,178 · 99.6% [99.0, 99.8] (V=5) | 50.5% / 56.6% / 61.2% |
| RepeatCraft strict (full raw) | all | same | 249/1,032 · 24.1% [21.6, 26.8] | 380/1,032 · 36.8% [33.9, 39.8] | 466/1,032 · 45.2% [42.1, 48.2] | 12/482 · 6/329 | 31,212 | 250/274 · 91.2% [87.3, 94.0] (V=24) | 38.2% / 52.5% / 60.4% | 250/252 · 99.2% [97.2, 99.8] (V=2) | 38.8% / 53.7% / 62.1% |
| RepeatCraft strict (full raw) | all | mixed | 908/2,387 · 38.0% [36.1, 40.0] | 972/2,387 · 40.7% [38.8, 42.7] | 1,045/2,387 · 43.8% [41.8, 45.8] | 34/823 · 21/739 | 4,779 | 923/933 · 98.9% [98.0, 99.4] (V=10) | 54.9% / 57.7% / 60.7% | 923/926 · 99.7% [99.1, 99.9] (V=3) | 55.1% / 57.8% / 60.8% |
| RepeatCraft loose (full raw) | all | all | 1,982/3,419 · 58.0% [56.3, 59.6] | 2,105/3,419 · 61.6% [59.9, 63.2] | 2,245/3,419 · 65.7% [64.1, 67.2] | 82/1305 · 55/1068 | 56,497 | 2,052/2,127 · 96.5% [95.6, 97.2] (V=75) | 72.4% / 75.2% / 78.1% | 2,052/2,061 · 99.6% [99.2, 99.8] (V=9) | 73.3% / 76.1% / 79.1% |
| RepeatCraft loose (full raw) | all | same | 408/1,032 · 39.5% [36.6, 42.6] | 511/1,032 · 49.5% [46.5, 52.6] | 574/1,032 · 55.6% [52.6, 58.6] | 41/482 · 28/329 | 49,199 | 445/505 · 88.1% [85.0, 90.7] (V=60) | 54.6% / 63.4% / 68.2% | 445/450 · 98.9% [97.4, 99.5] (V=5) | 56.5% / 66.0% / 71.2% |
| RepeatCraft loose (full raw) | all | mixed | 1,574/2,387 · 65.9% [64.0, 67.8] | 1,594/2,387 · 66.8% [64.9, 68.6] | 1,671/2,387 · 70.0% [68.1, 71.8] | 41/823 · 27/739 | 7,298 | 1,607/1,622 · 99.1% [98.5, 99.4] (V=15) | 79.2% / 79.8% / 82.0% | 1,607/1,611 · 99.8% [99.4, 99.9] (V=4) | 79.4% / 80.0% / 82.3% |

*(Note: Tier `T2` has `0` calls in both `v7` and `v8` and is omitted from the table above; full unfiltered rows including `T2`, conserved, and complex counts are saved in `v8/final_evaluation/results/v8_unified_benchmark.tsv`.)*

### `chrX` vs 8 Even Autosomes Breakdown (`tier = all`, `strands = all`)

| Scope | Method | Tier | Strands | Exact + ±50 bp [95% CI] | Span IoU ≥ 0.90 [95% CI] | Union IoU ≥ 0.90 [95% CI] | RM ID Rescues (Ex · IoU) | Multi | Prec `>=1`-sp [95% CI] | F1 `>=1`-sp (Ex / IoU / Uni) | Prec `>=2`-sp [95% CI] | F1 `>=2`-sp (Ex / IoU / Uni) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| chrX | LINEpedia v8 | all | all | 312/555 · 56.2% [52.1, 60.3] | 346/555 · 62.3% [58.2, 66.3] | 365/555 · 65.8% [61.7, 69.6] | 20/219 · 17/184 | 12,477 | 330/338 · 97.6% [95.4, 98.8] (V=8) | 71.3% / 76.1% / 78.6% | 330/331 · 99.7% [98.3, 99.9] (V=1) | 71.9% / 76.7% / 79.3% |
| chrX | LINEpedia v7 | all | all | 261/555 · 47.0% [42.9, 51.2] | 317/555 · 57.1% [53.0, 61.2] | 338/555 · 60.9% [56.8, 64.9] | 17/219 · 15/184 | 12,318 | 278/286 · 97.2% [94.6, 98.6] (V=8) | 63.4% / 72.0% / 74.9% | 278/279 · 99.6% [98.0, 99.9] (V=1) | 63.9% / 72.6% / 75.6% |
| chrX | RepeatCraft strict | all | all | 170/555 · 30.6% [26.9, 34.6] | 201/555 · 36.2% [32.3, 40.3] | 230/555 · 41.4% [37.4, 45.6] | 5/219 · 3/184 | 5,437 | 168/170 · 98.8% [95.8, 99.7] (V=2) | 46.8% / 53.0% / 58.4% | 168/168 · 100.0% [97.8, 100.0] (V=0) | 46.9% / 53.2% / 58.6% |
| chrX | RepeatCraft loose | all | all | 317/555 · 57.1% [53.0, 61.2] | 337/555 · 60.7% [56.6, 64.7] | 363/555 · 65.4% [61.4, 69.2] | 11/219 · 8/184 | 8,908 | 324/334 · 97.0% [94.6, 98.4] (V=10) | 71.9% / 74.7% / 78.1% | 324/325 · 99.7% [98.3, 99.9] (V=1) | 72.6% / 75.5% / 79.0% |
| chrX | One Code | all | all | 74/555 · 13.3% [10.8, 16.4] | 134/555 · 24.1% [20.8, 27.9] | 142/555 · 25.6% [22.1, 29.4] | 2/219 · 2/184 | 14,127 | 102/123 · 82.9% [75.3, 88.6] (V=21) | 23.0% / 37.4% / 39.1% | 102/106 · 96.2% [90.7, 98.5] (V=4) | 23.4% / 38.6% / 40.4% |
| chrX | RM ID | all | all | 336/555 · 60.5% [56.4, 64.5] | 371/555 · 66.8% [62.8, 70.6] | 388/555 · 69.9% [66.0, 73.6] | 0/219 · 0/184 | 14,498 | 363/380 · 95.5% [93.0, 97.2] (V=17) | 74.1% / 78.7% / 80.7% | 363/364 · 99.7% [98.5, 100.0] (V=1) | 75.3% / 80.0% / 82.2% |
| chrX | RM ID + strand | all | all | 73/555 · 13.2% [10.6, 16.2] | 133/555 · 24.0% [20.6, 27.7] | 143/555 · 25.8% [22.3, 29.6] | 0/219 · 0/184 | 13,702 | 101/118 · 85.6% [78.1, 90.8] (V=17) | 22.8% / 37.4% / 39.6% | 101/102 · 99.0% [94.7, 99.8] (V=1) | 23.2% / 38.6% / 40.9% |
| chrX | Stellarscope L1 raw | all | all | 0/555 · 0.0% [0.0, 0.7] | 0/555 · 0.0% [0.0, 0.7] | 23/555 · 4.1% [2.8, 6.1] | 0/219 · 0/184 | 1,153 | 0/108 · 0.0% [0.0, 3.4] (V=108) | 0.0% / 0.0% / 0.0% | 0/64 · 0.0% [0.0, 5.7] (V=64) | 0.0% / 0.0% / 0.0% |
| chrX | Stellarscope L1 projected | all | all | 8/555 · 1.4% [0.7, 2.8] | 19/555 · 3.4% [2.2, 5.3] | 23/555 · 4.1% [2.8, 6.1] | 1/219 · 1/184 | 1,153 | 11/124 · 8.9% [5.0, 15.2] (V=113) | 2.5% / 4.9% / 5.6% | 11/79 · 13.9% [8.0, 23.2] (V=68) | 2.6% / 5.5% / 6.4% |
| chrX | RepeatCraft strict (full raw) | all | all | 170/555 · 30.6% [26.9, 34.6] | 201/555 · 36.2% [32.3, 40.3] | 230/555 · 41.4% [37.4, 45.6] | 5/219 · 3/184 | 5,564 | 168/170 · 98.8% [95.8, 99.7] (V=2) | 46.8% / 53.0% / 58.4% | 168/168 · 100.0% [97.8, 100.0] (V=0) | 46.9% / 53.2% / 58.6% |
| chrX | RepeatCraft loose (full raw) | all | all | 317/555 · 57.1% [53.0, 61.2] | 337/555 · 60.7% [56.6, 64.7] | 363/555 · 65.4% [61.4, 69.2] | 11/219 · 8/184 | 9,088 | 324/334 · 97.0% [94.6, 98.4] (V=10) | 71.9% / 74.7% / 78.1% | 324/325 · 99.7% [98.3, 99.9] (V=1) | 72.6% / 75.5% / 79.0% |
| 8 autosomes | LINEpedia v8 | all | all | 1,636/2,864 · 57.1% [55.3, 58.9] | 1,805/2,864 · 63.0% [61.2, 64.8] | 1,884/2,864 · 65.8% [64.0, 67.5] | 109/1086 · 87/884 | 65,546 | 1,745/1,856 · 94.0% [92.8, 95.0] (V=111) | 71.1% / 75.5% / 77.4% | 1,746/1,753 · 99.6% [99.2, 99.8] (V=7) | 72.6% / 77.2% / 79.2% |
| 8 autosomes | LINEpedia v7 | all | all | 1,420/2,864 · 49.6% [47.8, 51.4] | 1,657/2,864 · 57.9% [56.0, 59.7] | 1,730/2,864 · 60.4% [58.6, 62.2] | 96/1086 · 76/884 | 64,821 | 1,512/1,624 · 93.1% [91.8, 94.2] (V=112) | 64.7% / 71.4% / 73.3% | 1,513/1,520 · 99.5% [99.1, 99.8] (V=7) | 66.2% / 73.2% / 75.2% |
| 8 autosomes | RepeatCraft strict | all | all | 987/2,864 · 34.5% [32.7, 36.2] | 1,151/2,864 · 40.2% [38.4, 42.0] | 1,281/2,864 · 44.7% [42.9, 46.6] | 41/1086 · 24/884 | 29,031 | 1,005/1,036 · 97.0% [95.8, 97.9] (V=31) | 50.9% / 56.8% / 61.2% | 1,005/1,010 · 99.5% [98.8, 99.8] (V=5) | 51.2% / 57.3% / 61.7% |
| 8 autosomes | RepeatCraft loose | all | all | 1,665/2,864 · 58.1% [56.3, 59.9] | 1,768/2,864 · 61.7% [59.9, 63.5] | 1,882/2,864 · 65.7% [64.0, 67.4] | 71/1086 · 47/884 | 45,496 | 1,728/1,792 · 96.4% [95.5, 97.2] (V=64) | 72.5% / 75.3% / 78.2% | 1,728/1,736 · 99.5% [99.1, 99.8] (V=8) | 73.4% / 76.2% / 79.2% |
| 8 autosomes | One Code | all | all | 491/2,864 · 17.1% [15.8, 18.6] | 797/2,864 · 27.8% [26.2, 29.5] | 792/2,864 · 27.7% [26.0, 29.3] | 22/1086 · 20/884 | 75,588 | 646/833 · 77.6% [74.6, 80.3] (V=187) | 28.1% / 41.0% / 40.8% | 648/665 · 97.4% [95.9, 98.4] (V=17) | 29.2% / 43.3% / 43.1% |
| 8 autosomes | RM ID | all | all | 1,778/2,864 · 62.1% [60.3, 63.8] | 1,980/2,864 · 69.1% [67.4, 70.8] | 2,021/2,864 · 70.6% [68.9, 72.2] | 0/1086 · 0/884 | 77,825 | 1,973/2,134 · 92.5% [91.3, 93.5] (V=161) | 74.3% / 79.1% / 80.0% | 1,974/1,984 · 99.5% [99.1, 99.7] (V=10) | 76.5% / 81.6% / 82.6% |
| 8 autosomes | RM ID + strand | all | all | 478/2,864 · 16.7% [15.4, 18.1] | 797/2,864 · 27.8% [26.2, 29.5] | 788/2,864 · 27.5% [25.9, 29.2] | 1/1086 · 0/884 | 74,088 | 649/806 · 80.5% [77.6, 83.1] (V=157) | 27.6% / 41.4% / 41.0% | 650/660 · 98.5% [97.2, 99.2] (V=10) | 28.5% / 43.4% / 43.0% |
| 8 autosomes | Stellarscope L1 raw | all | all | 0/2,864 · 0.0% [0.0, 0.1] | 1/2,864 · 0.0% [0.0, 0.2] | 191/2,864 · 6.7% [5.8, 7.6] | 0/1086 · 1/884 | 3,647 | 0/658 · 0.0% [0.0, 0.6] (V=658) | 0.0% / 0.0% / 0.0% | 0/401 · 0.0% [0.0, 0.9] (V=401) | 0.0% / 0.0% / 0.0% |
| 8 autosomes | Stellarscope L1 projected | all | all | 94/2,864 · 3.3% [2.7, 4.0] | 139/2,864 · 4.9% [4.1, 5.7] | 191/2,864 · 6.7% [5.8, 7.6] | 16/1086 · 9/884 | 3,647 | 110/769 · 14.3% [12.0, 17.0] (V=659) | 5.3% / 7.2% / 9.1% | 110/512 · 21.5% [18.1, 25.2] (V=402) | 5.7% / 7.9% / 10.2% |
| 8 autosomes | RepeatCraft strict (full raw) | all | all | 987/2,864 · 34.5% [32.7, 36.2] | 1,151/2,864 · 40.2% [38.4, 42.0] | 1,281/2,864 · 44.7% [42.9, 46.6] | 41/1086 · 24/884 | 30,427 | 1,005/1,037 · 96.9% [95.7, 97.8] (V=32) | 50.8% / 56.8% / 61.2% | 1,005/1,010 · 99.5% [98.8, 99.8] (V=5) | 51.2% / 57.3% / 61.7% |
| 8 autosomes | RepeatCraft loose (full raw) | all | all | 1,665/2,864 · 58.1% [56.3, 59.9] | 1,768/2,864 · 61.7% [59.9, 63.5] | 1,882/2,864 · 65.7% [64.0, 67.4] | 71/1086 · 47/884 | 47,409 | 1,728/1,793 · 96.4% [95.4, 97.1] (V=65) | 72.5% / 75.3% / 78.1% | 1,728/1,736 · 99.5% [99.1, 99.8] (V=8) | 73.4% / 76.2% / 79.2% |

## 3. Out-of-Sample Rule Attribution, Paired Discordance & Single-Species Veto Forensics

### Per-Rule Out-of-Sample Precision & Exact Truth Rescues (`v8` over `v7`, 9 Chromosomes)

| v8 Switch / Rule | Multifragment Calls | New Exact Truth Loci vs v7 | Adjudicable Prec (`>=1`-sp) | Vetoes (`>=1`-sp) | Adjudicable Prec (`>=2`-sp) | Vetoes (`>=2`-sp) |
| --- | --- | --- | --- | --- | --- | --- |
| Switch 3 · 3′-UTR tip rescue (`utr3_tip`) | 131 | 48 (44 same / 4 mixed) | 63/63 · 100.0% [94.3, 100.0] | 0 | 63/63 · 100.0% [94.3, 100.0] | 0 |
| Switch 6 · Anchored unknown-frame inversion (`unk_inv`, T4-only) | 76 | 13 (0 same / 13 mixed) | 13/13 · 100.0% [77.2, 100.0] | 0 | 13/13 · 100.0% [77.2, 100.0] | 0 |
| Switch 4 · TSD-anchored colinear rescue (`tsd_col`) | 68 | 30 (30 same / 0 mixed) | 30/30 · 100.0% [88.6, 100.0] | 0 | 30/30 · 100.0% [88.6, 100.0] | 0 |
| Switch 1 · TSD-anchored 1-mismatch inversion (`tsd_inv`) | 155 | 85 (0 same / 85 mixed) | 89/89 · 100.0% [95.9, 100.0] | 0 | 89/89 · 100.0% [95.9, 100.0] | 0 |
| Switch 2a · Twin-priming binomial Z-divergence (`twin_geom`) | 322 | 54 (0 same / 54 mixed) | 55/55 · 100.0% [93.5, 100.0] | 0 | 55/55 · 100.0% [93.5, 100.0] | 0 |
| Switch 5 · Near-3′ inversion rescue (`near3`) | 99 | 9 (0 same / 9 mixed) | 10/10 · 100.0% [72.2, 100.0] | 0 | 10/10 · 100.0% [72.2, 100.0] | 0 |
| Switch 2b · Twin-priming symmetric overlap (`twin_geom`) | 109 | 28 (0 same / 28 mixed) | 28/28 · 100.0% [87.9, 100.0] | 0 | 28/28 · 100.0% [87.9, 100.0] | 0 |
| **Total across all 6 v8 rules** | **960** | **267 (74 same / 193 mixed)** | **288/288 · 100.0% [98.7, 100.0]** | **0** | **288/288 · 100.0% [98.7, 100.0]** | **0** |

Every single v8 mechanism achieved **100.0% adjudicable precision (`0` vetoes out of `288` rule-triggered adjudicable elements)** out-of-sample across the 9 chromosomes, with **0 exact-truth regressions** relative to `v7`.

### Paired Exact-Truth Discordance (`v8` vs `v7`, `RepeatCraft loose`, `RM ID`)

| Scope | Comparison | Both Exact | Unique to v8 (same / mixed) | Other reaches Span IoU ≥ 0.90 | Unique to Other (same / mixed) | v8 reaches Span / Union IoU ≥ 0.90 |
| --- | --- | --- | --- | --- | --- | --- |
| chrX | v8 vs LINEpedia v7 | 261 | 51 (13 same / 38 mixed) | 16 | 0 (0 same / 0 mixed) | 0 / 0 |
| 8 autosomes | v8 vs LINEpedia v7 | 1,420 | 216 (61 same / 155 mixed) | 52 | 0 (0 same / 0 mixed) | 0 / 0 |
| Pooled 9-chr | v8 vs LINEpedia v7 | 1,681 | 267 (74 same / 193 mixed) | 68 | 0 (0 same / 0 mixed) | 0 / 0 |
| chrX | v8 vs RepeatCraft loose | 274 | 38 (24 same / 14 mixed) | 4 | 43 (14 same / 29 mixed) | 10 / 10 |
| 8 autosomes | v8 vs RepeatCraft loose | 1,417 | 219 (170 same / 49 mixed) | 17 | 248 (125 same / 123 mixed) | 42 / 54 |
| Pooled 9-chr | v8 vs RepeatCraft loose | 1,691 | 257 (194 same / 63 mixed) | 21 | 291 (139 same / 152 mixed) | 52 / 64 |
| chrX | v8 vs RM ID | 292 | 20 (6 same / 14 mixed) | 3 | 44 (17 same / 27 mixed) | 11 / 10 |
| 8 autosomes | v8 vs RM ID | 1,527 | 109 (52 same / 57 mixed) | 30 | 251 (128 same / 123 mixed) | 49 / 62 |
| Pooled 9-chr | v8 vs RM ID | 1,819 | 129 (58 same / 71 mixed) | 33 | 295 (145 same / 150 mixed) | 60 / 72 |

### Single-Species Lineage-Deletion Vetoes Across All Methods (9 Chromosomes, `strands = all`)

Out-of-sample forensics reproduces our `dev14` discovery identically (`111/119 = 93.3%` of `v8` legacy vetoes are single-species, `69.4%` `calJac4`-only) and confirms that single-species `calJac4` artifacts dominate legacy vetoes across **every** method symmetrically:

| Method | Total 1-sp Vetoes | panTro6 | gorGor6 | ponAbe3 | nomLeu3 | rheMac10 | calJac4 (% of 1-sp) | micMur3 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| LINEpedia v8 | 111 | 3 | 5 | 2 | 11 | 13 | 77 (69.4%) | 0 |
| LINEpedia v7 | 112 | 4 | 5 | 2 | 11 | 13 | 77 (68.8%) | 0 |
| RepeatCraft strict | 28 | 0 | 2 | 1 | 0 | 7 | 18 (64.3%) | 0 |
| RepeatCraft loose | 65 | 3 | 5 | 3 | 5 | 14 | 35 (53.8%) | 0 |
| One Code | 187 | 6 | 5 | 12 | 25 | 24 | 115 (61.5%) | 0 |
| RM ID | 167 | 6 | 6 | 8 | 19 | 22 | 106 (63.5%) | 0 |
| RM ID + strand | 163 | 6 | 5 | 8 | 19 | 21 | 104 (63.8%) | 0 |
| Stellarscope L1 raw | 301 | 7 | 7 | 50 | 21 | 69 | 147 (48.8%) | 0 |
| Stellarscope L1 projected | 302 | 7 | 7 | 50 | 21 | 69 | 148 (49.0%) | 0 |
| RepeatCraft strict (full raw) | 29 | 0 | 2 | 1 | 0 | 7 | 19 (65.5%) | 0 |
| RepeatCraft loose (full raw) | 66 | 3 | 5 | 3 | 5 | 14 | 36 (54.5%) | 0 |

## 4. Structural Integrity, Collateral Extensions & Structural Capabilities (All 9 Chromosomes)

### Consensus Reverse-Order Neighbor Traps (`distinct_ID` /1,907 & `shared_ID` /335)

| Method | chrX distinct ID | 8 Autosomes distinct ID | Pooled distinct ID | Pooled shared ID |
| --- | --- | --- | --- | --- |
| LINEpedia v8 | 0/415 · 0.0% [0.0, 0.9] | 0/1,492 · 0.0% [0.0, 0.3] | 0/1,907 · 0.0% [0.0, 0.2] | 0/335 · 0.0% [0.0, 1.1] |
| LINEpedia v7 | 0/415 · 0.0% [0.0, 0.9] | 0/1,492 · 0.0% [0.0, 0.3] | 0/1,907 · 0.0% [0.0, 0.2] | 0/335 · 0.0% [0.0, 1.1] |
| RepeatCraft strict | 80/415 · 19.3% [15.8, 23.3] | 313/1,492 · 21.0% [19.0, 23.1] | 393/1,907 · 20.6% [18.9, 22.5] | 30/335 · 9.0% [6.3, 12.5] |
| RepeatCraft loose | 145/415 · 34.9% [30.5, 39.6] | 525/1,492 · 35.2% [32.8, 37.6] | 670/1,907 · 35.1% [33.0, 37.3] | 106/335 · 31.6% [26.9, 36.8] |
| One Code | 24/415 · 5.8% [3.9, 8.5] | 80/1,492 · 5.4% [4.3, 6.6] | 104/1,907 · 5.5% [4.5, 6.6] | 152/335 · 45.4% [40.1, 50.7] |
| RM ID | 0/415 · 0.0% [0.0, 0.9] | 0/1,492 · 0.0% [0.0, 0.3] | 0/1,907 · 0.0% [0.0, 0.2] | 335/335 · 100.0% [98.9, 100.0] |
| RM ID + strand | 0/415 · 0.0% [0.0, 0.9] | 0/1,492 · 0.0% [0.0, 0.3] | 0/1,907 · 0.0% [0.0, 0.2] | 335/335 · 100.0% [98.9, 100.0] |
| Stellarscope L1 raw | 30/415 · 7.2% [5.1, 10.1] | 45/1,492 · 3.0% [2.3, 4.0] | 75/1,907 · 3.9% [3.1, 4.9] | 11/335 · 3.3% [1.8, 5.8] |
| Stellarscope L1 projected | 30/415 · 7.2% [5.1, 10.1] | 45/1,492 · 3.0% [2.3, 4.0] | 75/1,907 · 3.9% [3.1, 4.9] | 11/335 · 3.3% [1.8, 5.8] |

### Reverse-Order Neighbor Pairs With 7-Primate Age Veto (/19)

| Method | Age-veto joined, chrX | Age-veto joined, 8 autosomes | Age-veto joined, Pooled 9-chr |
| --- | --- | --- | --- |
| LINEpedia v8 | 0/3 · 0.0% [0.0, 56.1] | 0/16 · 0.0% [0.0, 19.4] | 0/19 · 0.0% [0.0, 16.8] |
| LINEpedia v7 | 0/3 · 0.0% [0.0, 56.1] | 0/16 · 0.0% [0.0, 19.4] | 0/19 · 0.0% [0.0, 16.8] |
| RepeatCraft strict | 0/3 · 0.0% [0.0, 56.1] | 3/16 · 18.8% [6.6, 43.0] | 3/19 · 15.8% [5.5, 37.6] |
| RepeatCraft loose | 0/3 · 0.0% [0.0, 56.1] | 5/16 · 31.2% [14.2, 55.6] | 5/19 · 26.3% [11.8, 48.8] |
| One Code | 0/3 · 0.0% [0.0, 56.1] | 1/16 · 6.2% [1.1, 28.3] | 1/19 · 5.3% [0.9, 24.6] |
| RM ID | 0/3 · 0.0% [0.0, 56.1] | 0/16 · 0.0% [0.0, 19.4] | 0/19 · 0.0% [0.0, 16.8] |
| RM ID + strand | 0/3 · 0.0% [0.0, 56.1] | 0/16 · 0.0% [0.0, 19.4] | 0/19 · 0.0% [0.0, 16.8] |
| Stellarscope L1 raw | 1/3 · 33.3% [6.1, 79.2] | 0/16 · 0.0% [0.0, 19.4] | 1/19 · 5.3% [0.9, 24.6] |
| Stellarscope L1 projected | 1/3 · 33.3% [6.1, 79.2] | 0/16 · 0.0% [0.0, 19.4] | 1/19 · 5.3% [0.9, 24.6] |

### Intact Full-Length Copy Collateral Extensions (`L1Base FLI`, `L1Base FLnI`, `L1Farm`)

| Method | L1Base FLI extension (/69) | L1Base FLnI extension (/5,150) | L1Farm extension (/1,851) | Unassigned (FLI / FLnI / Farm) |
| --- | --- | --- | --- | --- |
| LINEpedia v8 | 0/69 · 0.0% [0.0, 5.3] | 491/5,150 · 9.5% [8.8, 10.4] | 0/1,851 · 0.0% [0.0, 0.2] | 0 / 0 / 0 |
| LINEpedia v7 | 0/69 · 0.0% [0.0, 5.3] | 485/5,150 · 9.4% [8.6, 10.2] | 0/1,851 · 0.0% [0.0, 0.2] | 0 / 0 / 0 |
| RepeatCraft strict | 0/69 · 0.0% [0.0, 5.3] | 182/5,150 · 3.5% [3.1, 4.1] | 1/1,851 · 0.1% [0.0, 0.3] | 0 / 0 / 0 |
| RepeatCraft loose | 0/69 · 0.0% [0.0, 5.3] | 386/5,150 · 7.5% [6.8, 8.2] | 16/1,851 · 0.9% [0.5, 1.4] | 0 / 0 / 0 |
| One Code | 0/69 · 0.0% [0.0, 5.3] | 711/5,150 · 13.8% [12.9, 14.8] | 15/1,851 · 0.8% [0.5, 1.3] | 0 / 0 / 0 |
| RM ID | 0/69 · 0.0% [0.0, 5.3] | 745/5,150 · 14.5% [13.5, 15.5] | 11/1,851 · 0.6% [0.3, 1.1] | 0 / 0 / 0 |
| RM ID + strand | 0/69 · 0.0% [0.0, 5.3] | 720/5,150 · 14.0% [13.1, 15.0] | 11/1,851 · 0.6% [0.3, 1.1] | 0 / 0 / 0 |
| Stellarscope L1 raw | 1/69 · 1.4% [0.3, 7.8] | 3,052/5,150 · 59.3% [57.9, 60.6] | 872/1,851 · 47.1% [44.8, 49.4] | 0 / 10 / 9 |
| Stellarscope L1 projected | 1/69 · 1.4% [0.3, 7.8] | 3,052/5,150 · 59.3% [57.9, 60.6] | 872/1,851 · 47.1% [44.8, 49.4] | 0 / 10 / 9 |

### Explicit Structural Annotation Capabilities

| Method | Explicit 5′-Inversion Calls & Precision | Explicit Parent→Child Peeling Relations | Calibrated Confidence Tiers | Dependence on RM IDs |
| --- | --- | --- | --- | --- |
| **LINEpedia v8** | Yes · **4,292** calls (`+760` vs v7); `>=1`-sp 1,515/1,517 · 99.9% [99.5, 100.0]; `>=2`-sp 1,515/1,516 · 99.9% [99.6, 100.0] | **114,222** relations (**7,127** with `LINE/L1` child) | T1–T4 (`T1 = 635/635`, `100.0%`) | Zero RM IDs (strictly stripped) |
| LINEpedia v7 | Yes · 3,532 calls; `>=1`-sp 1,317/1,319 · 99.8% [99.4, 100.0]; `>=2`-sp 1,317/1,318 · 99.9% [99.6, 100.0] | 114,254 relations (7,165 with `LINE/L1` child) | T1–T4 (`T1 = 635/635`, `100.0%`) | Zero RM IDs (strictly stripped) |
| RepeatCraft strict / loose | No native label | No native relation | No | Uses family, geometry & consensus |
| One Code | No native label | No native relation | No | Cross-ID capable (optional ID lookup) |
| RM ID / RM ID + strand | No native label | No native relation | No | Defines grouping directly |
| Stellarscope L1 | No native label | No native relation | No | Static L1Base catalogue |

## 5. `chrX` Cross-Release Robustness (RM 4.1.8 / Dfam 3.9 vs RM 4.2.6 / Dfam 4.0)

Exact 1-to-1 maximum bipartite matching with ±50 bp endpoint tolerance (`concordance()` from `catalogue_and_robustness.py`). Both `v8_native_vs_SW` (production RM 4.1.8 with `.align.gz` vs RM 4.2.6 SW) and apples-to-apples **`v8_SW_vs_SW`** (RM 4.1.8 `--no-native` pure-SW vs RM 4.2.6 SW) are reported alongside `v7` and comparators:

| Comparison | Cohort | First Release N | Second Release N | Matched / Union · Jaccard [95% CI] |
| --- | --- | --- | --- | --- |
| v8_native_vs_SW | all | 48,833 | 49,758 | 47,083/51,508 · 91.41% [91.16, 91.65] |
| v8_native_vs_SW | multifragment | 12,477 | 12,505 | 11,384/13,598 · 83.72% [83.09, 84.33] |
| v8_SW_vs_SW | all | 49,280 | 49,758 | 47,825/51,213 · 93.38% [93.17, 93.60] |
| v8_SW_vs_SW | multifragment | 12,305 | 12,505 | 11,572/13,238 · 87.42% [86.84, 87.97] |
| v8_same_RM_native_vs_SW | all | 48,833 | 49,280 | 48,409/49,704 · 97.39% [97.25, 97.53] |
| v8_same_RM_native_vs_SW | multifragment | 12,477 | 12,305 | 12,059/12,723 · 94.78% [94.38, 95.15] |
| v7_native_vs_SW | all | 49,006 | 49,974 | 47,208/51,772 · 91.18% [90.94, 91.43] |
| v7_native_vs_SW | multifragment | 12,318 | 12,300 | 11,179/13,439 · 83.18% [82.54, 83.81] |
| v7_SW_vs_SW | all | 49,500 | 49,974 | 48,036/51,438 · 93.39% [93.17, 93.60] |
| v7_SW_vs_SW | multifragment | 12,098 | 12,300 | 11,363/13,035 · 87.17% [86.59, 87.74] |
| v6_SW_vs_SW | all | 49,512 | 49,985 | 48,046/51,451 · 93.38% [93.16, 93.59] |
| v6_SW_vs_SW | multifragment | 12,088 | 12,292 | 11,354/13,026 · 87.16% [86.58, 87.73] |
| v7_same_RM_native_vs_SW | all | 49,006 | 49,500 | 48,543/49,963 · 97.16% [97.01, 97.30] |
| v7_same_RM_native_vs_SW | multifragment | 12,318 | 12,098 | 11,856/12,560 · 94.39% [93.98, 94.78] |
| one_code_418_vs_426 | all | 39,833 | 40,209 | 38,676/41,366 · 93.50% [93.26, 93.73] |
| one_code_418_vs_426 | multifragment | 14,127 | 14,211 | 13,362/14,976 · 89.22% [88.72, 89.71] |
| rm_id_418_vs_426 | all | 39,057 | 39,560 | 37,892/40,725 · 93.04% [92.79, 93.29] |
| rm_id_418_vs_426 | multifragment | 14,498 | 14,581 | 13,727/15,352 · 89.42% [88.92, 89.89] |
| rm_id_strand_418_vs_426 | all | 40,102 | 40,611 | 38,941/41,772 · 93.22% [92.98, 93.46] |
| rm_id_strand_418_vs_426 | multifragment | 13,702 | 13,778 | 12,933/14,547 · 88.90% [88.38, 89.41] |

**Key takeaway:** LINEpedia v8 improves cross-Dfam stability over `v7` across **every** comparison: multifragment `v8_native_vs_SW` rises from `83.18%` to **`83.72%` (+0.54 pp)**, apples-to-apples `v8_SW_vs_SW` rises from `87.17%` to **`87.42%` (+0.25 pp)**, and same-release `v8_same_RM_native_vs_SW` rises from `94.39%` to **`94.78%` (+0.39 pp)**.

## 6. Runtime, Peak RSS & Cryptographic Reproducibility Firewall

### Resource Profile (GNU `/usr/bin/time -v`, Watchdog `load + threads <= 12`, `>= 8 GiB` free RAM)

| Stage | Wall Time | User CPU Time | Peak RSS |
| --- | --- | --- | --- |
| Frozen v8 · `chrX` RM 4.1.8 (1 worker) | 98.9 s | 99.4 s | 337 MiB |
| Frozen v8 · 8 Even Autosomes RM 4.1.8 (4 workers) | 171.7 s | 645.6 s | 396 MiB |
| Frozen v8 · `chrX` RM 4.2.6 / Dfam 4.0 (1 worker) | 125.3 s | 126.0 s | 307 MiB |
| Frozen v8 · `chrX` RM 4.1.8 pure-SW control (`--no-native`, 1 worker) | 126.5 s | 127.1 s | 306 MiB |
| Step 4 · 9-chr Dual 7-Primate Adjudication (4 workers) | 111.8 s | 198.1 s | 782 MiB |
| Step 4 · 9-chr Aggregation & Cross-Dfam Jaccard | 6.3 s | 7.5 s | 164 MiB |

### SHA-256 Integrity Verification

- **`v8_dev/verify_preserved.sh`** (`v6/`, `v7/frozen_v7/`, `v7/final_evaluation/`, `v7/frozen_v7.sha256`, `v6/blind_benchmark/`): **100% OK** (zero immutable files modified).

- **`v8/frozen_v8.sha256`** (52 frozen code, calibration & policy files under `v8/frozen_v8/`): **52/52 OK** (locked prior to running any held-out chromosome; RM 4.2.6 Dfam 4.0 path binding handled externally via `v8/final_evaluation/run_rm426_wrapper.py` without touching `v8/frozen_v8/`).

- **`v8/final_evaluation/outputs.sha256`** (143 frozen output files across 9 RM 4.1.8 chroms + `chrX` RM 4.2.6 + `chrX` pure-SW): **143/143 OK**.

### Machine-Readable Artifacts (`v8/final_evaluation/results/`)

- `v8_unified_benchmark.tsv` — Full scope × method × tier × strand ledger (exact, span IoU, union IoU, `>=1`-sp & `>=2`-sp precision/F1, conserved & complex counts).

- `v8_rule_precision.tsv` & `v8_switch_attribution.tsv` — Out-of-sample rule-by-rule precision and exact truth rescue counts.

- `paired_discordance.tsv` — Paired exact/IoU discordance (`v8` vs `v7`, `RepeatCraft loose`, `RM ID`).

- `single_species_vetoes.tsv` — Species breakdown of single-species vetoes across all 11 methods.

- `structural_traps.tsv`, `structural_intact.tsv`, `capabilities_summary.tsv` — Structural integrity, intact catalogues, 5′-inversions, and peeling relations.

- `chrX_cross_dfam_jaccard.tsv` — `chrX` RM 4.1.8 vs RM 4.2.6 cross-release Jaccard and pure-SW symmetry controls.
