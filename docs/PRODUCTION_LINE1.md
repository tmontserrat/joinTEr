# LINEpedia · Genome-Wide Production Summary

> **Note (`v0.9.1` update):** The `v0.9.1` engine (`line1/v091/`) has been evaluated across all 23 main human chromosomes (`chr1–22 + chrX`; `914,556` RepeatMasker L1 fragments → **`673,674` reconstructed elements**, **`10,795` explicit 5′ inversions**, **`8,132` full-consensus-span L1s**, and **`246,555` parent→child nesting links**; see [`BENCHMARK_LINE1.md`](BENCHMARK_LINE1.md)). Below is the archived full 24-chromosome (`+chrY`) production audit from the preceding `v8` release.

---

## Archived LINEpedia v8 · 24-Chromosome Production Audit (`chr1–22, chrX, chrY`)

S’ha executat el motor congelat de LINEpedia v8 amb els sis interruptors activats als 24 cromosomes de GRCh38 (chr1–22, chrX i chrY), amb RepeatMasker 4.1.8 i Dfam 3.9. S’han assignat **923.172 fragments** a **672.483 elements**, amb **8.657 inversions 5′** i **249.748 relacions de niament**. La distribució de longituds de les duplicacions del lloc diana (TSD) s’ha estimat a partir de 29.606 fragments elegibles dels 24 cromosomes.

Tots els controls estructurals han passat, amb zero fusions en ordre invers del consens, zero elements de bri mixt sense inversió i zero crides T4 sense una alternativa traçable.

## Genome-wide counts

| Tier | All elements | Single fragment | Multiple fragments | Full consensus span | 3′ anchored | Partial | 5′ inversion |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| T1 | 8,286 | 6,246 | 2,040 | 1,252 | 5,529 | 0 | 1,505 |
| T2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| T3 | 650,980 | 498,527 | 152,453 | 6,327 | 269,565 | 368,953 | 6,135 |
| T4 | 13,217 | 0 | 13,217 | 217 | 4,309 | 7,674 | 1,017 |
| All | 672,483 | 504,773 | 167,710 | 7,796 | 279,403 | 376,627 | 8,657 |

254 T4 alternatives list the same fragment grouping as the selected call. The frozen alternatives schema records the membership and margin of those competing paths. It supplies no separate strand or seam fields for the alternative.

### Peeling links

| Child type | Parent→child rows |
| --- | ---: |
| LINE/L1 | 13,870 |
| Other repeat annotations and SINE spans | 235,878 |
| All | 249,748 |

Counts for each emitted child class are in `structural_audit.json`.

### Structural contract

| Check | Violations |
| --- | ---: |
| Consensus reverse-order merges across 4,744 adjacent candidate pairs | 0 |
| Reverse-order joined seams in an unprojected common frame | 0 |
| Mixed-strand calls lacking a 5′-inversion classification | 0 |
| T4 without an explicit traceable alternative | 0 |
| Other accounting, inversion, evidence, alternative and peeling checks | 0 |

The reverse-order candidate audit uses the benchmark’s adjacent-pair predicate. The five merged tables preserve the frozen schema, source row numbering and 0-based, half-open genomic coordinates. The frozen input filter admits LINE/L1 rows outside its HAL1 age group. All 24 chromosome shards and their run records are in `chromosomes/`.

### Runtime and peak resident memory

| Stage | Wall time | Peak RSS per process |
| --- | ---: | ---: |
| chrY staging and whole-genome prior | 47.6 s |  |
| Reconstruction, four workers | 487.6 s | 397.3 MiB |
| Production command including startup | 8:55.39 | 397.3 MiB |
| Structural audit and five-table merge | 0:20.45 | 304.6 MiB |

Peak measured RSS across production and audit was **397.3 MiB per process**. GNU time reports a process high-water mark. The watchdog capped CPU affinity at four logical CPUs and polled the 6 GiB available-memory floor and 82 °C pause threshold once per second.

### Input and freeze provenance

The production wrapper used the frozen v8 engine and emitter with the six default switches. It passed the `priors/wg.json` TSD length preference to all 24 reconstructions and retained the frozen boundary, alignment, gap, identity, junction, geometry and v8 switch policies. The 23 previously configured chromosomes kept their archived fold assignments. chrY used fold A, the frozen runner’s chrX policy, because the frozen scope supplies no chrY assignment.

Native tip tables were reused read-only for 23 chromosomes. chrY’s native tips were generated from its existing RM 4.1.8 `.align.gz` shard with the frozen matcher. Existing SW projection caches were loaded read-only for 14 chromosomes. Missing placements were computed in memory.

The pre-run and post-run SHA-256 verification logs match. All 52 frozen v8 entries and all 143 frozen v8 evaluation entries passed. The full comparison is in `logs/frozen_before.log` and `logs/frozen_after.log`.
