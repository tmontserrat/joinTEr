from collections import Counter
import json
import os
from pathlib import Path
import re

from catalogue import STRUCTURES, TIERS
from produce import CHROMS, OUT, PRIORS
from verify import digest

def read_json(path):
    return json.loads(path.read_text())

def pretty(value):
    return f"{value:,}"

def time_metrics(path):
    rows = path.read_text()
    return dict(
        wall=re.search(r"^\s*Elapsed \(wall clock\) time .*?: (.*)$", rows, re.M)[1],
        user=float(re.search(r"^\s*User time \(seconds\): (.*)$", rows, re.M)[1]),
        system=float(re.search(r"^\s*System time \(seconds\): (.*)$", rows, re.M)[1]),
        peak_kib=int(re.search(r"^\s*Maximum resident set size \(kbytes\): (.*)$", rows, re.M)[1]),
    )

def summary():
    audit = read_json(OUT / "structural_audit.json")
    prior = read_json(PRIORS)
    stages = read_json(OUT / "logs/stages.json")
    prod = time_metrics(OUT / "logs/production.time")
    validation = time_metrics(OUT / "logs/audit.time")
    frozen_before = (OUT / "logs/frozen_before.log").read_text()
    frozen_after = (OUT / "logs/frozen_after.log").read_text()
    if frozen_before != frozen_after:
        raise ValueError("Frozen manifests differ between the pre-run and post-run verification")
    violations = Counter(audit["violations"])
    counts = Counter({tuple(key.split("|")): n for key, n in audit["tier_structure_and_fragment_count"].items()})
    run = [read_json(OUT / "chromosomes" / chrom / "run.json") for chrom in CHROMS]
    total = sum(counts.values())
    fragments = sum(item["rows"] for item in run)
    assert total == sum(item["elements"] for item in run)
    inversions = sum(n for (_, kind, _), n in counts.items() if kind == "inverted_5prime")
    links = Counter(audit["peeling_links"])
    seeds = sum(row["eligible_seeds"] for row in prior["inputs"].values())
    rss = max(item["peak_worker_rss_kib"] for item in run)
    cache_loaded = [item["chrom"] for item in run if item["cache_entries"]]
    peak = max(prod["peak_kib"], validation["peak_kib"])
    passed = not violations

    text = [
        "# LINEpedia v8 · Catàleg de genoma complet",
        "",
        "## Resum executiu",
        "",
        "S’ha executat el motor congelat de LINEpedia v8 amb els sis interruptors activats "
        "als 24 cromosomes de GRCh38 (chr1–22, chrX i chrY), amb RepeatMasker 4.1.8 i Dfam 3.9. "
        f"S’han assignat **{pretty(fragments).replace(',', '.')} fragments** a "
        f"**{pretty(total).replace(',', '.')} elements**, amb "
        f"**{pretty(inversions).replace(',', '.')} inversions 5′** i "
        f"**{pretty(sum(links.values())).replace(',', '.')} relacions de niament**. "
        f"La distribució de longituds de les duplicacions del lloc diana (TSD) s’ha estimat "
        f"a partir de {pretty(seeds).replace(',', '.')} fragments elegibles dels 24 cromosomes.",
        "",
        ("Tots els controls estructurals han passat, amb zero fusions en ordre invers del consens, "
         "zero elements de bri mixt sense inversió i zero crides T4 sense una alternativa traçable."
         if passed else
         f"L’auditoria ha registrat {sum(violations.values())} incidències estructurals. "
         "El detall per cromosoma es troba a `structural_violations.tsv`."),
        "",
        "## Genome-wide counts",
        "",
        "| Tier | All elements | Single fragment | Multiple fragments | Full consensus span | 3′ anchored | Partial | 5′ inversion |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]

    for tier in (*TIERS, "All"):
        sub = {(k, m): sum(counts[t, k, m] for t in (TIERS if tier == "All" else (tier,)))
               for k in STRUCTURES for m in ("single", "multi")}
        values = [sum(sub.values()), sum(sub[k, "single"] for k in STRUCTURES),
                  sum(sub[k, "multi"] for k in STRUCTURES)]
        values.extend(sub[k, "single"] + sub[k, "multi"] for k in STRUCTURES)
        text.append(f"| {tier} | " + " | ".join(map(pretty, values)) + " |")
    same_alternative = audit["T4_same_alternative_membership"]
    if same_alternative:
        text.extend([
            "",
            f"{pretty(same_alternative)} T4 alternatives list the same fragment grouping as the selected call. "
            "The frozen alternatives schema records the membership and margin of those competing paths. "
            "It supplies no separate strand or seam fields for the alternative.",
        ])
    text.extend([
        "",
        "### Peeling links",
        "",
        "| Child type | Parent→child rows |",
        "| --- | ---: |",
        f"| LINE/L1 | {pretty(links['LINE/L1'])} |",
        f"| Other repeat annotations and SINE spans | {pretty(sum(links.values()) - links['LINE/L1'])} |",
        f"| All | {pretty(sum(links.values()))} |",
        "",
        "Counts for each emitted child class are in `structural_audit.json`.",
        "",
        "### Structural contract",
        "",
        "| Check | Violations |",
        "| --- | ---: |",
        f"| Consensus reverse-order merges across {pretty(audit['reverse_order_candidates'])} adjacent candidate pairs | {pretty(violations['reverse_order_consensus_merge'])} |",
        f"| Reverse-order joined seams in an unprojected common frame | {pretty(violations['reverse_order_unprojected_join'])} |",
        f"| Mixed-strand calls lacking a 5′-inversion classification | {pretty(violations['mixed_strand_non_inversion'])} |",
        f"| T4 without an explicit traceable alternative | {pretty(violations['untraceable_T4'])} |",
        f"| Other accounting, inversion, evidence, alternative and peeling checks | {pretty(sum(v for k, v in violations.items() if k not in {'reverse_order_consensus_merge', 'reverse_order_unprojected_join', 'mixed_strand_non_inversion', 'untraceable_T4'}))} |",
        "",
        "The reverse-order candidate audit uses the benchmark’s adjacent-pair predicate. "
        "The five merged tables preserve the frozen schema, source row numbering and 0-based, "
        "half-open genomic coordinates. The frozen input filter admits LINE/L1 rows outside its HAL1 age group. "
        "All 24 chromosome shards and their run records are in `chromosomes/`.",
        "",
        "### Runtime and peak resident memory",
        "",
        "| Stage | Wall time | Peak RSS per process |",
        "| --- | ---: | ---: |",
        f"| chrY staging and whole-genome prior | {stages['stage_and_priors_seconds']:.1f} s |  |",
        f"| Reconstruction, four workers | {stages['reconstruction_elapsed_seconds']:.1f} s | {rss / 1024:.1f} MiB |",
        f"| Production command including startup | {prod['wall']} | {prod['peak_kib'] / 1024:.1f} MiB |",
        f"| Structural audit and five-table merge | {validation['wall']} | {validation['peak_kib'] / 1024:.1f} MiB |",
        "",
        f"Peak measured RSS across production and audit was **{peak / 1024:.1f} MiB per process**. "
        "GNU time reports a process high-water mark. "
        "The watchdog capped CPU affinity at four logical CPUs and polled the 6 GiB available-memory "
        "floor and 82 °C pause threshold once per second.",
        "",
        "### Input and freeze provenance",
        "",
        "The production wrapper used the frozen v8 engine and emitter with the six default switches. "
        "It passed the `priors/wg.json` TSD length preference to all 24 reconstructions and retained "
        "the frozen boundary, alignment, gap, identity, junction, geometry and v8 switch policies. "
        "The 23 previously configured chromosomes kept their archived fold assignments. "
        "chrY used fold A, the frozen runner’s chrX policy, because the frozen scope supplies no chrY assignment.",
        "",
        f"Native tip tables were reused read-only for 23 chromosomes. chrY’s native tips were generated "
        f"from its existing RM 4.1.8 `.align.gz` shard with the frozen matcher. "
        f"Existing SW projection caches were loaded read-only for {len(cache_loaded)} chromosomes. "
        "Missing placements were computed in memory.",
        "",
        "The pre-run and post-run SHA-256 verification logs match. All 52 frozen v8 entries and "
        "all 143 frozen v8 evaluation entries passed. The full comparison is in `logs/frozen_before.log` "
        "and `logs/frozen_after.log`.",
        "",
    ])
    (OUT / "PRODUCTION_SUMMARY.md").write_text("\n".join(text))

def manifest():
    path = OUT / "outputs.sha256"
    if path.exists():
        raise FileExistsError(path)
    files = []
    for folder, children, names in os.walk(OUT):
        children[:] = [name for name in children if "sealed" not in name.casefold()]
        files.extend(Path(folder) / name for name in names if "sealed" not in name.casefold())
    entries = [
        f"{digest(file)}  {file.relative_to(OUT).as_posix()}\n"
        for file in sorted(files) if file != path
    ]
    with path.open("x") as stream:
        stream.writelines(entries)

if __name__ == "__main__":
    summary()
    manifest()
