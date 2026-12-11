<p align="center">
  <img src="assets/joinTEr_logo.png" alt="joinTEr logo" width="400">
</p>

<h3 align="center">Put shattered transposable elements back together — transparently, accurately, and without relying on RepeatMasker IDs or hand-made lookup tables.</h3>

<p align="center">
  <a href="https://github.com/tmontserrat/joinTEr/releases"><img src="https://img.shields.io/badge/release-v0.9.1%20(pre--release)-orange" alt="Release v0.9.1"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue" alt="MIT License"></a>
  <img src="https://img.shields.io/badge/python-3.10%2B-3776AB" alt="Python 3.10+">
  <img src="https://img.shields.io/badge/TE%20classes-ERV%20(v0.8)%20%7C%20LINE--1%20(v0.9.1)-2B5B6C" alt="ERV v0.8 and LINE-1 v0.9.1">
</p>

> **Pre-release (`v0.9.1`):** This release updates the **LINE-1 engine to `v0.9.1`** (powering *LINEpedia*) while keeping the **ERV engine at `v0.8`** (powering *HERVarium*). Both engines are ready to explore, test, and run ahead of our upcoming `v1.0` manuscript release, which will unify everything behind a single command-line tool.

---

## Why Does joinTEr Exist?

Nearly half of the human genome is made of **transposable elements (TEs)** — ancient DNA sequences like **endogenous retroviruses (ERVs)** and **LINE-1 retrotransposons** that copied and pasted themselves across the genome millions of years ago.

Tools like **RepeatMasker** are great at finding individual repeat pieces on a chromosome, **but a single historical insertion is often split into many separate rows in the output table**. Why does that happen?

1. **Nested insertions ("Russian dolls"):** Long after an ERV or LINE-1 landed, a younger element (such as an *Alu* or another L1) jumped right into the middle of it, breaking the original element into two pieces thousands of base pairs apart.
2. **Mutations and label switches:** Over millions of years, sequence decay causes RepeatMasker to label two halves of the *same* insertion with slightly different subfamily names, or to miss heavily degraded regions in between.
3. **5′ inversions in LINE-1:** During insertion, the front (5′) half of a LINE-1 often flips onto the opposite DNA strand. On paper, one single insertion looks like two separate pieces pointing in opposite directions.
4. **Fragile chaining IDs:** RepeatMasker assigns heuristic chain IDs, but those IDs can accidentally merge unrelated neighbors, miss nested pieces, or shift from one repeat library version to the next.

```text
What RepeatMasker gives you (5 separate rows on the chromosome):
  [5' LTR]  [internal piece 1]  --- [young Alu] --- [young L1] ---  [internal piece 2]  [3' LTR]

What joinTEr reconstructs (1 complete host insertion + 2 nested children):
  └─── Host ERV insertion:  [5' LTR ━━━ internal body ━━━ 3' LTR]   (flanked by matching TSDs)
        ├── nested inside: [young Alu]                              (inserted later)
        └── nested inside: [young L1]                               (inserted later)
```

**joinTEr** stitches those fragments back into complete biological insertions, explains *why* every join was made, records which elements jumped inside which, and tells you how confident each call is.

---

## How joinTEr Thinks (in 4 Simple Ideas)

Instead of trusting RepeatMasker chain IDs or relying on hand-written human-only rule tables, **joinTEr learns directly from the genome you give it** and follows four straightforward principles:

```mermaid
flowchart LR
    A["1. Read RepeatMasker<br/>& Genome FASTA"] --> B["2. Learn Genome Priors<br/>Age profile, consensus<br/>homology & TSD lengths"]
    B --> C["3. Peel Younger Inserts<br/>Remove nested TEs from<br/>youngest to oldest"]
    C --> D["4. Stitch & Grade<br/>Chain pieces in biological<br/>order & assign T1–T4"]
```

1. **Learn from the genome, not from hard-coded tables:** joinTEr estimates divergence distributions, consensus homology (directly from Dfam consensus sequences), and typical target-site duplication (TSD) lengths straight from your input data — making it naturally portable across mammals.
2. **Peel Russian dolls from the inside out:** Younger elements sitting inside older ones are lifted out first, closing the artificial genomic gap between the left and right halves of the older host. Every peeled insertion is saved as an explicit `nested_in` link.
3. **Respect each element's biology:**
   - **ERVs (`erv/`):** Must follow the provirus layout (`5′ LTR → internal body → 3′ LTR`) on one strand. Tandem proviruses sharing a middle LTR are kept as two distinct elements linked as a tandem pair, never fused into one.
   - **LINE-1s (`line1/`):** Follow `5′ UTR → ORF1 → ORF2 → 3′ UTR/poly(A)` on one strand, *and* explicitly model **5′ twin-priming inversions** (including wide internal turnaround deletions and the faster CpG mutation rate of the 5′ promoter).
4. **Reconstruct first, grade confidence separately:** Every reconstructed element receives a plain, transparent confidence tier (**`T1`–`T4`**), and every borderline call (`T4`) always includes its runner-up alternative so you can inspect or filter it yourself.

### Understanding Confidence Tiers (`T1`–`T4`)

| Tier | What it means | When to use it |
| :---: | :--- | :--- |
| **`T1`** | **Highest confidence — ends physically proven** | Clean reconstruction *plus* matching Target Site Duplications (TSDs) on both outer ends, giving direct molecular proof of a single integration event. |
| **`T2`** | **High confidence — independent support** | Clean reconstruction backed by corroborating evidence such as matching 5′ and 3′ LTR divergence or relaxed outer TSDs. |
| **`T3`** | **Standard confident call** | Geometrically and evolutionarily consistent after peeling, gap accounting, and local chance filtering. Ideal default for genome-wide analyses. |
| **`T4`** | **Ambiguous — alternative reading included** | Borderline score or structural ambiguity. **Every `T4` row has a competing split/merge option listed in `alternatives.tsv`.** |

---

## How Accurate Is It?

All precision numbers below were checked using an **independent 7-primate evolutionary test** (checking whether the reconstructed span corresponds to a single real insertion/empty-site event across primates — data that joinTEr *never* sees during reconstruction).

| Module | What Was Tested | Reconstructed in Human (GRCh38) | Accuracy (Held-Out Primate Validation) | Structural Safety |
| :--- | :--- | :--- | :--- | :--- |
| **LINE-1 (`v0.9.1`)** | 9 held-out human chromosomes (`3,419` truth loci) | **`673,674` L1 elements** (`10,795` 5′ inversions, `246,555` nesting links across `chr1–22, X`) | **`88.0%`** standard F1 · **`88.9%`** tree-aware F1 *(nearly +7 pts above RepeatMasker ID, +11 pts above v0.8)* · **`99.7%`** precision (`100%` on `T1`) | **0** impossible reverse-order merges · **0** false extensions of intact L1s |
| **ERV (`v0.8`)** | Full human genome (`GRCh38`) & zero-tuning mouse (`mm39`) | **`482,568` ERV elements** (`16,725` complete proviruses, `113,052` nesting links) | **`99.5%`** overall precision · **`99.8%`** on complete `T1–T3` proviruses · **`88.5%`** stability across Dfam 3.9 vs 4.0 | Zero-tuning mouse test (`chr1–3`): `3,281` complete proviruses, **0** opposite-strand false positives |

*Want the full numbers, paired statistical tests, and comparator tables? See [`docs/BENCHMARK_LINE1.md`](docs/BENCHMARK_LINE1.md) and [`docs/METHODS_ERV.md`](docs/METHODS_ERV.md).*

---

## Step-by-Step Tutorial

### Step 1 — Install joinTEr

Clone the repository and create the Python environment. Conda/Mamba is recommended because it also installs Snakemake and BLAST+ automatically.

```bash
git clone https://github.com/tmontserrat/joinTEr.git
cd joinTEr

# Option A: Conda / Mamba (recommended — includes Snakemake and BLAST+)
conda env create -f environment.yml
conda activate jointer

# Option B: pip (core Python packages only)
pip install -r requirements.txt
```

### Step 2 — Verify Your Setup (Takes < 5 Seconds, No Genome Needed)

Run the built-in unit tests right away to confirm both the ERV and LINE-1 engines work on your machine:

```bash
# 1. LINE-1 v0.9.1 engine tests (35 self-contained biological toy tests)
python3 -m unittest line1/tests/test_v09.py line1/tests/test_v091.py -v

# 2. LINE-1 v8 baseline & firewall tests
python3 -m unittest line1/test_line1_unit.py -v

# 3. ERV reconstruction & post-processing layer tests
python3 erv/scripts/test_neon_unit.py
python3 -m unittest erv/scripts/test_second_pass_layer.py erv/scripts/test_layer_relations_nonERV.py -v
```

If all tests pass, your installation is ready.

### Step 3 — Gather Your Input Files

To run joinTEr on a real genome, you need standard repeat-annotation files:

| File | Required? | What it is |
| :--- | :---: | :--- |
| **Reference genome FASTA (`.fa` + `.fai`)** | Yes | Needed to check flanking TSDs, poly(A) tails, and sequence identity. |
| **RepeatMasker annotation (`.out` or UCSC `rmsk`)** | Yes | Standard RepeatMasker fragment coordinates and subfamily calls. *(Chain IDs are ignored.)* |
| **Dfam / RepeatMasker consensus FASTA (`.fa`)** | Recommended | Lets joinTEr align fragments from related subfamilies onto a shared consensus frame. |
| **RepeatMasker `.align` file** | Optional | Adds extra boundary precision when available, but both engines run cleanly without it. |

### Step 4 — Run a Reconstruction

Choose the module for the repeat class you want to reconstruct:

#### Option A: Reconstruct ERVs (`erv/`)

1. Open [`erv/config.yaml`](erv/config.yaml) and point `fasta`, `cons_fa`, and your prepared fragment tables to your genome files (see [`docs/INPUT_CONTRACT_ERV.md`](docs/INPUT_CONTRACT_ERV.md) for the exact column schema).
2. Run the core ERV reconstruction pipeline with Snakemake:
   ```bash
   cd erv
   snakemake --cores 4 out_v071/outputs.sha256
   ```
   *(If you do not have RepeatMasker `.align` files, use the `human_noalign` / `--no-align-evidence` target in `erv/config.yaml`.)*
3. Add the `v0.8` refinement layer (internal-LTR resolution, shared-LTR tandems, L1-mediated copies) and map all non-ERV elements (*Alu*, L1, SVA, DNA transposons) nested inside ERVs:
   ```bash
   python3 scripts/second_pass_layer.py \
     --second-pass-layer-v0 \
     --in-dir out_v071 \
     --out-dir out_v08

   python3 scripts/layer_relations_nonERV.py \
     --in-dir out_v08 \
     --out-dir out_v08_relations_layer \
     --rm-path /path/to/genome.fa.out \
     --fasta /path/to/genome.fa
   ```

#### Option B: Reconstruct LINE-1 Elements (`line1/v091/`)

1. Point joinTEr to your genome workspace and reference FASTA via environment variables:
   ```bash
   export JOINTER_DATA_ROOT=/path/to/your/workspace
   export JOINTER_FASTA=/path/to/GRCh38.primary_assembly.genome.fa
   ```
2. *(Optional — only needed for a non-human species or custom Dfam library)* Rebuild the consensus homology bridge from your Dfam LINE consensus FASTA (takes ~3 seconds with `blastn`):
   ```bash
   export JOINTER_DFAM_FASTA=/path/to/your_dfam_line_consensus.fa
   python3 line1/v091/dfam_bridge.py
   ```
   *(For human GRCh38 with Dfam 3.9, a prebuilt `line1/v091/dfam39_bridge.json` is already bundled.)*
3. Run a quick 2-chromosome smoke test (`chr21`, `chr22`) with the full **`v0.9.1`** engine and genome-learned priors:
   ```bash
   python3 line1/v091/runner_v091.py \
     --scope smoke \
     --out out_line1_v091 \
     --workers 2
   ```
   Once the smoke test looks good, change `--scope smoke` to `--scope all23` (or pass `--chroms chr1 chr2 ...`) to run across the full genome.
   *(Tip: passing `--v091-switches-json '{}'` switches back to exact `v0.9` behavior if you ever want an A/B comparison.)*

### Step 5 — Explore Your Output Files

Both the ERV and LINE-1 modules write the **same five clean tab-separated (`.tsv`) tables**, making downstream analysis in Python, R, or the shell simple:

| Output File | What's Inside | Typical Question It Answers |
| :--- | :--- | :--- |
| **`elements.tsv`** | One row per reconstructed insertion (coordinates, strand, structure, subfamily, fragment count, confidence tier `T1`–`T4`). | *"Give me all high-confidence full-length insertions on chrX."* |
| **`membership.tsv`** | Maps every reconstructed `element_id` back to the exact original RepeatMasker rows that make it up. | *"Which RepeatMasker pieces were stitched into this element?"* |
| **`relations.tsv`** | Directed biological links: `nested_in` (which younger TEs sit inside which older hosts) and `shared_ltr` tandems. | *"Which Alu or L1 elements jumped into my ERV?"* |
| **`alternatives.tsv`** | Runner-up partitions and score margins for every borderline (`T4`) element. | *"Why is this call marked T4, and what is the alternative split?"* |
| **`evidence.tsv`** | Step-by-step audit trail of gaps, peeled DNA, sequence divergence, and biological rules fired for every join. | *"Exactly why did joinTEr connect fragment A to fragment B?"* |

Here is a quick way to inspect your reconstructed catalogue from the terminal:

```bash
# Preview the first 5 reconstructed elements
head -n 6 out_line1_v091/chr21/elements.tsv | column -t

# Count elements by confidence tier (T1–T4)
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="tier") c=i; next} {n[$c]++} END{for(k in n) print k, n[k]}' \
  out_line1_v091/chr21/elements.tsv | sort

# Find all nested insertions inside a specific host element
grep "LP1:chr21:" out_line1_v091/chr21/relations.tsv | head
```

---

## Where Everything Lives in This Repository

```text
joinTEr/
├── line1/
│   ├── v091/                # Latest LINE-1 v0.9.1 engine, genome priors & Dfam bridge
│   ├── tests/               # 35 fast, self-contained v0.9 & v0.9.1 unit tests
│   ├── v8/ & v4..v7/        # Frozen foundation layers (preserved for reproducibility)
│   ├── workflow/            # Whole-genome orchestration & structural verification
│   └── test_line1_unit.py   # Baseline v8 unit tests
├── erv/
│   ├── Snakefile            # Portable Snakemake workflow for ERV reconstruction (v0.8)
│   ├── config.yaml          # Ready-to-edit genome configuration template
│   ├── config/              # Frozen parameters & empirical calibration tables
│   └── scripts/             # Core ERV engine, v0.8 refinement layers & unit tests
├── docs/
│   ├── BENCHMARK_LINE1.md   # Full LINE-1 v0.9.1 benchmark & comparator report
│   ├── CODE_AUDIT_LINE1.md  # LINE-1 v0.9.1 invariance, determinism & firewall audit
│   ├── PRODUCTION_LINE1.md  # Whole-genome LINE-1 production summary
│   ├── METHODS_ERV.md       # Full ERV v0.8 mathematical & biological specification
│   └── INPUT_CONTRACT_ERV.md# Exact RepeatMasker input schema for the ERV module
├── environment.yml          # Conda / Mamba environment
├── requirements.txt         # Minimal pip dependencies
└── CHANGELOG.md             # Release history (v0.9.1 & v0.8)
```

---

## The Ecosystem Behind joinTEr

**joinTEr** powers two companion human transposable-element catalogues currently in preparation:

<table align="center">
  <tr>
    <td align="center" width="33%">
      <img src="assets/joinTEr_logo.png" alt="joinTEr" height="85"><br/>
      <strong>joinTEr</strong><br/>
      <sub>The reconstruction engine (ERV &amp; LINE-1)</sub>
    </td>
    <td align="center" width="33%">
      <img src="assets/hervarium_logo.png" alt="HERVarium" height="85"><br/>
      <strong>HERVarium</strong><br/>
      <sub>Human ERV provirus &amp; solo-LTR catalogue</sub>
    </td>
    <td align="center" width="33%">
      <img src="assets/linepedia_logo.png" alt="LINEpedia" height="85"><br/>
      <strong>LINEpedia</strong><br/>
      <sub>Human LINE-1 insertion &amp; coding catalogue</sub>
    </td>
  </tr>
</table>

---

## License & Citation

Released under the [MIT License](LICENSE).

Developed by **Tomàs Montserrat Ayuso** (`t.montserrat.ayuso@gmail.com`).  
If you use **joinTEr `v0.9.1`** ahead of the upcoming `v1.0` manuscript, please cite this repository (`https://github.com/tmontserrat/joinTEr`, release `v0.9.1`).
