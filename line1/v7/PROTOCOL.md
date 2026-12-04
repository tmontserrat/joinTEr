# LINEpedia v7 developer candidate

The 14 original development chromosomes are the entire analytical scope.
The v6 development outputs are used as the genomic baseline and v6's
raw Smith–Waterman placements are loaded as the fallback cache. The v6
and v6 blind benchmark workspace are read-only. chrX and the eight
previously used even autosomes are outside this run. The raw alignment
extraction is the completed Step 0 cache, sharded once for access here.

## Native source coordinate routing

The native input comes from the version-matched ProcessRepeats source
alignment groups. It carries unique tip coordinates, the Dfam component
labels, and whether a source record has the annotation's full extent.
The source row key is based on printer order and coordinate/strand
verification. The native projection does not use RepeatMasker element
IDs, catalogue matches, primate labels, or genome annotation IDs as
evidence while reconstructing.

An unresolved row with reliable coordinates exposes its native frame in
the output. Two native tips can replace the v6 local projection when
both belong to the same clade axis. Candidate-specific scoring still
requires the existing monotonicity, gap and placement geometry. The
known OUT frame must agree with native tips within the threshold fitted
on the opposite fold. Cross-model cases require a concordant age bin
and similar divergence on the two arms. RM age bins are metadata for
libraries and subfamilies. Native data supplement the unresolved
opposite-strand branch where the old SW projector was colinear only.
Absent input, uncertain or noncomparable tips, and rejected quality
checks automatically use the v6 path and cached SW if that route was
eligible. The native colinear branch retains the v6 projection penalty.
Both aligned arms are checked for compatible coordinates when a path
mixes native and gapped SW evidence.

Initial training measured agreement with previously selected v6
paired placements and the reverse-order and discordant-age controls,
including a withheld-frame and observed-unresolved version. The first
development ablation exposed a same-strand risk at high absolute
fragment divergence. The final native route adds a maximum colinear
arm divergence. Fit each floor on the other fold's initially adjudicated
native edges by selecting the largest grid cap at least two percentage
points below every training veto. Out-of-fold validation uses the
resulting partitions. The same development data were used during this
diagnostic and refinement. chrX remains the strictly unseen validation.

## Short arm and signed turnaround geometry

Compute orientation features before enforcing minimum arm length.
The short branch relaxes the inverted arm only. The direct arm must
still be at least 75 bp. Short-arm admissions require a tight genomic
gap, bounded reversal, divergence concordance, a plausible downstream
3′ end, and positive intrinsic score. The wide branch allows a signed
consensus reversal outside the old interval with tight genomic geometry
and the same concordance checks. The usual protected-child and DP
selection are preserved. Novel relaxed paths have T3 or T4 and retain
alternatives. The original outer-supported path continues to control
strict or relaxed outer-boundary grades.

The twofold inverted geometry calibration learns on the opposite fold
with independent synthetic short-arm and long-reversal controls, previously
outer-supported intrinsic features, matched swapped arms, opposite
discordant ages, and forbidden polarity. The shortlisted policy requires
zero training non-twin adds, bounded additions on opposite discordant
ages, at most 0.8 percentage points training additions on swapped arms,
and a Wilson upper bound of at most 8% for total swapped accepts.
Held-out polarity excludes unresolved-frame pairs from the negative
cohort when the apparent failure is missing frame metadata. The full
held-out tables report OUT and native views separately.
 
## Evaluation

The Step 0 seven-primate cohort is used unchanged. A recovery requires
exact constituent row membership and both annotation ends within 50 bp.
Symmetric primate specificity uses all multifragment elements, annotation
outer coordinates, and every genomic adjacent pair. The legacy corrected
boundary structural audit is recorded separately. All denominators
retain conserved and complex cases. The established catalogue and
simulation cohorts are used for all configurations. The added short-arm
and wider-reversal fixtures are also run on v6 so the archived reference
can be scored on these new scenarios. The other simulations earn no
native coordinates because the synthetic rows are unobserved in the
source files. The archived shifted flank and outer-boundary swapped
arm probes remain unaffected.

Four workers run one-thread reconstruction shards across configurations
and chromosomes. The same worker budget is used for parallel primate
species queries. The local guard checks load plus workers at most 12,
at least 8 GiB available memory, and the existing 78/80°C thermal limits.
Reported per-configuration reconstruction times are sums of shard times
during the parallel evaluation. Batch wall time and peak worker RSS
are recorded separately. The source extraction is a separate one-time
cost.
