# LINEpedia v6 development protocol

The eight blind even autosomes remain locked. The authorized chromosomes
are chr1, 3, 5, 7, 9, 11, 13, 15, 17, 18, 19, 20, 21 and 22. The existing
fold assignment is unchanged. Calibration on each fold uses the other
fold's aggregate controls. The archived v5 reconstruction, thresholds,
catalogues, and raw projection cache are read-only inputs. Newly
calculated placements and partitions are written under v6. All runs use
one thread under the existing workstation guard.

## Junction-only inversion

The switch preserves the existing strict and relaxed boundary-supported
paths and grades. An additional path may enter the same DP when its
outer signals have decayed. Genomic arms must have the twin-priming
polarity in either insertion orientation, use a comparable model frame,
and progress from the inverted 5′ interval to the direct 3′ interval.
The inverted arm cannot already reach the 3′ end and the direct terminal
fragment must project within 90 bp of the reference 3′ end. The
junction-specific score penalizes the absolute raw gap, signed consensus
deletion or duplication, and absolute divergence difference. Require
positive score after candidate scoring. The existing T3/T4 margin and
alternative partition are used with the new junction-only provenance.
Strict boundary support remains T1. The earlier tagging of relaxed
boundary support as T3 is retained.

The grid varies maximum raw genomic gap, consensus overlap and deletion,
and divergence difference. Fit to intrinsic junction recall on v5
boundary-supported inversions with the outer proof withheld from the
probe. On the training fold require at most 5% passes in each null and a
Wilson upper bound of at most 10%. The new nulls are adjacent forbidden
polarity or reversed-consensus pairs in matched model/gap strata,
swapped arms from loci at least 20 kb apart in the same model/gap
stratum, and adjacent opposite-strand age-bin discordance. The existing
shifted-flank and swapped-arm boundary controls remain available for
the inherited boundary-supported branch. Primate evidence is reserved
for adjudication.

## Divergence-aware paired identity

The v5 coverage and distinct-placement score gates remain in force.
The candidate minimum identity is the smaller of the v5 floor and
`max(hard_floor, 0.98 - RM_divergence/100 - tolerance)`. The lower
threshold applies when at least one arm has an unresolved frame.
Different, already-projected reference models retain the v5 identity
floor. The unrestricted lowering was tested in calibration and did
not satisfy both training folds. The narrower eligibility addresses the
v5 pre-freeze finding that all seven novel primate-vetoed joins paired
different already-projected frames.

Fit thresholds on synthetic aged fragments and the native same-strand
reverse-order and discordant-age proxies. Evaluate those negatives both
as staged and with one frame withheld, so the rescued-branch controls
exercise the relaxed threshold. Require zero reverse-order passes,
at most one additional discordant-age pass per training control, and
no loss on young synthetic probes. Fall back to 83% when no relaxed
policy meets those constraints. The 0.83 hard-floor sentinel is equivalent
to the v5 rule for all fragment divergences.

For reinstating the divergence switch in the combined candidate, require
zero full-pipeline reverse-order coassignments, at most 1% on each held-out
masked discordant-age probe, and an increase of at most 0.10 percentage
points in the full-pipeline discordant-age proxy relative to the equivalent
junction-only configuration. A drop of five absolute percentage points
in adjudicable cross-ID empty-site support is treated as material. This
margin is a development decision rule. The counts and intervals remain
available to judge statistical uncertainty. The legacy cross-ID
adjudication uses the v5 span with boundary corrections when available.

## Symmetric primate comparison

All multifragment LINEpedia groups enter the audit, including same-strand
groups, mixed-strand groups, and all four tiers. The RM ID and RM ID +
strand comparator counts are the verified v5 pre-freeze audit from the
same scope. All methods use the same seven-primate classifier,
RepeatMasker annotation extents, genomic-adjacent arm probes, flank
quality tests, and segmental duplication mask. The corrected-boundary
legacy cross-ID and inversion audit is reported separately. At the
symmetric element level, any vetted adjacent age mismatch is a veto in
the absence of conflicting whole-site support. Conserved elements must
have all adjacent arms on the same chain in at least one species.
The conserved and complex outcomes remain in the full denominator.
Strand strata for RM ID + strand refer to the original RM ID.

The breakpoint grammar follows the inversion deletion and duplication
structure described by Ostertag and Kazazian (2001).
[Primary study](https://pmc.ncbi.nlm.nih.gov/articles/PMC311219/)
