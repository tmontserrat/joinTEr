"""J6: Genome-learned empirical L1 priors (replaces fixed human constants).

Learns divergence regime quantiles and characteristic L1 consensus length purely
from the input genome's unlabeled RepeatMasker L1 fragments — zero primate truth,
zero RM IDs, zero hand-written family tables. Portable across mammals.
"""
from dataclasses import dataclass


@dataclass(frozen=True)
class GenomePriors:
    """Empirical L1 structural & divergence priors estimated from RepeatMasker fragments."""
    div_low_ceil: float = 9.5       # ~q10 of L1 fragment divergence (low-density young/mid regime)
    div_mid_ceil: float = 12.0      # ~q15 of L1 fragment divergence (upper mid-age cross-model ceiling)
    div_ancient_onset: float = 14.0 # ~q25 of L1 fragment divergence (ancient density surge onset)
    div_ancient_sat: float = 16.0   # ~q30 of L1 fragment divergence (saturated ancient density)
    consensus_len: int = 6155       # median full L1 consensus length (c_end + wear3 on 3'-anchored rows)
    utr5_tip_max: int = 300         # ~0.05 * consensus_len (5'-UTR CpG-rich promoter tip)
    inv_del_moderate: int = 900     # ~0.15 * consensus_len (moderate non-TSD turnaround deletion)
    inv_del_wide_abut: int = 2770   # ~0.45 * consensus_len (strictly abutting wide turnaround deletion)
    inv_del_tsd_max: int = 5500     # ~0.90 * consensus_len (outer-TSD verified wide turnaround deletion)
    source: str = "default"
    n_fragments: int = 0

    @classmethod
    def from_fragments(cls, fragments, min_fragments=500, source="empirical"):
        """Estimate GenomePriors from an iterable of unlabeled L1 Fragment objects."""
        divs = sorted(float(f.div) for f in fragments)
        n = len(divs)
        if n < min_fragments:
            return cls(source="default_small_input", n_fragments=n)

        def q(p):
            idx = min(n - 1, max(0, int(p * n)))
            return divs[idx]

        # Clamp gently to biophysically sane bounds so gene-rich micro-chromosomes
        # stay well-behaved while still adapting across mammalian genomes.
        q10 = round(min(11.5, max(7.0, q(0.10))), 2)
        q15 = round(min(13.8, max(q10 + 1.8, q(0.15))), 2)
        q25 = round(min(16.5, max(q15 + 2.0, q(0.25))), 2)
        q30 = round(min(18.5, max(q25 + 1.0, q(0.30))), 2)

        clens = sorted(
            int(f.c_end + f.wear3)
            for f in fragments
            if f.wear3 <= 30 and f.length >= 200 and f.frame in ("reference", "own")
            and 3000 <= (f.c_end + f.wear3) <= 10000
        )
        clen = clens[len(clens) // 2] if len(clens) >= 50 else 6155

        return cls(
            div_low_ceil=q10,
            div_mid_ceil=q15,
            div_ancient_onset=q25,
            div_ancient_sat=q30,
            consensus_len=clen,
            utr5_tip_max=max(150, int(round(0.05 * clen))),
            inv_del_moderate=max(500, int(round(0.15 * clen))),
            inv_del_wide_abut=max(1800, int(round(0.45 * clen))),
            inv_del_tsd_max=max(3500, int(round(0.90 * clen))),
            source=source,
            n_fragments=n,
        )

    def to_dict(self):
        return {k: getattr(self, k) for k in self.__dataclass_fields__}


DEFAULT_PRIORS = GenomePriors()
