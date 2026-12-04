"""Inversion-only boundary candidate evidence and fold-specific policy."""

from collections import Counter
from dataclasses import dataclass
import re

RUNS = re.compile("A{5,}")


@dataclass(frozen=True)
class Policy:
    spacer: int = 0
    short_run: int = 7
    long_tsd: int = 12


@dataclass(frozen=True)
class Boundary:
    delta5: int
    delta3: int
    tsd: str
    tail: int
    spacer: int

    @property
    def strict(self):
        return self.tail >= 7 and self.spacer == 0


def admissible(hit, policy):
    return hit.spacer <= policy.spacer and (
        hit.tail >= 7 or (hit.tail >= policy.short_run and len(hit.tsd) >= policy.long_tsd))


def oriented_windows(genome, chrom, start, end, strand, shift5=0):
    if strand == "+":
        return (genome.fetch(chrom, start+shift5-37, start+shift5+7),
                genome.fetch(chrom, end-18, end+79))
    from reconstruct import reverse_complement
    return (reverse_complement(genome.fetch(chrom,end-shift5-7,end-shift5+37)),
            reverse_complement(genome.fetch(chrom,start-79,start+18)))


def candidates(five, three):
    """Enumerate the frozen scan window with up to three spacer bases and A5."""
    if len(five) != 44 or len(three) != 97:
        return ()
    by_motif = {}
    for cut in range(31,44):
        for length in range(8,31):
            motif = five[cut-length:cut]
            counts = Counter(motif)
            if len(counts) >= 3 and set(counts) <= set("ACGT") and max(counts.values()) <= .7*length:
                by_motif.setdefault(motif,[]).append(cut-37)
    found = []
    for match in RUNS.finditer(three):
        if not 2 <= match.start() <= 48 or match.end() >= 75:
            continue
        tail = len(match[0])
        trim = min(4,max(0,tail-7))
        for tail_end in range(match.end()-trim,match.end()+1):
            for spacer in range(4):
                y = tail_end+spacer
                for length in range(8,31):
                    motif = three[y:y+length]
                    if len(motif) != length:
                        break
                    for offset in by_motif.get(motif,()):
                        found.append(Boundary(offset,y-18,motif,tail,spacer))
    return tuple(found)


def pick(hits, policy, preference):
    usable = [h for h in hits if admissible(h,policy)]
    if not usable:
        return None
    return max(usable,key=lambda h:(
        h.strict, preference.get(len(h.tsd),0)+.30*len(h.tsd)-.05*abs(h.delta5)
        -.035*abs(h.delta3)-.05*h.spacer, h.tail))


def endpoints(hit,start,end,strand):
    from reconstruct import Ends
    if strand == "+":
        return Ends(start+hit.delta5,end+hit.delta3,hit.tsd,hit.tail)
    return Ends(start-hit.delta3,end-hit.delta5,hit.tsd,hit.tail)
