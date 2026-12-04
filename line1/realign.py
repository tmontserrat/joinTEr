"""Local consensus projection for a seam with one unresolved RepeatMasker frame."""

import ast
from collections import defaultdict
from functools import lru_cache
from itertools import groupby
import re


def consensus_records(path):
    with path.open() as handle:
        groups = groupby(handle, lambda line: line.startswith(">"))
        for _, header in groups:
            name = next(header)[1:].split()[0]
            _, sequence = next(groups)
            yield name, "".join(line.strip() for line in sequence).upper()


class SeamAligner:
    def __init__(self, resources):
        directory = resources / "dfam39_consensus"
        seqs = dict(consensus_records(directory / "line_models.dfam39.fa"))
        pm_path = resources / "repeatmasker_4.1.8/RepeatAnnotationData.4.1.8.pm"
        source = pm_path.read_text()
        prefix = "%preProcData = ("
        start = source.index(prefix) + len(prefix)
        end = source.index("\n  );", start)
        metadata = ast.literal_eval("{" + source[start:end].replace("=>", ":") + "}")
        self.models = defaultdict(list)
        for name, info in metadata.items():
            if name not in seqs:
                continue
            stem = re.sub(r"_(5end|3endX?|orf2)$", "", name)
            aliases = {stem, *(entry["name"] for entry in info.get("rangeNames", []))}
            for alias in aliases:
                self.models[alias].append((int(info.get("relToReference", 0)), seqs[name], name))

    @lru_cache(maxsize=8192)
    def project(self, model, query, known_boundary, from_end):
        """Project at least 90 bases in two halves and reject non-unique placements."""
        if len(query) != 90 or any(base == "N" for base in query):
            return None
        hits = {}
        for offset, sequence, name in self.models.get(model, ()):
            left = max(0, known_boundary - offset - 310)
            right = min(len(sequence), known_boundary - offset + 310)
            if right - left < 90:
                continue
            for start in seed_diagonals(query[:45], sequence, left, right - 83):
                match_left = identity(query[:45], sequence[start:start + 45])
                if match_left < 32:
                    continue
                for shift in range(-5, 6):
                    middle = start + 45 + shift
                    end = middle + 45
                    if end > right:
                        continue
                    match_right = identity(query[45:], sequence[middle:end])
                    matches = match_left + match_right
                    if match_right < 32 or matches < 69:
                        continue
                    coordinate = offset + (end if from_end else start)
                    candidate = (matches - abs(shift) * .35, name, matches)
                    if coordinate not in hits or candidate > hits[coordinate]:
                        hits[coordinate] = candidate
        if not hits:
            return None
        coordinate, best = max(hits.items(), key=lambda item: (item[1], -abs(item[0] - known_boundary)))
        if any(score > best[0] - 4 for pos, (score, _, _) in hits.items()
               if abs(pos - coordinate) > 12):
            return None
        return coordinate, best[1], best[2]


def identity(a, b):
    return sum(x == y for x, y in zip(a, b))


def seed_diagonals(query, target, start, end):
    positions = set()
    for offset in (0, 7, 14, 21, 28, 35):
        seed = query[offset:offset + 7]
        if len(set(seed)) < 3:
            continue
        found = target.find(seed, start + offset, end + offset + len(seed))
        while found != -1:
            positions.add(found - offset)
            found = target.find(seed, found + 1, end + offset + len(seed))
    return positions
