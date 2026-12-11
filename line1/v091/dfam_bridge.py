"""I8: Pure Dfam consensus library self-alignment coordinate bridge.

Derives cross-model homology and submodel coordinate alignment directly from the
Dfam LINE consensus FASTA (line_models.dfam39.fa) using all-vs-all BLASTN —
zero RepeatMasker IDs, zero hand-written family tables, zero primate data.
"""
from collections import defaultdict
from dataclasses import dataclass
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

SRC_DIR = Path(__file__).resolve().parent
ROOT_DIR = Path(os.environ.get("JOINTER_DATA_ROOT", str(SRC_DIR.parents[1])))
DEFAULT_DFAM_FASTA = Path(
    os.environ.get(
        "JOINTER_DFAM_FASTA",
        str(ROOT_DIR / "line_domain_pilot/resources/dfam39_consensus/line_models.dfam39.fa"),
    )
)
DEFAULT_BRIDGE_CACHE = SRC_DIR / "dfam39_bridge.json"
BLASTN_BIN = os.environ.get("BLASTN_BIN", "")
MAKEBLASTDB_BIN = os.environ.get("MAKEBLASTDB_BIN", "")


def _stem(submodel_name):
    for suf in ("_5end", "_orf2", "_3endX", "_3end"):
        if submodel_name.endswith(suf):
            return submodel_name[: -len(suf)]
    return submodel_name


def build_dfam_bridge(fasta_path=DEFAULT_DFAM_FASTA, out_json=DEFAULT_BRIDGE_CACHE):
    """Run all-vs-all plus-strand BLASTN on Dfam LINE consensus FASTA and save bridge JSON."""
    fasta_path = Path(fasta_path)
    assert fasta_path.is_file(), f"Dfam FASTA not found: {fasta_path}"
    blastn = BLASTN_BIN if (BLASTN_BIN and Path(BLASTN_BIN).is_file()) else (shutil.which("blastn") or "blastn")
    mkdb = MAKEBLASTDB_BIN if (MAKEBLASTDB_BIN and Path(MAKEBLASTDB_BIN).is_file()) else (shutil.which("makeblastdb") or "makeblastdb")

    # Parse sequence lengths
    seq_lens = {}
    cur = None
    for line in fasta_path.read_text().splitlines():
        if line.startswith(">"):
            cur = line[1:].split()[0]
            seq_lens[cur] = 0
        elif cur:
            seq_lens[cur] += len(line.strip())

    with tempfile.TemporaryDirectory() as td:
        local_fa = Path(td) / "dfam_in.fa"
        shutil.copy2(fasta_path, local_fa)
        db = str(Path(td) / "dfam_line")
        subprocess.run(
            [mkdb, "-in", str(local_fa), "-dbtype", "nucl", "-out", db],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        )
        out = subprocess.check_output(
            [
                blastn, "-query", str(local_fa), "-db", db, "-strand", "plus",
                "-task", "blastn", "-evalue", "1e-8", "-max_target_seqs", "300",
                "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send bitscore",
            ],
            text=True,
        )

    # Best HSP per ordered submodel pair (q, s)
    sub_edges = {}
    for ln in out.splitlines():
        if not ln.strip():
            continue
        q, s, pid_s, alen_s, qs_s, qe_s, ss_s, se_s, bs_s = ln.split("\t")
        if q == s:
            continue
        pid, alen, qs, qe, ss, se, bs = (
            float(pid_s), int(alen_s), int(qs_s), int(qe_s), int(ss_s), int(se_s), float(bs_s),
        )
        if alen < 80 or pid < 68.0:
            continue
        key = (q, s)
        prev = sub_edges.get(key)
        if prev is None or bs > prev["bitscore"]:
            sub_edges[key] = dict(
                pident=round(pid, 2), length=alen,
                qstart=qs, qend=qe, sstart=ss, send=se,
                offset=ss - qs, bitscore=round(bs, 1),
            )

    # Build model-level homology graph directly from aligned submodels + 1-hop ORF2 bridges.
    # Two canonical models (e.g. L1PA16 and L1P4, or L1M1 and L1MA3) are directly bridged if:
    #   (a) any submodel of A aligns directly to any submodel of B (pident >= 74%, len >= 100), OR
    #   (b) both A and B align strongly (pident >= 80%, len >= 120) to the SAME shared ORF2/5end/3end submodel.
    subs_by_stem = defaultdict(list)
    for name in seq_lens:
        subs_by_stem[_stem(name)].append(name)

    model_direct = defaultdict(dict)
    for (q, s), h in sub_edges.items():
        if h["pident"] >= 74.0 and h["length"] >= 100:
            mq, ms = _stem(q), _stem(s)
            if mq != ms:
                cur_p = model_direct[mq].get(ms, 0.0)
                if h["pident"] > cur_p:
                    model_direct[mq][ms] = h["pident"]
                cur_p2 = model_direct[ms].get(mq, 0.0)
                if h["pident"] > cur_p2:
                    model_direct[ms][mq] = h["pident"]

    # 1-hop through shared ORF2 backbone (e.g. L1P1_orf2 links L1HS_5end/L1PA2_3end/L1PA6_3end;
    # L1P4_orf2 links L1PA10-17_3end; L1M1_orf2 links L1MA1-4_3end).
    orf2_neighbors = defaultdict(list)
    for (q, s), h in sub_edges.items():
        if s.endswith("_orf2") and h["pident"] >= 80.0 and h["length"] >= 120:
            orf2_neighbors[s].append((_stem(q), h["pident"]))
    for orf2_name, nbrs in orf2_neighbors.items():
        m_orf2 = _stem(orf2_name)
        all_nbrs = [(m_orf2, 100.0)] + nbrs
        for i in range(len(all_nbrs)):
            ma, pa = all_nbrs[i]
            for j in range(i + 1, len(all_nbrs)):
                mb, pb = all_nbrs[j]
                if ma == mb:
                    continue
                eff_pid = round(min(pa, pb), 2)
                if eff_pid > model_direct[ma].get(mb, 0.0):
                    model_direct[ma][mb] = eff_pid
                if eff_pid > model_direct[mb].get(ma, 0.0):
                    model_direct[mb][ma] = eff_pid

    # Keep compact serializable payload:
    # - sub_lengths: {submodel: len}
    # - model_homology: {model_a: {model_b: max_pident}}
    # - sub_pairs: {"q|s": [pident, length, offset]} for high-confidence submodel pairs
    sub_pairs_compact = {
        f"{q}|{s}": [h["pident"], h["length"], h["offset"]]
        for (q, s), h in sub_edges.items()
        if h["pident"] >= 74.0 and h["length"] >= 100
    }
    payload = dict(
        source_fasta=fasta_path.name,
        n_sequences=len(seq_lens),
        n_sub_pairs=len(sub_pairs_compact),
        n_models=len(model_direct),
        sub_lengths=seq_lens,
        model_homology={k: dict(sorted(v.items())) for k, v in sorted(model_direct.items())},
        sub_pairs=sub_pairs_compact,
    )
    if out_json is not None:
        Path(out_json).write_text(json.dumps(payload, separators=(",", ":")) + "\n")
    return payload


class DfamBridge:
    """Fast lookup wrapper around pure-Dfam consensus self-alignment bridge."""

    def __init__(self, payload):
        self.sub_lengths = payload["sub_lengths"]
        self.model_homology = payload["model_homology"]
        self.sub_pairs = payload["sub_pairs"]

    @classmethod
    def load(cls, cache_path=DEFAULT_BRIDGE_CACHE, fasta_path=DEFAULT_DFAM_FASTA):
        cache_path = Path(cache_path)
        if cache_path.is_file():
            return cls(json.loads(cache_path.read_text()))
        return cls(build_dfam_bridge(fasta_path=fasta_path, out_json=cache_path))

    def homology_pident(self, model_a, model_b, subs_a=(), subs_b=()):
        """Return Dfam consensus alignment identity (%) linking (model_a, model_b), or 0.0."""
        if model_a == model_b:
            return 100.0
        best = self.model_homology.get(model_a, {}).get(model_b, 0.0)
        if subs_a and subs_b:
            if set(subs_a) & set(subs_b):
                best = max(best, 99.0)
            for sa in subs_a:
                for sb in subs_b:
                    if sa == sb:
                        best = max(best, 99.0)
                        continue
                    hit = self.sub_pairs.get(f"{sa}|{sb}") or self.sub_pairs.get(f"{sb}|{sa}")
                    if hit is not None and hit[0] > best:
                        best = hit[0]
        return best

    def models_homologous(self, model_a, model_b, subs_a=(), subs_b=(), min_pident=78.0):
        return self.homology_pident(model_a, model_b, subs_a, subs_b) >= min_pident


_CACHED_BRIDGE = None


def get_dfam_bridge():
    global _CACHED_BRIDGE
    if _CACHED_BRIDGE is None:
        _CACHED_BRIDGE = DfamBridge.load()
    return _CACHED_BRIDGE


if __name__ == "__main__":
    p = build_dfam_bridge()
    print(f"Built DfamBridge: {p['n_sequences']} seqs, {p['n_sub_pairs']} sub pairs, {p['n_models']} models")
