"""Development-only routing. Frozen and benchmark paths are read-only imports."""
import os
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
PILOT=HERE.parent
V6=PILOT/"v6"
V5=PILOT/"v5"
ROOT=Path(os.environ.get("JOINTER_DATA_ROOT", str(PILOT.parent)))
sys.path.insert(0,str(V6))
from engine_v6 import v3
from settings import DEV, FOLD_OF
from engine import read_input
from failure_funnel import read_tsv,write_tsv

EXPECTED=tuple(f"chr{i}" for i in (1,3,5,7,9,11,13,15,17,18,19,20,21,22))
assert tuple(DEV)==EXPECTED
OUT=HERE/"diagnostics"
PARTITIONS=V6/"results"/"both"

def align_path(chrom):
    assert chrom in EXPECTED
    base=ROOT/"RM_align_2_1"
    folder=base/"census_chr21_v2_7116226" if chrom=="chr21" else base/"alias_census_v2"/chrom
    return folder/"unmodified"/"GRCh38.primary_assembly.genome.fa.align.gz"
