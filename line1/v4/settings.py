"""Development scope. Commands in this workspace accept only these chromosomes."""
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
V3 = HERE.parent
ROOT = Path(os.environ.get("JOINTER_DATA_ROOT", str(V3.parent)))
DEV = tuple(f"chr{i}" for i in (1,3,5,7,9,11,13,15,17,18,19,20,21,22))
SMOKE = ("chr21","chr22")
FOLDS = {
    "A": ("chr1","chr5","chr9","chr13","chr17","chr20","chr22"),
    "B": ("chr3","chr7","chr11","chr15","chr18","chr19","chr21"),
}
FOLD_OF = {chrom:fold for fold,chroms in FOLDS.items() for chrom in chroms}
assert tuple(sorted(FOLD_OF)) == tuple(sorted(DEV)) and len(DEV) == 14
