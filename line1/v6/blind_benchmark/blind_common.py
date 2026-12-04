"""The fixed benchmark scope and shared benchmark inputs."""
import os
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
V6=HERE.parent
PILOT=V6.parent
ROOT=Path(os.environ.get("JOINTER_DATA_ROOT", str(PILOT.parent)))
sys.path.insert(0,str(V6))
from engine_v6 import v3
from failure_funnel import read_tsv, write_tsv

CHROMS=tuple(f"chr{i}" for i in (2,4,6,8,10,12,14,16))
FOLD={chrom:"A" if int(chrom[3:])%4==2 else "B" for chrom in CHROMS}
LINE=ROOT/"line_domain_pilot"
OUTER=ROOT/"rm426_run/merged"
RAW={"rm418":LINE/"results/GRCh38.primary_assembly.genome.fa.out",
     "rm426":OUTER/"GRCh38.primary_assembly.genome.fa.out"}
SUBMODELS=LINE/"results/line_rows_submodel.tsv"
PM39=LINE/"resources/repeatmasker_4.1.8/RepeatAnnotationData.4.1.8.pm"
PM40=LINE/"resources/repeatmasker_lineHash/RepeatAnnotationData.master.pm"
DFAM40=LINE/"resources/dfam_releases/4.0"
DOMAIN=ROOT/"line_domain_phase2/results/domains_nobias/best_per_fragment.tsv"
ONE=PILOT/"comparators/Onecodetofindthemall"
METHODS=("v6","v3","one_code","rm_id","rm_id_strand")

def stage(version):
    assert version in RAW
    return HERE/"staged"/version

def output(version, method, chrom):
    assert chrom in CHROMS
    return HERE/"partitions"/version/method/chrom

def load_stage(version,chrom):
    assert chrom in CHROMS
    v3.HERE=stage(version)
    return v3.read_set(chrom)
