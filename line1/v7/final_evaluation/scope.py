"""Select one preregistered evaluation block without modifying any v6 module on disk."""
from pathlib import Path
import json
import sys

HERE=Path(__file__).resolve().parent
V7=HERE.parent
PILOT=V7.parent
V6=PILOT/"v6"
BASE=V6/"blind_benchmark"
sys.path.insert(0,str(V7))
from dev_scope import ROOT,v3

SCOPE_FILE=V7/"frozen_v7"/"SCOPE.json"
BLOCKS=("chrX_blind","post_v6_reuse")
METHODS=("v7","v6","one_code","rm_id","rm_id_strand")

def configure(block):
    assert block in BLOCKS and (V7/"frozen_v7.sha256").is_file()
    record=json.loads(SCOPE_FILE.read_text())[block]
    chroms=tuple(record["chromosomes"])
    if block=="post_v6_reuse":
        assert (HERE/"chrX_blind"/"COMPLETE").is_file(),"The strictly blind block must finish first"
    import blind_common as common
    # Importing the archived common module only defines paths.
    archived=common.HERE
    dest=HERE/block
    destination=dest if block=="chrX_blind" else archived
    guard=set(chroms)
    def stage(version):
        assert version in common.RAW
        return destination/"staged"/version
    def output(version,method,chrom):
        assert chrom in guard and method in METHODS
        owner=archived if block=="post_v6_reuse" and method!="v7" else dest
        return owner/"partitions"/version/method/chrom
    def load_stage(version,chrom):
        assert chrom in guard
        v3.HERE=stage(version)
        return v3.read_set(chrom)
    common.HERE=dest
    common.CHROMS=chroms
    common.FOLD=record["fold"]
    common.METHODS=METHODS
    common.stage=stage
    common.output=output
    common.load_stage=load_stage
    (dest/"logs").mkdir(exist_ok=True)
    (dest/"results").mkdir(exist_ok=True)
    return common

sys.path.insert(0,str(BASE))
