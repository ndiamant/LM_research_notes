#!/bin/bash
# CRE pair tables for the remaining training chromosomes (2026-12-17), for the supervised "is coupling
# predictable from sequence" test: same builder and settings as cre_pairs_train1218 (active candidates,
# 2-15 kb, >= 50 spanning molecules, partial r given level + efficiency, split halves). Four groups in
# parallel; chr12/chr18 exist already. Never the test chromosomes (chr1, chr3, chr6) or val (chr8, chr20).
set -uo pipefail
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
export NUMBA_CACHE_DIR=/tmp/numba_cache_pairs
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
CODE=$HOME/repos/SMFNet_flowmatching_runs3; export PYTHONPATH=$CODE/src
R=$SCRATCH/smfnet_figwig; F=$SCRATCH/fiberseq/GM12878
cd $CODE
build() {
  PT=$R/long_range/cre_pairs_trainall_$1
  [ -f $PT/cre_pairs.tsv ] || $PIXI python scripts/build_cre_pairs.py hydra.run.dir=$PT figwig_dir=$F/figwig \
      efficiency_dir=$F/efficiency elements_bed=/scratch/groups/btrippe/ndiamant/fiberseq/GM12878/candidates.bed \
      "chromosomes=[$2]" > $PT.out 2>&1
  echo "=== $1 exit $? $(date)"
}
echo "=== start $(date)"
build g1 chr2,chr13,chr19,chr22 &
build g2 chr4,chr7,chr16,chr21 &
build g3 chr5,chr9,chr14,chr17 &
build g4 chr10,chr11,chr15,chrX &
wait
echo "=== done $(date)"
