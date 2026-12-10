#!/bin/bash
cd /scratch/users/diamant/smfnet_figwig
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0 PYTHONPATH=$HOME/repos/SMFNet_flowmatching_runs3/src
G=/scratch/users/diamant/fiberseq/GM12878
mkdir -p eval16_pairs/efficiency
pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml python recipe/pairs_efficiency.py eval16_pairs/efficiency/eff long_range/cre_pairs_val/cre_pairs.tsv $G/figwig $G/inputs/ENCFF614SMH.bed.gz /scratch/groups/btrippe/ndiamant/fiberseq/GM12878/candidates.bed masked_e25=eval16_pairs/samples_masked_e25/samples.h5 flow_e25=eval16_pairs/samples_flow_e25/samples.h5
