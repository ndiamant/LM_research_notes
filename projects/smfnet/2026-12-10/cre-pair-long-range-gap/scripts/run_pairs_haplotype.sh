#!/bin/bash
cd /scratch/users/diamant/smfnet_figwig
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0 PYTHONPATH=$HOME/repos/SMFNet_flowmatching_runs3/src
G=/scratch/users/diamant/fiberseq/GM12878
pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml python recipe/pairs_haplotype.py long_range/cre_pairs_val/cre_pairs.tsv $G/figwig $G/efficiency eval16_pairs/haplotype/pairs_haplotype.tsv
