#!/bin/bash
# kCGM single-region pilot runs on the interactive L40S (code: ~/repos/SMFNet_kcgm, branch nd_kcgm).
# Usage: pilot_run.sh NAME [extra kcgm_pilot.py train args]
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
export PYTHONPATH=$HOME/repos/SMFNet_kcgm/src PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
P="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
R=$SCRATCH/smfnet_figwig
CK=/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095_flow/periodic/epoch24.ckpt
NAME=$1; shift
cd $HOME/repos/SMFNet_kcgm && git log -1 --oneline
$P python scripts/kcgm_pilot.py train --checkpoint $CK \
  --samples $R/eval16_pairs_train/samples_flow_e25/samples.h5 --pairs $R/long_range/cre_pairs_train1218/cre_pairs.tsv \
  --region chr12:89846910-89865408 --control chr12:64608304-64626802 \
  --control-samples $R/eval16_pairs/samples_flow_e25/samples.h5 --control-pairs $R/long_range/cre_pairs_val/cre_pairs.tsv \
  --control-val chr8:98719150-98737648 --out $R/kcgm/pilot/$NAME --chunk 64 "$@" 2>&1 | grep --line-buffered -v "Warn\|weights_only\|warn"
