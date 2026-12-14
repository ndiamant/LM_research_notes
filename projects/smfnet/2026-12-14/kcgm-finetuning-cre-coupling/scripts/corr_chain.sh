#!/bin/bash
# LOO correlation objective (2026-12-13): gradient SNR vs pair-energy, then the synthetic coupling test.
K=$SCRATCH/smfnet_figwig/kcgm; L=$K/pilot; R=$SCRATCH/smfnet_figwig
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
export PYTHONPATH=$HOME/repos/SMFNet_kcgm/src PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
P="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
CK=/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095_flow/periodic/epoch24.ckpt
cd $HOME/repos/SMFNet_kcgm
$P python scripts/kcgm_pilot.py snr --checkpoint $CK --samples $R/eval16_pairs_train/samples_flow_e25/samples.h5 \
  --pairs $R/long_range/cre_pairs_train1218/cre_pairs.tsv --region chr12:89846910-89865408 --out $L/snr_corr \
  --kernels corr pair_energy --etas 1.0 --reads 64 --steps 16 --chunk 64 --reps 16 2>&1 | grep --line-buffered -v "Warn\|weights_only\|warn" > $L/snr_corr.log
$K/pilot_run.sh synth3_corr_lr1e-5_kl0.1 --kernel corr --params all --eta 1.0 --reads 128 --steps 16 --lr 1e-5 --lambd 0.1 \
  --epochs 200 --eval-every 50 --eval-reads 1024 --eval-eta 1.0 --synthetic-pair 1 3 --synthetic-beta 0.5 --print-every 10 > $L/synth3_corr_lr1e-5_kl0.1.log 2>&1
