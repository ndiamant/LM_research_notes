#!/bin/bash
#SBATCH --job-name=kcgm_fm_diag
#SBATCH --partition=btrippe,hns,akundaje,owners
#SBATCH --requeue
#SBATCH -C "GPU_SKU:H100_SXM5|GPU_SKU:A100_SXM4|GPU_SKU:L40S|GPU_SKU:A100_PCIE"
#SBATCH -G 1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --array=0-1
#SBATCH --output=/scratch/users/diamant/smfnet_figwig/kcgm/pilot/fm_diag_%A_%a.out
# Weighted flow-matching (small-step MD-FM) estimator of the partial-r objective (2026-12-13): SNR over
# 16 replicates of 128 reads (ODE sampler, 4 (t, noise) draws per read), mean-gradient and per-replicate
# held-out descent checks. Task 0 real target, 1 synthetic (pair (1,3) tilted, beta 0.5).
set -uo pipefail
i=$SLURM_ARRAY_TASK_ID
SYN=""; TAG=real_fm; [ $i -eq 1 ] && SYN="--synthetic-pair 1 3 --synthetic-beta 0.5 --eta 1.0" && TAG=syn_fm
L=$SCRATCH/smfnet_figwig/kcgm/pilot; R=$SCRATCH/smfnet_figwig
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
export PYTHONPATH=$HOME/repos/SMFNet_kcgm/src PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
P="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
CK=/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095_flow/periodic/epoch24.ckpt
cd $HOME/repos/SMFNet_kcgm && git log -1 --oneline; git diff --stat | tail -1; hostname; nvidia-smi --query-gpu=name --format=csv,noheader; echo "task $i: $TAG"
$P python scripts/kcgm_pilot.py snr --checkpoint $CK --samples $R/eval16_pairs_train/samples_flow_e25/samples.h5 \
  --pairs $R/long_range/cre_pairs_train1218/cre_pairs.tsv --region chr12:89846910-89865408 --out $L/descrep_$TAG \
  --kernels corr --estimator fm --fm-draws 4 --etas 0 $SYN --descent-check --descent-per-rep --reads 128 --steps 16 --chunk 32 --reps 16 \
  2>&1 | grep --line-buffered -v "Warn\|weights_only\|warn"
echo "=== done $(date)"
