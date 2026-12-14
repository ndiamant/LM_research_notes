#!/bin/bash
#SBATCH --job-name=kcgm_desc_rep
#SBATCH --partition=btrippe,hns,akundaje,owners
#SBATCH --requeue
#SBATCH -C "GPU_SKU:H100_SXM5|GPU_SKU:A100_SXM4|GPU_SKU:L40S|GPU_SKU:A100_PCIE"
#SBATCH -G 1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --array=0-5
#SBATCH --output=/scratch/users/diamant/smfnet_figwig/kcgm/pilot/desc_rep_%A_%a.out
# Per-replicate descent check (2026-12-13): held-out change of the objective along each single 128-read
# gradient (alpha 0.01, 0.03), for REINFORCE, full and K=2 pathwise, real and synthetic target. Task map below.
# (Original header:) Pathwise (ODE, 16 Euler steps) vs REINFORCE gradients of the LOO/partial-r correlation objective
# (2026-12-13): SNR over 16 replicates of 128 reads and a held-out descent check along the mean
# gradient (1024 fixed reads, vs a random direction). Tasks 0-3 real target, 4-7 synthetic (pair
# (1,3) tilted, beta 0.5), backprop through the last K = all, 1, 2, 4 steps; 8-9 REINFORCE eta 1.
set -uo pipefail
i=$SLURM_ARRAY_TASK_ID; MAP=(0 2 8 4 6 9); i=${MAP[$i]}
SYN=""; [ $(( (i < 8 && i >= 4) || i == 9 )) -eq 1 ] && SYN="--synthetic-pair 1 3 --synthetic-beta 0.5 --eta 1.0"
if [ $i -lt 8 ]; then KS=(all 1 2 4); K=${KS[$((i % 4))]}; TAG=pw_k$K
  EST="--estimator pathwise --etas 0"; [ $K != all ] && EST="$EST --backprop-steps $K"
else TAG=score_eta1; EST="--estimator score --etas 1.0"; fi
[ -n "$SYN" ] && TAG=syn_$TAG || TAG=real_$TAG
K_=$SCRATCH/smfnet_figwig/kcgm; L=$K_/pilot; R=$SCRATCH/smfnet_figwig
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
export PYTHONPATH=$HOME/repos/SMFNet_kcgm/src PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
P="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
CK=/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095_flow/periodic/epoch24.ckpt
cd $HOME/repos/SMFNet_kcgm && git log -1 --oneline; git diff --stat | tail -1; hostname; nvidia-smi --query-gpu=name --format=csv,noheader; echo "task $i: $TAG"
$P python scripts/kcgm_pilot.py snr --checkpoint $CK --samples $R/eval16_pairs_train/samples_flow_e25/samples.h5 \
  --pairs $R/long_range/cre_pairs_train1218/cre_pairs.tsv --region chr12:89846910-89865408 --out $L/descrep_$TAG \
  --kernels corr $EST $SYN --descent-per-rep --reads 128 --steps 16 --chunk 32 --reps 16 2>&1 | grep --line-buffered -v "Warn\|weights_only\|warn"
echo "=== done $(date)"
