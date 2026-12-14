#!/bin/bash
#SBATCH --job-name=kcgm_pw_train
#SBATCH --partition=btrippe,hns,akundaje,owners
#SBATCH --requeue
#SBATCH -C "GPU_SKU:H100_SXM5|GPU_SKU:A100_SXM4|GPU_SKU:L40S|GPU_SKU:A100_PCIE"
#SBATCH -G 1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --array=0-1
#SBATCH --output=/scratch/users/diamant/smfnet_figwig/kcgm/pilot/pw_train_%A_%a.out
# Pathwise (flow ODE, 16 Euler steps, backprop through the last 2) training of the partial-r
# objective on the synthetic target (pair (1,3) tilted, beta 0.5), 128 reads per step, lr 1e-5,
# 300 steps; denoiser-KL weight 0 / 0.1 (2026-12-13). Eval: same ODE, 1024 reads, plus controls.
set -uo pipefail
LAMBDAS=(0 0.1); LAM=${LAMBDAS[$SLURM_ARRAY_TASK_ID]}
cd $HOME/repos/SMFNet_kcgm && git log -1 --oneline; git diff --stat | tail -1; hostname; nvidia-smi --query-gpu=name --format=csv,noheader
$SCRATCH/smfnet_figwig/kcgm/pilot_run.sh synth_pw_k2_lr1e-5_kl$LAM --kernel corr --estimator pathwise --backprop-steps 2 \
  --params all --eta 1.0 --reads 128 --steps 16 --chunk 32 --lr 1e-5 --lambd $LAM --kl-steps 2 --epochs 300 \
  --eval-every 50 --eval-reads 1024 --eval-eta 0 --eval-steps 16 --synthetic-pair 1 3 --synthetic-beta 0.5 --print-every 10
echo "=== done $(date)"
