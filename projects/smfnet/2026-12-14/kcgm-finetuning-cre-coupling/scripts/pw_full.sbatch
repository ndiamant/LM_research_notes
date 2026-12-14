#!/bin/bash
#SBATCH --job-name=kcgm_pw_full
#SBATCH --partition=btrippe,hns,akundaje,owners
#SBATCH --requeue
#SBATCH -C "GPU_SKU:H100_SXM5|GPU_SKU:A100_SXM4|GPU_SKU:L40S|GPU_SKU:A100_PCIE"
#SBATCH -G 1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --array=0-1
#SBATCH --output=/scratch/users/diamant/smfnet_figwig/kcgm/pilot/pw_full_%A_%a.out
# Full-backprop pathwise (flow ODE, 16 Euler steps, all steps) training of the partial-r
# objective on the synthetic target (pair (1,3) tilted, beta 0.5), 128 reads per step,
# 300 steps; lr 3e-6 / 1e-5, no KL (2026-12-13). Eval: same ODE, 1024 reads, plus controls.
set -uo pipefail
LRS=(3e-6 1e-5); LR=${LRS[$SLURM_ARRAY_TASK_ID]}
cd $HOME/repos/SMFNet_kcgm && git log -1 --oneline; git diff --stat | tail -1; hostname; nvidia-smi --query-gpu=name --format=csv,noheader
$SCRATCH/smfnet_figwig/kcgm/pilot_run.sh synth_pw_full_lr${LR}_kl0 --kernel corr --estimator pathwise \
  --params all --eta 1.0 --reads 128 --steps 16 --chunk 32 --lr $LR --lambd 0 --kl-steps 2 --epochs 300 \
  --eval-every 50 --eval-reads 1024 --eval-eta 0 --eval-steps 16 --synthetic-pair 1 3 --synthetic-beta 0.5 --print-every 10
echo "=== done $(date)"
