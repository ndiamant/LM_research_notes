#!/bin/bash
#SBATCH --job-name=cardioid_val_metrics
#SBATCH --partition=hns,normal,owners
#SBATCH --requeue
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --array=0-2
#SBATCH --output=/scratch/users/diamant/smfnet_condition/eval_v1/logs/metrics_%A_%a.out
# Standard metrics.py scoring of the 3 val sample sets (uncond, cond0_father, cond1_proband).
set -uo pipefail

export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH
export PIXI_CACHE_DIR=$SCRATCH/pixi-cache
export CONDA_OVERRIDE_CUDA=12.0
export PYTHONFAULTHANDLER=1
export NUMBA_CACHE_DIR=${L_SCRATCH:-/tmp}/numba_cache_${SLURM_JOB_ID}

PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
CODE=$SCRATCH/src/SMFNet_condition_train1
cd "$CODE"
hostname
export PYTHONPATH=$CODE/src

TAGS=(uncond cond0_father cond1_proband)
TAG=${TAGS[$SLURM_ARRAY_TASK_ID]}

R=/scratch/users/diamant/smf_models/cardioid_002_cond_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep
BASE=$R/eval_val_2000_e97
SAMPLES=$BASE/samples_$TAG/samples.h5
OUT=$BASE/metrics_$TAG
mkdir -p "$OUT"

echo "=== metrics $TAG ($SAMPLES) -> $OUT $(date)"
$PIXI python scripts/metrics.py \
  hydra.run.dir="$OUT" \
  samples_path="$SAMPLES" \
  metrics.num_workers=8 \
  plot.enabled=true
echo "=== done $TAG $(date)"
