#!/bin/bash
#SBATCH --job-name=smfnet_nbcal
#SBATCH --partition=owners
#SBATCH --requeue
#SBATCH -C GPU_SKU:H100_SXM5
#SBATCH -G 1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/users/diamant/smfnet_figwig/calibration/nbcal_%A_%a.out
# Neighbour calibration and inpainting (neighbour_calibration.py) on Fiber-seq val regions, one
# checkpoint per array task: run A e125 (held at peak LR), anneal25 e25 (branched off run A e100),
# original e100 and e400, masked recipe e100. REGIONS (default 2000) from the environment.
set -uo pipefail
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache PYTHONFAULTHANDLER=1 CONDA_OVERRIDE_CUDA=12.0
export NUMBA_CACHE_DIR=${L_SCRATCH:-/tmp}/numba_cache_${SLURM_JOB_ID}
export PYTHONPATH=$HOME/repos/SMFNet_unet_figwig_train2/src  # detached at 2429897
git -C $HOME/repos/SMFNet_unet_figwig_train2 log -1 --oneline; hostname
M=/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated
CK=("runA_e125=${M}_lrfloor085/periodic/epoch124.ckpt" "anneal25_e25=${M}_branchA100_anneal25/periodic/epoch24.ckpt"
    "original_e100=$M/periodic/epoch99.ckpt" "original_e400=$M/periodic/epoch399.ckpt"
    "recipe_e100=${M}_recipe_floor85_100ep/periodic/epoch99.ckpt")
SPEC=${CK[$SLURM_ARRAY_TASK_ID]}; NAME=${SPEC%%=*}; REGIONS=${REGIONS:-2000}
D=$SCRATCH/smfnet_figwig/calibration
pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml python $D/neighbour_calibration.py \
    --out $D/nbcal_${NAME}_r${REGIONS}.tsv --regions $REGIONS "$SPEC" || echo "FAILED"
echo "=== done $(date)"
