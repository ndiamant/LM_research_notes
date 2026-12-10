#!/bin/bash
#SBATCH --job-name=sde16_sample
#SBATCH --partition=btrippe,hns,akundaje,owners
#SBATCH --requeue
#SBATCH -C "GPU_SKU:H100_SXM5|GPU_SKU:A100_SXM4"
#SBATCH -G 1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:30:00
#SBATCH --array=0-5
#SBATCH --output=/scratch/users/diamant/smfnet_figwig/eval16_sde/sample_%A_%a.out
# Samples for sde16_common.sh's task (about 35 min on an H100).
set -uo pipefail
source /scratch/users/diamant/smfnet_figwig/recipe/sde16_common.sh
cd $CODE && git log -1 --oneline; hostname; nvidia-smi --query-gpu=name --format=csv,noheader; echo "$WIN $TAG"
if [ -f $S/samples.h5 ] && ! complete $S/samples.h5; then rm -f $S/samples.h5; fi
[ -f $S/samples.h5 ] || eval $PIXI python scripts/sample.py hydra.run.dir=$S "checkpoint='$CKPT'" $DATA \
    regions.source=split regions.split=val sampling.reads_per_region=512 \
    sampling.reads_per_chunk=128 sampling.regions_per_batch=8 sampling.remask=$ETA
complete $S/samples.h5 || { echo "FAILED"; exit 1; }
echo "=== done $(date)"
