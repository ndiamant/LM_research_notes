#!/bin/bash
#SBATCH --job-name=kcgm_bench
#SBATCH --partition=btrippe,hns,akundaje,owners
#SBATCH --requeue
#SBATCH -C "GPU_SKU:H100_SXM5|GPU_SKU:A100_SXM4"
#SBATCH -G 1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:30:00
#SBATCH --array=0-2
#SBATCH --output=/scratch/users/diamant/smfnet_figwig/kcgm/bench/%x_%A_%a.out
# Val CRE-pair benchmark of a kCGM fine-tuned checkpoint (2026-12-13), identical to the seed analysis
# (seeds_sample.sbatch: ODE 32 steps, 512 reads, pair-dense val windows) so runs pair by seed with
# kcgm/seeds/long16_seed{1,2,3}. Usage: sbatch --export=ALL,FT_CKPT=...,NAME=... transfer_bench.sbatch
set -uo pipefail
source /scratch/users/diamant/smfnet_figwig/kcgm/seeds_common.sh
CKPT=$FT_CKPT; OUT=$R/kcgm/bench; S=$OUT/samples_${NAME}_seed$SEED
cd $CODE && git log -1 --oneline; hostname; nvidia-smi --query-gpu=name --format=csv,noheader; echo "$NAME seed $SEED: $CKPT"
if [ -f $S/samples.h5 ] && ! complete $S/samples.h5; then rm -f $S/samples.h5; fi
[ -f $S/samples.h5 ] || eval $PIXI python scripts/sample.py hydra.run.dir=$S "checkpoint='$CKPT'" $DATA \
    regions.source=split regions.split=val sampling.reads_per_region=512 \
    sampling.reads_per_chunk=128 sampling.regions_per_batch=8 sampling.seed=$SEED
complete $S/samples.h5 || { echo "FAILED"; exit 1; }
$PIXI python $R/recipe/long16.py $OUT/long16_${NAME}_seed$SEED.json $R/long_range/cre_pairs_val/cre_pairs.tsv ${NAME}_seed$SEED=$S/samples.h5
echo "=== done $(date)"
