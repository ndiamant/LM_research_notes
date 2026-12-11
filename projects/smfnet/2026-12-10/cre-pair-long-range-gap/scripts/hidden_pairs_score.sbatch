#!/bin/bash
#SBATCH --job-name=hidden_pairs_score
#SBATCH --partition=normal,hns,akundaje,owners
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=01:30:00
#SBATCH --array=0-3
#SBATCH --output=/scratch/users/diamant/smfnet_figwig/recipe/hidden_pairs_score_%A_%a.out
# long16.py (per-pair sampled partial r, read-mean spread, decay) on hidden_pairs_sample.sbatch's task.
set -uo pipefail
source /scratch/users/diamant/smfnet_figwig/recipe/hidden_pairs_common.sh
cd $CODE && hostname; echo "$SPLIT $TAG"
$PIXI python $R/recipe/long16.py $OUT/long16_$TAG.json $PAIRS $TAG=$S/samples.h5 || echo "FAILED long16"
echo "=== done $(date)"
