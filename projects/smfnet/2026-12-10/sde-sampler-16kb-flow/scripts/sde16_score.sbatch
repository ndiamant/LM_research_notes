#!/bin/bash
#SBATCH --job-name=sde16_score
#SBATCH --partition=normal,hns,akundaje,owners
#SBATCH --requeue
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --array=0-5
#SBATCH --output=/scratch/users/diamant/smfnet_figwig/eval16_sde/score_%A_%a.out
# CPU scoring of sde16_sample.sbatch's task, as the eta = 0 baseline was scored:
# standard windows: metrics.py, cropped 2 kb residual metrics, long16.py, binned_cov.py (100 bp);
# pair-dense windows: long16.py with the per-pair table (for pairs_compare.py).
set -uo pipefail
source /scratch/users/diamant/smfnet_figwig/recipe/sde16_common.sh
cd $CODE && hostname; echo "$WIN $TAG"
H=$S/samples.h5
if [ $WIN = std ]; then
  [ -f $OUT/metrics_$TAG/metrics_summary.tsv ] || $PIXI python scripts/metrics.py hydra.run.dir=$OUT/metrics_$TAG \
      samples_path=$H metrics.num_workers=8 metrics.include_positional_baselines=false \
      metrics.include_flank_baselines=false || echo "FAILED metrics"
  C=$R/crop_compare
  $PIXI python $C/crop_compare.py $C/samples_2kb_epoch99/samples.h5 $H $OUT/cropped_$TAG.h5 \
    && $PIXI python $R/residual/residual_scan.py m16_cropped_$TAG=$OUT/cropped_$TAG.h5 || echo "FAILED cropped"
  $PIXI python $R/recipe/long16.py $OUT/long16_std_$TAG.json $R/long_range/cre_pairs_val/cre_pairs.tsv $TAG=$H || echo "FAILED long16"
  $PIXI python $R/recipe/binned_cov.py $OUT/binned_cov_100_$TAG.tsv 100 $TAG=$H || echo "FAILED binned"
else
  $PIXI python $R/recipe/long16.py $OUT/long16_pairs_$TAG.json $R/long_range/cre_pairs_val/cre_pairs.tsv $TAG=$H || echo "FAILED long16"
fi
echo "=== done $(date)"
