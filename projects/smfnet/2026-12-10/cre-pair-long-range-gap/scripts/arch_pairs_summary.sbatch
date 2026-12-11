#!/bin/bash
#SBATCH --job-name=arch_pairs_summary
#SBATCH --partition=normal,hns,akundaje,owners
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/users/diamant/smfnet_figwig/recipe/arch_pairs_summary.txt
# pairs_compare.py on the val and train pair-dense windows: base (A) vs attn4 / coarse_dil (B), and, for
# context, the base vs the current flow e25 (a different recipe: no emission head, flow matching).
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
R=$SCRATCH/smfnet_figwig
grep -h "FAILED" $R/recipe/arch_pairs_*_*.out
t() { echo $1/long16_arch_$2_e25_pairs_arch_$2_e25.tsv; }
for SPLIT in val train; do
  case $SPLIT in val) O=$R/eval16_pairs;; train) O=$R/eval16_pairs_train;; esac
  for B in attn4 coarse_dil; do
    echo; echo "######## $SPLIT: base (A) vs $B (B)"
    $PIXI python $R/recipe/pairs_compare.py $(t $O base) $(t $O $B) 512
  done
  echo; echo "######## $SPLIT: base (A) vs flow e25 (B), context only"
  $PIXI python $R/recipe/pairs_compare.py $(t $O base) $O/long16_pairs_pairs_flow_e25.tsv 512
  for N in base attn4 coarse_dil; do
    $PIXI python -c "import json, sys; d = next(iter(json.load(open(sys.argv[1])).values())); print(sys.argv[2], 'read-mean SD ratio', round(d['read_mean_sd_ratio_median'], 3), '| mean sampled partial r', round(d['pairs_mean_sampled_partial_r'], 4), 'observed', round(d['pairs_mean_observed_partial_r'], 4))" $O/long16_arch_${N}_e25.json $N
  done
done
