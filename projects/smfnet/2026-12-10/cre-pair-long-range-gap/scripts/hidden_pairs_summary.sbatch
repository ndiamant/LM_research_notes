#!/bin/bash
#SBATCH --job-name=hidden_pairs_summary
#SBATCH --partition=normal,hns,akundaje,owners
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/users/diamant/smfnet_figwig/recipe/hidden_pairs_summary.txt
# pairs_compare.py: flow e25 (A) vs each hidden-span run (B), on the val and train pair-dense windows.
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
R=$SCRATCH/smfnet_figwig
grep -h "FAILED" $R/recipe/hidden_pairs_*_*.out
for SPLIT in val train; do
  case $SPLIT in val) O=$R/eval16_pairs; A=$O/long16_pairs_pairs_flow_e25.tsv;; train) O=$R/eval16_pairs_train; A=$O/long16_pairs_pairs_flow_e25.tsv;; esac
  for W in 1 8; do
    echo; echo "######## $SPLIT: flow e25 (A) vs hidden w$W (B)"
    $PIXI python $R/recipe/pairs_compare.py $A $O/long16_hidden_w${W}_e25_pairs_hidden_w${W}_e25.tsv 512
    $PIXI python -c "import json, sys; d = next(iter(json.load(open(sys.argv[1])).values())); print('read-mean SD ratio', round(d['read_mean_sd_ratio_median'], 3), '| mean sampled partial r', round(d['pairs_mean_sampled_partial_r'], 4), 'observed', round(d['pairs_mean_observed_partial_r'], 4))" $O/long16_hidden_w${W}_e25.json
  done
done
