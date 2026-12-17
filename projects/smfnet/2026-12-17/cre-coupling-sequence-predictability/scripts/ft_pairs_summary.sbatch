#!/bin/bash
#SBATCH --job-name=ft_pairs_summary
#SBATCH --partition=normal,hns,akundaje,owners
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/users/diamant/smfnet_figwig/recipe/ft_pairs_summary.txt
# pairs_compare.py on the val and train pair-dense windows: the control fine-tune (A) vs the partner-only
# fine-tune (B), the key comparison; and flow e25 (A) vs each fine-tune (B).
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
R=$SCRATCH/smfnet_figwig
grep -h "FAILED" $R/recipe/ft_pairs_*_*.out
t() { echo $1/long16_ft_$2_pairs_ft_$2.tsv; }
for SPLIT in val train; do
  case $SPLIT in val) O=$R/eval16_pairs;; train) O=$R/eval16_pairs_train;; esac
  echo; echo "######## $SPLIT: control fine-tune (A) vs partner-only fine-tune (B)"
  $PIXI python $R/recipe/pairs_compare.py $(t $O control) $(t $O partner) 512
  for M in control partner; do
    echo; echo "######## $SPLIT: flow e25 (A) vs $M fine-tune (B)"
    $PIXI python $R/recipe/pairs_compare.py $O/long16_pairs_pairs_flow_e25.tsv $(t $O $M) 512
    $PIXI python -c "import json, sys; d = next(iter(json.load(open(sys.argv[1])).values())); print(sys.argv[2], 'read-mean SD ratio', round(d['read_mean_sd_ratio_median'], 3), '| mean sampled partial r', round(d['pairs_mean_sampled_partial_r'], 4), 'observed', round(d['pairs_mean_observed_partial_r'], 4))" $O/long16_ft_$M.json $M
  done
done
