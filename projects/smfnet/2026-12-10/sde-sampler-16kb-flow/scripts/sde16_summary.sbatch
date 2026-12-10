#!/bin/bash
#SBATCH --job-name=sde16_summary
#SBATCH --partition=normal,hns,akundaje,owners
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/users/diamant/smfnet_figwig/eval16_sde/summary.txt
# summarize_sde16.py after sde16_score.sbatch (eta 0.25 / 0.5 / 1.0 vs the ODE).
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
grep -h "FAILED" /scratch/users/diamant/smfnet_figwig/eval16_sde/*.out
pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml python /scratch/users/diamant/smfnet_figwig/recipe/summarize_sde16.py
