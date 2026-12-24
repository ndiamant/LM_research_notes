#!/bin/bash
#SBATCH --job-name=count_mbed
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=01:00:00
set -euo pipefail
CHROMS=(chr2L chr2R chr3L chr3R chr4 chrX)
CHROM=${CHROMS[$SLURM_ARRAY_TASK_ID]}
TABIX=/home/diamant/repos/SMFNet-chromsmf/.pixi/envs/default/bin/tabix
echo "$CHROM $($TABIX "$MBED" "$CHROM" | wc -l)"
