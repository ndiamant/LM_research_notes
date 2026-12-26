#!/bin/bash
#SBATCH --job-name=ultima_1mb
#SBATCH --partition=btrippe,hns,stat,normal
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=3
#SBATCH --mem=12G
set -eo pipefail
module purge
module load devel pixi/0.53.0
export PIXI_CACHE_DIR="$SCRATCH/pixi-cache"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="$PWD/src:$PWD"
export RUN="${OAK%/*}/akundaje/marinovg/ENCODE4/Chromatin-nanopores/2026-11-25-NovoGene-Ultima-run"
export OUT="$1"
export PILOT="$SCRATCH/ultima_pilot.kE6sqx/merged"
manifest="$HOME/repos/SMFNet_unet_figwig/pyproject.toml"
echo "Job $SLURM_JOB_ID on $(hostname) at $(date -Is)"
cat "$OUT/commit.txt"
cmp pyproject.toml "$manifest"
cmp pixi.lock "$(dirname "$manifest")/pixi.lock"
pixi run --as-is --manifest-path "$manifest" /usr/bin/time -v -o "$OUT/time.txt" python data_preparation/ultima/convert.py \
 --bam-dir "$RUN" --reference "$GROUP_SCRATCH/ndiamant/reference/hg38.fa" \
 --region chr21:30000001-31000000 --max-lanes 4096 --out "$OUT/merged"
cat "$OUT/time.txt"
pixi run --as-is --manifest-path "$manifest" python "$OUT/check.py"
date -Is
