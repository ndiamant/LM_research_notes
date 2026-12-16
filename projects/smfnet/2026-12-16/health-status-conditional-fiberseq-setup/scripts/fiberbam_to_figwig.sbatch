#!/bin/bash
#SBATCH -J fiberbam_to_figwig
#SBATCH --requeue
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32GB
#SBATCH -p owners,normal,akundaje,stat,hns
#SBATCH --array=0-23
# Fiber-seq BAM -> lane-packed figwig (<chrom>.fw + <chrom>.molecules.npz), one chromosome per
# array task (chr1-22, chrX, chrY), written straight from the BAM (fiberbam_to_calls.py --out .fw).
# No region filter: the region BED is whole chromosomes, so every read with >= 500 aligned bp
# passing MAPQ/flag filters is kept; training windows are chosen later (figwig_windows.py). owners can preempt; --requeue
# restarts the task, which overwrites that chromosome atomically.
# Usage: SAMPLE=002_1 sbatch -o $SCRATCH/fiberseq/health/logs/%x_002_1_%A_%a.log fiberbam_to_figwig.sbatch
set -euo pipefail
: "${SAMPLE:?set SAMPLE, e.g. 002_1}"
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH
export PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
export NUMBA_CACHE_DIR=${L_SCRATCH_JOB:-${TMPDIR:-/tmp}}/numba_cache
CODE=${CODE:-$HOME/repos/SMFNet_unet_figwig}
BAM=/scratch/users/jrico/fiberseq_bams/$SAMPLE.reheadered.GRCh38.haplotagged.bam
REGIONS=$SCRATCH/fiberseq/health/hg38_chroms.bed  
FASTA=/scratch/groups/btrippe/ndiamant/reference/hg38.fa
OUT=$SCRATCH/fiberseq/$SAMPLE/figwig
CHROMS=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 \
        chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY)
CHROM=${CHROMS[$SLURM_ARRAY_TASK_ID]}
run() { pixi run --frozen --manifest-path "$HOME/repos/SMFNet_unet_figwig/pyproject.toml" "$@"; }
mkdir -p "$OUT"
echo "=== $SAMPLE $CHROM $(date) $(hostname) code=$(git -C $CODE rev-parse --short HEAD) ==="
run samtools quickcheck -v "$BAM"
run python "$CODE/data_preparation/fiberseq/fiberbam_to_calls.py" \
    --bam "$BAM" --regions "$REGIONS" --fasta "$FASTA" --chrom "$CHROM" \
    --threads "$SLURM_CPUS_PER_TASK" --out "$OUT/$CHROM.fw"
echo "DONE $SAMPLE $CHROM $(date)"
