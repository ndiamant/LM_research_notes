#!/bin/bash
#SBATCH --job-name=cardioid_val_sample
#SBATCH --partition=btrippe,hns
#SBATCH --requeue
#SBATCH -G 1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --array=0-2
#SBATCH --output=/scratch/users/diamant/smfnet_condition/eval_v1/logs/sample_%A_%a.out
# Standard val-split sampling (chr8, chr20; 2,000 regions, 1,024 reads/region) of the
# 100-epoch from-scratch conditional cardioid model (epoch97 best ckpt):
#   0: unconditional (sampling.condition=null)
#   1: father (sampling.condition=0, w=1.0)
#   2: proband (sampling.condition=1, w=1.0)
set -uo pipefail

export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH
export PIXI_CACHE_DIR=$SCRATCH/pixi-cache
export CONDA_OVERRIDE_CUDA=12.0
export PYTHONFAULTHANDLER=1
export NUMBA_CACHE_DIR=${L_SCRATCH:-/tmp}/numba_cache_${SLURM_JOB_ID}

PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
CODE=$SCRATCH/src/SMFNet_condition_train1
cd "$CODE"
git log -1 --oneline
hostname
nvidia-smi --query-gpu=name --format=csv,noheader
export PYTHONPATH=$CODE/src

TAGS=(uncond cond0_father cond1_proband)
CONDS=(null 0 1)
TAG=${TAGS[$SLURM_ARRAY_TASK_ID]}
COND=${CONDS[$SLURM_ARRAY_TASK_ID]}

R=/scratch/users/diamant/smf_models/cardioid_002_cond_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep
CKPT=$R/epoch97-step104370.ckpt
REG=$SCRATCH/smfnet_condition/regions_ci_v1
OUT=$R/eval_val_2000_e97/samples_$TAG
mkdir -p "$OUT"

complete() {
  $PIXI python -c "import h5py, sys; f = h5py.File(sys.argv[1]); assert len(f['regions']) == f.attrs['num_regions']" "$1" 2>/dev/null
}
if [ -f "$OUT/samples.h5" ] && ! complete "$OUT/samples.h5"; then
  mv "$OUT/samples.h5" "$OUT/samples.h5.partial_$(date +%s)"
fi

echo "=== sample $TAG (condition=$COND) -> $OUT $(date)"
[ -f "$OUT/samples.h5" ] || $PIXI python scripts/sample.py \
  hydra.run.dir="$OUT" \
  checkpoint="$CKPT" \
  data=figwig \
  data.cfg.fasta_path=/scratch/groups/btrippe/ndiamant/reference/hg38.fa \
  data.cfg.figwig_dir="$SCRATCH/fiberseq/002_3/figwig" \
  "data.cfg.condition_figwig_dirs=[$SCRATCH/fiberseq/002_1/figwig]" \
  data.cfg.regions_bed="$REG/kept_n10/kept_windows.bed" \
  data.cfg.assay_type=fiberseq_m6a \
  data.cfg.region_length=2114 \
  data.cfg.model_input_length=2048 \
  data.cfg.min_overlap=500 \
  data.cfg.min_spanning_molecules=32 \
  data.cfg.min_spanning_per_condition=10 \
  data.cfg.max_regions_per_split=2000 \
  "data.cfg.train_chrm=[chr2,chr4,chr5,chr7,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr21,chr22,chrX,chrY]" \
  "data.cfg.val_chrm=[chr8,chr20]" \
  "data.cfg.test_chrm=[chr1,chr3,chr6]" \
  regions.source=split \
  regions.split=val \
  sampling.condition="$COND" \
  sampling.regions_per_batch=64

complete "$OUT/samples.h5" || { echo "FAILED $TAG"; exit 1; }
echo "=== done $TAG $(date)"
