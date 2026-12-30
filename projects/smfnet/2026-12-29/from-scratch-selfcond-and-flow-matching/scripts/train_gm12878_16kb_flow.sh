#!/bin/bash
# GM12878 16 kb Flow Matching (25 ep floor85, NO annealing, NO span mask):
#   Usage: bash train_gm12878_16kb_flow.sh {nosc|sc} [SMOKE=1]
# Exact controlled single-variable counterpart of GM12878 Stage 1 (Masked no-SC & +SC):
#   - 50% multi-CRE pairs50, 1 Mb AG, clamped b_m FiLM (read_cond_features=2: [b_m, t]),
#     min_molecule_rate=0.02, floor85 25 ep (3,754 opt steps/ep via bs=16 x accum=2).
#   - Auto-evaluates ODE-32, ODE-64, SDE-64 (eta=0.5) on Val eval16_pairs (999 windows, R=512),
#     Train chr12+chr18 (ODE-32), and distribution-matching audit!
set -euo pipefail

MODE=${1:?usage: train_gm12878_16kb_flow.sh nosc|sc}
case "$MODE" in
  nosc)
    TAG=gm16_flow_nosc
    IN_CH=3
    SC_ARGS="model.cfg.self_conditioning=false"
    ;;
  sc)
    TAG=gm16_flow_sc
    IN_CH=5
    SC_ARGS="model.cfg.self_conditioning=true model.cfg.self_conditioning_prob=0.5"
    ;;
  *) echo "Unknown mode: $MODE (expected nosc or sc)"; exit 2 ;;
esac

export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH
export PIXI_CACHE_DIR=$SCRATCH/pixi-cache
export CONDA_OVERRIDE_CUDA=12.0
export PYTHONFAULTHANDLER=1
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export NUMBA_CACHE_DIR=${L_SCRATCH:-/tmp}/numba_cache_${SLURM_JOB_ID:-interactive}_${TAG}

PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
CODE=$SCRATCH/src/SMFNet_condition_train5
cd "$CODE"
git log -1 --oneline
hostname
nvidia-smi --query-gpu=name --format=csv,noheader
export PYTHONPATH=$CODE/src

M=/scratch/users/diamant/smf_models
F=/scratch/users/diamant/fiberseq/GM12878
FASTA=/scratch/groups/btrippe/ndiamant/reference/hg38.fa
LR_DIR=/scratch/users/diamant/alphagenome_1mb_hg38_bf16
BED=/scratch/users/diamant/smfnet_figwig/gm12878_cardioid_recipe/gm12878_pairs50_16kb_train_val.bed
WORK=/scratch/users/diamant/smfnet_figwig/gm12878_flow_matching
mkdir -p "$WORK"

N="GM12878_fiberseq_figwig_16kb_${TAG}_floor85_25ep"
R=$M/$N
LOG=$R.log
LIMITS=""
if [ "${SMOKE:-0}" = 1 ]; then
  R=$WORK/smoke_${TAG}
  rm -rf "$R" && mkdir -p "$R"
  LOG=$R/smoke.log
  export WANDB_MODE=disabled
  LIMITS="+trainer.limit_train_batches=10 +trainer.limit_val_batches=2 trainer.max_epochs=1"
else
  LIMITS="trainer.max_epochs=25 +trainer.limit_train_batches=7508"
fi

if [ ! -f "$R/periodic/epoch24.ckpt" ]; then
  RESUME=""
  if [ "${SMOKE:-0}" != 1 ] && [ -f "$R/last.ckpt" ]; then
    RESUME="ckpt_path=$R/last.ckpt"
    [ -d "$R/csv" ] && mv "$R/csv" "$R/csv_before_resume_$(date +%s)"
    echo "Resuming $N from $R/last.ckpt" | tee -a "$LOG"
  fi
  echo "=== Train GM12878 16kb $TAG (smoke=${SMOKE:-0}) $(date) ===" | tee -a "$LOG"
  $PIXI python scripts/train.py \
    hydra.run.dir="$R" \
    wandb_logger.save_dir=/scratch/users/diamant/wandb \
    wandb_logger.name="$N" \
    checkpoint_every_n_epochs=5 \
    log_mask_rate_bins=true \
    assay_type=fiberseq_m6a \
    data=figwig \
    data.cfg.fasta_path="$FASTA" \
    data.cfg.figwig_dir="$F/figwig" \
    data.cfg.efficiency_dir="$F/efficiency" \
    data.cfg.min_molecule_rate=0.02 \
    data.cfg.long_range_dna_dir="$LR_DIR" \
    data.cfg.long_range_rc_mode=strand \
    data.cfg.regions_bed="$BED" \
    data.cfg.background_fraction=0.50 \
    data.cfg.cre_bed="$F/inputs/ENCFF614SMH.bed.gz" \
    data.cfg.region_length=24576 \
    data.cfg.model_input_length=18432 \
    data.cfg.dna_flank=1024 \
    data.cfg.min_read_fraction=0.75 \
    data.cfg.jitter_retries=3 \
    data.cfg.min_overlap=500 \
    data.cfg.min_spanning_molecules=32 \
    data.cfg.batch_size=16 \
    data.cfg.reads_per_region=32 \
    data.cfg.num_workers=7 \
    "data.cfg.train_chrm=[chr2,chr4,chr5,chr7,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr21,chr22,chrX]" \
    "data.cfg.val_chrm=[chr8,chr20]" \
    "data.cfg.test_chrm=[chr1,chr3,chr6]" \
    model.cfg.input_length=18432 \
    model.cfg.generative_process=flow_matching \
    model.cfg.cnn_config.input_channels="$IN_CH" \
    model.cfg.cnn_config.dna_flank=1024 \
    model.cfg.cnn_config.dna_encoder_type=alphagenome \
    model.cfg.cnn_config.long_range_dna_dim=1536 \
    model.cfg.cnn_config.long_range_dna_bin_size=128 \
    model.cfg.cnn_config.long_range_dna_embedder=true \
    model.cfg.cnn_config.smf_body_type=unet \
    model.cfg.cnn_config.unet_norm=read \
    model.cfg.cnn_config.unet_attention_layers=2 \
    model.cfg.cnn_config.unet_cross_attention=true \
    alphagenome_weights=/scratch/users/diamant/alphagenome_pytorch/model_all_folds.safetensors \
    model.cfg.optimizer=muon \
    model.cfg.muon_lr=0.01 \
    ema_decay=0.999 \
    model.cfg.cnn_config.unet_kernel_size=9 \
    "model.cfg.cnn_config.unet_down_dilations=[4,4,2,1,1,1,1]" \
    model.cfg.cnn_config.unet_fused_norm=true \
    model.cfg.cnn_config.unet_channels_last=true \
    model.cfg.cnn_config.output_conv_matmul=true \
    model.cfg.emission_head=false \
    model.cfg.cnn_config.read_cond_features=2 \
    model.cfg.cnn_config.read_cond_unet_film=true \
    "model.cfg.efficiency_clamp=[-4.0,3.0]" \
    $SC_ARGS \
    model.cfg.warmup_epochs=3 \
    model.cfg.min_lr_fraction=0.85 \
    +trainer.accumulate_grad_batches=2 \
    $LIMITS \
    $RESUME >> "$LOG" 2>&1
  echo "=== Training finished $(date) ===" | tee -a "$LOG"
fi

if [ "${SMOKE:-0}" = 1 ]; then
  echo "=== SMOKE TEST PASSED ($TAG) ==="
  exit 0
fi

# Print val curve
$PIXI python -c "
import pandas as pd
df = pd.read_csv('$R/csv/metrics.csv')
cols = [c for c in ('epoch','step','val/loss','val/loss_self_cond','val/loss_cre','val/loss_cre_self_cond') if c in df.columns]
v = df[df['val/loss'].notna()][cols].copy()
if 'val/loss_self_cond' in v.columns: v['sc_gain_mn'] = (v['val/loss'] - v['val/loss_self_cond']) * 1e3
if 'val/loss_cre_self_cond' in v.columns: v['cre_sc_mn'] = (v['val/loss_cre'] - v['val/loss_cre_self_cond']) * 1e3
print('\n=== $TAG Val Curve ===')
print(v.to_string(index=False))
"

# ==============================================================================
# AUTO-EVAL: Val & Train eval16_pairs + long16.py + distribution-matching audit
# ==============================================================================
EVAL_VAL=$WORK/eval16_val_${TAG}
EVAL_TR=$WORK/eval16_train_${TAG}
mkdir -p "$EVAL_VAL" "$EVAL_TR"

sample_pairs() {
  local out_dir=$1 bed=$2 val_chrm=$3 steps=$4 stoch=$5
  [ -f "$out_dir/samples.h5" ] && return
  $PIXI python scripts/sample.py \
    hydra.run.dir="$out_dir" \
    checkpoint="$R/periodic/epoch24.ckpt" \
    data=figwig \
    data.cfg.fasta_path="$FASTA" \
    data.cfg.figwig_dir="$F/figwig" \
    data.cfg.efficiency_dir="$F/efficiency" \
    data.cfg.min_molecule_rate=0.02 \
    data.cfg.long_range_dna_dir="$LR_DIR" \
    data.cfg.long_range_rc_mode=strand \
    data.cfg.regions_bed="$bed" \
    data.cfg.region_length=18432 \
    data.cfg.model_input_length=18432 \
    data.cfg.dna_flank=1024 \
    data.cfg.min_read_fraction=0.75 \
    data.cfg.min_overlap=500 \
    data.cfg.min_spanning_molecules=32 \
    "data.cfg.train_chrm=[chr2]" \
    "data.cfg.val_chrm=$val_chrm" \
    "data.cfg.test_chrm=[chr1,chr3,chr6]" \
    regions.source=split \
    regions.split=val \
    sampling.reads_per_region=512 \
    sampling.reads_per_chunk=128 \
    sampling.regions_per_batch=8 \
    sampling.sample_steps="$steps" \
    sampling.remask="$stoch" \
    sampling.efficiency=0.0 \
    sampling.seed=0
}

VAL_BED=/scratch/users/diamant/smfnet_figwig/eval16_pairs/pair_windows.bed
TR_BED=/scratch/users/diamant/smfnet_figwig/eval16_pairs_train/pair_windows.bed
VAL_PAIRS=/scratch/users/diamant/smfnet_figwig/long_range/cre_pairs_val/cre_pairs.tsv
TR_PAIRS=/scratch/users/diamant/smfnet_figwig/long_range/cre_pairs_train1218/cre_pairs.tsv
LONG16=/scratch/users/diamant/smfnet_figwig/recipe/long16.py

echo "=== Sampling GM12878 $TAG Val (ODE-32, ODE-64, SDE-64 eta=0.5) $(date) ==="
sample_pairs "$EVAL_VAL/samples_ode32"     "$VAL_BED" "[chr8,chr20]" 32 0.0
sample_pairs "$EVAL_VAL/samples_ode64"     "$VAL_BED" "[chr8,chr20]" 64 0.0
sample_pairs "$EVAL_VAL/samples_sde64_e05" "$VAL_BED" "[chr8,chr20]" 64 0.5

$PIXI python "$LONG16" "$EVAL_VAL/long16_${TAG}_val.json" "$VAL_PAIRS" \
  "${TAG}_ode32=$EVAL_VAL/samples_ode32/samples.h5" \
  "${TAG}_ode64=$EVAL_VAL/samples_ode64/samples.h5" \
  "${TAG}_sde64_e05=$EVAL_VAL/samples_sde64_e05/samples.h5" | tee "$WORK/summary_${TAG}_val.txt"

sample_pairs "$EVAL_TR/samples_ode32" "$TR_BED" "[chr12,chr18]" 32 0.0
$PIXI python "$LONG16" "$EVAL_TR/long16_${TAG}_train.json" "$TR_PAIRS" \
  "${TAG}_ode32=$EVAL_TR/samples_ode32/samples.h5" | tee "$WORK/summary_${TAG}_train.txt"

$PIXI python /scratch/users/diamant/smfnet_condition/exp8_anneal_span/audit_distribution_metrics.py \
  --title "GM12878 16 kb $TAG Val (999 windows, R=512)" \
  --crop-width 2048 --workers 8 --ref "${TAG}_ode32" \
  "${TAG}_ode32=$EVAL_VAL/samples_ode32/samples.h5" \
  "${TAG}_ode64=$EVAL_VAL/samples_ode64/samples.h5" \
  "${TAG}_sde64_e05=$EVAL_VAL/samples_sde64_e05/samples.h5" | tee "$WORK/summary_${TAG}_dist_audit.txt"

echo "=== GM12878 $TAG ALL DONE $(date) ==="
