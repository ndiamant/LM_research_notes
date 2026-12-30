#!/bin/bash
# Cardioid 8 kb Flow Matching (25 ep floor85, NO annealing, NO span mask):
#   Usage: bash train_cardioid_8kb_flow.sh {nosc|sc} [SMOKE=1]
# Exact controlled single-variable counterpart of Exp 7 (Masked no-SC) & Exp 9 S1 (Masked +SC):
#   - 50% multi-CRE pairs50, 1 Mb AG, clamped pooled b_m FiLM (read_cond_features=2: [b_m, t]),
#     min_molecule_rate=0.02, num_conditions=2, condition_dropout=0.1, floor85 25 ep (5,616 steps/ep).
#   - Auto-evaluates ODE-32, ODE-64, SDE-64 (eta=0.5) on 338 2-7 kb val pairs, 1,500 lineage peaks,
#     and 127-region distribution-matching audit!
set -euo pipefail

MODE=${1:?usage: train_cardioid_8kb_flow.sh nosc|sc}
case "$MODE" in
  nosc)
    TAG=exp10a_flow_nosc
    IN_CH=3
    SC_ARGS="model.cfg.self_conditioning=false"
    ;;
  sc)
    TAG=exp10b_flow_sc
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
FASTA=/scratch/groups/btrippe/ndiamant/reference/hg38.fa
REG=$SCRATCH/smfnet_condition/regions_ci_v1
LR_DIR=/scratch/users/diamant/alphagenome_1mb_hg38_bf16
EFF_DIR=$SCRATCH/fiberseq/cardioid_pooled_eff
EXP6_BED=$SCRATCH/smfnet_condition/exp6_8kb_pairs_scratch/exp6_pairs_enriched_train_val.bed
WORK=$SCRATCH/smfnet_condition/exp10_flow_matching
mkdir -p "$WORK"

N="cardioid_002_cond_8kb_${TAG}_floor85_25ep"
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
  LIMITS="trainer.max_epochs=25 +trainer.limit_train_batches=5616"
fi

if [ ! -f "$R/periodic/epoch24.ckpt" ]; then
  RESUME=""
  if [ "${SMOKE:-0}" != 1 ] && [ -f "$R/last.ckpt" ]; then
    RESUME="ckpt_path=$R/last.ckpt"
    [ -d "$R/csv" ] && mv "$R/csv" "$R/csv_before_resume_$(date +%s)"
    echo "Resuming $N from $R/last.ckpt" | tee -a "$LOG"
  fi
  echo "=== Train Cardioid 8kb $TAG (smoke=${SMOKE:-0}) $(date) ===" | tee -a "$LOG"
  $PIXI python scripts/train.py \
    hydra.run.dir="$R" \
    wandb_logger.save_dir=/scratch/users/diamant/wandb \
    wandb_logger.name="$N" \
    checkpoint_every_n_epochs=5 \
    log_mask_rate_bins=true \
    assay_type=fiberseq_m6a \
    data=figwig \
    data.cfg.fasta_path="$FASTA" \
    data.cfg.figwig_dir="$SCRATCH/fiberseq/002_3/figwig" \
    "data.cfg.condition_figwig_dirs=[$SCRATCH/fiberseq/002_1/figwig]" \
    data.cfg.efficiency_dir="$EFF_DIR/002_3" \
    "data.cfg.condition_efficiency_dirs=[$EFF_DIR/002_1]" \
    data.cfg.min_molecule_rate=0.02 \
    data.cfg.long_range_dna_dir="$LR_DIR" \
    data.cfg.long_range_rc_mode=strand \
    data.cfg.regions_bed="$EXP6_BED" \
    data.cfg.background_fraction=0.50 \
    data.cfg.cre_bed="$REG/ci_n2.bed" \
    data.cfg.region_length=12288 \
    data.cfg.model_input_length=9216 \
    data.cfg.dna_flank=512 \
    data.cfg.min_read_fraction=0.75 \
    data.cfg.jitter_retries=3 \
    data.cfg.min_overlap=500 \
    data.cfg.min_spanning_molecules=32 \
    data.cfg.min_spanning_per_condition=10 \
    data.cfg.batch_size=32 \
    data.cfg.reads_per_region=32 \
    data.cfg.num_workers=7 \
    "data.cfg.train_chrm=[chr2,chr4,chr5,chr7,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr21,chr22,chrX,chrY]" \
    "data.cfg.val_chrm=[chr8,chr20]" \
    "data.cfg.test_chrm=[chr1,chr3,chr6]" \
    model.cfg.input_length=9216 \
    model.cfg.generative_process=flow_matching \
    model.cfg.cnn_config.input_channels="$IN_CH" \
    model.cfg.cnn_config.dna_flank=512 \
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
    model.cfg.cnn_config.num_conditions=2 \
    model.cfg.cnn_config.read_cond_features=2 \
    model.cfg.cnn_config.read_cond_unet_film=true \
    "model.cfg.efficiency_clamp=[-4.0,3.0]" \
    model.cfg.condition_dropout=0.1 \
    $SC_ARGS \
    model.cfg.warmup_epochs=3 \
    model.cfg.min_lr_fraction=0.85 \
    $LIMITS \
    $RESUME >> "$LOG" 2>&1
  echo "=== Training finished $(date) ===" | tee -a "$LOG"
fi

if [ "${SMOKE:-0}" = 1 ]; then
  echo "=== SMOKE TEST PASSED ($TAG) ==="
  exit 0
fi

# ==============================================================================
# AUTO-EVAL: 338 2-7 kb val pairs (R=512) + 1,500 peaks + 127-region dist audit
# ==============================================================================
echo "=== Evaluating $TAG on 338 val pairs + 1,500 peaks $(date) ==="
$PIXI python "$WORK/eval_exp10_flow.py" --tag "$TAG" --run-dir "$R" | tee "$WORK/summary_${TAG}.txt"

AUDIT_DIR=$WORK/dist_audit_${TAG}
VAL128_BED=$SCRATCH/smfnet_condition/exp8_anneal_span/dist_audit_cardioid128/cardioid_val128.bed
mkdir -p "$AUDIT_DIR"

sample_audit() {
  local subtag=$1 steps=$2 stoch=$3
  local out_dir=$AUDIT_DIR/samples_${subtag}
  [ -f "$out_dir/samples.h5" ] && return
  $PIXI python scripts/sample.py \
    hydra.run.dir="$out_dir" \
    checkpoint="$R/periodic/epoch24.ckpt" \
    data=figwig \
    data.cfg.fasta_path="$FASTA" \
    data.cfg.figwig_dir="$SCRATCH/fiberseq/002_3/figwig" \
    "data.cfg.condition_figwig_dirs=[$SCRATCH/fiberseq/002_1/figwig]" \
    data.cfg.efficiency_dir="$EFF_DIR/002_3" \
    "data.cfg.condition_efficiency_dirs=[$EFF_DIR/002_1]" \
    data.cfg.min_molecule_rate=0.02 \
    data.cfg.long_range_dna_dir="$LR_DIR" \
    data.cfg.long_range_rc_mode=strand \
    data.cfg.regions_bed="$VAL128_BED" \
    data.cfg.region_length=9216 \
    data.cfg.model_input_length=9216 \
    data.cfg.dna_flank=512 \
    data.cfg.min_read_fraction=0.75 \
    data.cfg.min_overlap=500 \
    data.cfg.min_spanning_molecules=32 \
    data.cfg.min_spanning_per_condition=10 \
    "data.cfg.train_chrm=[chr2]" \
    "data.cfg.val_chrm=[chr8,chr20]" \
    "data.cfg.test_chrm=[chr1,chr3,chr6]" \
    regions.source=split \
    regions.split=val \
    sampling.reads_per_region=256 \
    sampling.reads_per_chunk=128 \
    sampling.regions_per_batch=16 \
    sampling.sample_steps="$steps" \
    sampling.remask="$stoch" \
    sampling.efficiency=0.0 \
    sampling.seed=0
}

sample_audit "${TAG}_ode32"     32 0.0
sample_audit "${TAG}_ode64"     64 0.0
sample_audit "${TAG}_sde64_e05" 64 0.5

$PIXI python /scratch/users/diamant/smfnet_condition/exp8_anneal_span/audit_distribution_metrics.py \
  --title "Cardioid 8 kb $TAG Val (127 regions, R=256)" \
  --crop-width 2048 --workers 8 --ref "${TAG}_ode32" \
  "${TAG}_ode32=$AUDIT_DIR/samples_${TAG}_ode32/samples.h5" \
  "${TAG}_ode64=$AUDIT_DIR/samples_${TAG}_ode64/samples.h5" \
  "${TAG}_sde64_e05=$AUDIT_DIR/samples_${TAG}_sde64_e05/samples.h5" | tee "$WORK/summary_${TAG}_dist_audit.txt"

echo "=== CARDIOID $TAG ALL DONE $(date) ==="
