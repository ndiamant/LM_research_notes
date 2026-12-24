#!/bin/bash
# Controlled Experiment 5: Co-lineage pair-window upsampling fine-tune (`pairs`) vs
# matched standard-data control fine-tune (`control`), initialized from Exp 4 epoch 24.
#
# Both modes share identical:
#   - init_weights = Exp 4 periodic/epoch24.ckpt (EMA weights, fresh Muon optimizer)
#   - region_length = 11264 (+-1,024 bp jitter around 9,216 bp model input / 8,192 bp SMF)
#   - batch_size = 32, reads_per_region = 32, limit_train_batches = 2000, max_epochs = 4 (8,000 steps)
#   - muon_lr = 0.0085, warmup_epochs = 0.25, min_lr_fraction = 0.85, ema_decay = 0.999
#   - identical chr8 + chr20 validation split (full val, unmodified kept_n2_bg25_8kb_sp4096 rows)
#
# Only difference:
#   - MODE=pairs  : regions_bed = exp5_pairs_train_val.bed + background_fraction = 0.50
#                   (50% standard kept_n2_bg25_8kb_sp4096 + 25% Same J>=0.5 + 25% matched Disj J=0)
#   - MODE=control: regions_bed = kept_n2_bg25_8kb_sp4096/kept_windows.bed (standard uniform shuffle)
#
# Usage: bash finetune_exp5_8kb.sh pairs|control [SMOKE=1]
set -uo pipefail

MODE=${1:?Usage: finetune_exp5_8kb.sh pairs|control}
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH
export PIXI_CACHE_DIR=$SCRATCH/pixi-cache
export CONDA_OVERRIDE_CUDA=12.0
export PYTHONFAULTHANDLER=1
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export NUMBA_CACHE_DIR=${L_SCRATCH:-/tmp}/numba_cache_${SLURM_JOB_ID:-interactive}_exp5_${MODE}

PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
CODE=$SCRATCH/src/SMFNet_condition_train3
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
BASE=cardioid_002_cond_fiberseq_figwig_8kb_alphagenome_1mb_bm_n2_bg25_jitter_unet_attn_muon_ema_k9_dilated_scratch_floor85_40ep
INIT=$M/$BASE/periodic/epoch24.ckpt

case "$MODE" in
  pairs)
    REG_BED=$SCRATCH/smfnet_condition/exp5_pairs_ft/exp5_pairs_train_val.bed
    BG_OPT="data.cfg.background_fraction=0.50"
    ;;
  control)
    REG_BED=$REG/kept_n2_bg25_8kb_sp4096/kept_windows.bed
    BG_OPT="data.cfg.background_fraction=null"
    ;;
  *)
    echo "MODE must be pairs or control" >&2
    exit 1
    ;;
esac

EPOCHS=${EPOCHS:-4}
FT_BATCHES=${FT_BATCHES:-2000}
N=cardioid_002_cond_8kb_exp5_ft_${MODE}
R=$M/$N
LOG=$R.log
LIMITS="+trainer.limit_train_batches=${FT_BATCHES}"

if [ "${SMOKE:-0}" = "1" ]; then
  R=$SCRATCH/smfnet_condition/exp5_pairs_ft/smoke_${MODE}
  rm -rf "$R"
  mkdir -p "$R"
  LOG=$R/smoke.log
  export WANDB_MODE=disabled
  EPOCHS=1
  LIMITS="+trainer.limit_train_batches=20 +trainer.limit_val_batches=5"
fi

echo "=== Exp 5 finetune MODE=$MODE smoke=${SMOKE:-0} $(date) (job=${SLURM_JOB_ID:-interactive})" | tee -a "$LOG"
$PIXI python scripts/train.py \
  hydra.run.dir="$R" \
  wandb_logger.save_dir=/scratch/users/diamant/wandb \
  wandb_logger.name="$N" \
  checkpoint_every_n_epochs=1 \
  log_mask_rate_bins=true \
  assay_type=fiberseq_m6a \
  data=figwig \
  data.cfg.fasta_path="$FASTA" \
  data.cfg.figwig_dir="$SCRATCH/fiberseq/002_3/figwig" \
  "data.cfg.condition_figwig_dirs=[$SCRATCH/fiberseq/002_1/figwig]" \
  data.cfg.efficiency_dir="$EFF_DIR/002_3" \
  "data.cfg.condition_efficiency_dirs=[$EFF_DIR/002_1]" \
  data.cfg.long_range_dna_dir="$LR_DIR" \
  data.cfg.long_range_rc_mode=strand \
  data.cfg.regions_bed="$REG_BED" \
  "$BG_OPT" \
  data.cfg.cre_bed="$REG/ci_n2.bed" \
  data.cfg.region_length=11264 \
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
  model.cfg.muon_lr=0.0085 \
  ema_decay=0.999 \
  model.cfg.cnn_config.unet_kernel_size=9 \
  "model.cfg.cnn_config.unet_down_dilations=[4,4,2,1,1,1,1]" \
  model.cfg.cnn_config.unet_fused_norm=true \
  model.cfg.cnn_config.unet_channels_last=true \
  model.cfg.cnn_config.output_conv_matmul=true \
  model.cfg.cnn_config.num_conditions=2 \
  model.cfg.cnn_config.read_cond_features=1 \
  model.cfg.cnn_config.read_cond_unet_film=true \
  "model.cfg.efficiency_clamp=[-4.0,3.0]" \
  model.cfg.condition_dropout=0.1 \
  model.cfg.warmup_epochs=0.25 \
  model.cfg.min_lr_fraction=0.85 \
  trainer.max_epochs="$EPOCHS" \
  $LIMITS \
  init_weights="$INIT" >> "$LOG" 2>&1
rc=$?
echo "=== Exp 5 finetune MODE=$MODE exit $rc $(date)" | tee -a "$LOG"
exit $rc
