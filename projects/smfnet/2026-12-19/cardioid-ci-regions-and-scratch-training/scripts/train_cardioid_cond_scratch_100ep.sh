#!/bin/bash
# Health-status conditional 2 kb Fiber-seq SMFNet trained from scratch (100-epoch recipe).
# Condition 0 = father (002_3), condition 1 = proband (002_1).
# Regions: non-overlapping 500 bp consensus over 28 Ci_* control cardioid peak sets,
# active = n_sets >= 10 (132,775 peaks), exclude = n_sets >= 2 (333,753 peaks),
# ENCODE cCRE v4 (ENCFF465WPJ), pooled depth >= 32 and >= 10 per condition (379,291 windows).
set -uo pipefail

export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH
export PIXI_CACHE_DIR=$SCRATCH/pixi-cache
export CONDA_OVERRIDE_CUDA=12.0
export PYTHONFAULTHANDLER=1
export NUMBA_CACHE_DIR=${L_SCRATCH:-/tmp}/numba_cache_${SLURM_JOB_ID:-interactive}

PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
CODE=$SCRATCH/src/SMFNet_condition_train1  # detached at 742abfe
cd "$CODE"
git log -1 --oneline
hostname
nvidia-smi --query-gpu=name --format=csv,noheader
export PYTHONPATH=$CODE/src

M=/scratch/users/diamant/smf_models
FASTA=/scratch/groups/btrippe/ndiamant/reference/hg38.fa
REG=$SCRATCH/smfnet_condition/regions_ci_v1
N=cardioid_002_cond_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep
R=$M/$N
LOG=$R.log

RESUME=""
if [ -f "$R/last.ckpt" ] && [ ! -f "$R/periodic/epoch99.ckpt" ]; then
  RESUME="ckpt_path=$R/last.ckpt"
  [ -d "$R/csv" ] && mv "$R/csv" "$R/csv_before_resume_$(date +%s)"
  echo "resuming from $R/last.ckpt"
fi

echo "=== train $N $(date)" | tee -a "$LOG"
$PIXI python scripts/train.py \
  hydra.run.dir="$R" \
  wandb_logger.save_dir=/scratch/users/diamant/wandb \
  wandb_logger.name="$N" \
  checkpoint_every_n_epochs=10 \
  log_mask_rate_bins=true \
  assay_type=fiberseq_m6a \
  data=figwig \
  data.cfg.fasta_path="$FASTA" \
  data.cfg.figwig_dir="$SCRATCH/fiberseq/002_3/figwig" \
  "data.cfg.condition_figwig_dirs=[$SCRATCH/fiberseq/002_1/figwig]" \
  data.cfg.regions_bed="$REG/kept_n10/kept_windows.bed" \
  data.cfg.cre_bed="$REG/ci_n10.bed" \
  data.cfg.region_length=2114 \
  data.cfg.model_input_length=2048 \
  data.cfg.min_overlap=500 \
  data.cfg.min_spanning_molecules=32 \
  data.cfg.min_spanning_per_condition=10 \
  "data.cfg.train_chrm=[chr2,chr4,chr5,chr7,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr21,chr22,chrX,chrY]" \
  "data.cfg.val_chrm=[chr8,chr20]" \
  "data.cfg.test_chrm=[chr1,chr3,chr6]" \
  data.cfg.num_workers=7 \
  model.cfg.cnn_config.dna_encoder_type=alphagenome \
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
  model.cfg.condition_dropout=0.1 \
  model.cfg.warmup_epochs=10 \
  model.cfg.min_lr_fraction=0.85 \
  trainer.max_epochs=100 \
  $RESUME >> "$LOG" 2>&1
rc=$?
echo "=== train exit $rc $(date)" | tee -a "$LOG"
exit $rc
