#!/bin/bash
# Cardioid 8 kb from-scratch training WITH self-conditioning (p=0.5, input_channels=5) from epoch 0:
#   Stage 1 (~7.0 h H100): 25 epochs floor85 (5,616 steps/ep, bs=32, 50% multi-CRE pairs50,
#                          1 Mb AG, clamped pooled b_m FiLM, min_molecule_rate=0.02,
#                          self_conditioning=true, self_conditioning_prob=0.5, input_channels=5).
#   Stage 2 (~1.2 h H100): 4 x 2,000 opt steps WSD cosine cooldown (0.0085 -> 0.05x) +
#                          50% contiguous span masking ([250, 1500] bp) + self_conditioning=true.
#   Stage 3 (~1.5 h H100): Eval Stage 1 ep24 & Stage 2 ep3 on 338 2-7 kb val pairs (R=512:
#                          par32, ReMDM-48 r=0.4, ReMDM-64 r=0.6, ReMDM-128 r=0.15/0.25),
#                          1,500 lineage peaks (w=1, CFG w=3), and 127-region distribution audit!
set -euo pipefail

export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH
export PIXI_CACHE_DIR=$SCRATCH/pixi-cache
export CONDA_OVERRIDE_CUDA=12.0
export PYTHONFAULTHANDLER=1
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export NUMBA_CACHE_DIR=${L_SCRATCH:-/tmp}/numba_cache_${SLURM_JOB_ID:-interactive}_exp9_sc

PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
CODE=$SCRATCH/src/SMFNet_condition_train4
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
WORK=$SCRATCH/smfnet_condition/exp9_8kb_selfcond_scratch
mkdir -p "$WORK"

# ==============================================================================
# STAGE 1: 25 epochs floor85 from scratch with self-conditioning (p=0.5)
# ==============================================================================
N1=cardioid_002_cond_8kb_exp9_selfcond_scratch_floor85_25ep
R1=$M/$N1
LOG1=$R1.log

if [ ! -f "$R1/periodic/epoch24.ckpt" ]; then
  RESUME=""
  if [ -f "$R1/last.ckpt" ]; then
    RESUME="ckpt_path=$R1/last.ckpt"
    [ -d "$R1/csv" ] && mv "$R1/csv" "$R1/csv_before_resume_$(date +%s)"
    echo "Resuming Stage 1 from $R1/last.ckpt" | tee -a "$LOG1"
  fi
  echo "=== [STAGE 1/3] Train Cardioid 8kb Exp 9 Stage 1 (25 ep floor85 + self-cond) $(date) ===" | tee -a "$LOG1"
  $PIXI python scripts/train.py \
    hydra.run.dir="$R1" \
    wandb_logger.save_dir=/scratch/users/diamant/wandb \
    wandb_logger.name="$N1" \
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
    model.cfg.cnn_config.input_channels=5 \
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
    model.cfg.cnn_config.read_cond_features=1 \
    model.cfg.cnn_config.read_cond_unet_film=true \
    "model.cfg.efficiency_clamp=[-4.0,3.0]" \
    model.cfg.condition_dropout=0.1 \
    model.cfg.self_conditioning=true \
    model.cfg.self_conditioning_prob=0.5 \
    model.cfg.warmup_epochs=3 \
    model.cfg.min_lr_fraction=0.85 \
    trainer.max_epochs=25 \
    +trainer.limit_train_batches=5616 \
    $RESUME >> "$LOG1" 2>&1
  echo "=== Stage 1 finished $(date) ===" | tee -a "$LOG1"
fi

# ==============================================================================
# STAGE 2: 4 x 2,000 opt steps WSD cooldown + 50% span mask + self-conditioning
# ==============================================================================
N2=cardioid_002_cond_8kb_exp9_selfcond_scratch_wsd_spanmask
R2=$M/$N2
LOG2=$R2.log

if [ ! -f "$R2/periodic/epoch3.ckpt" ]; then
  echo "=== [STAGE 2/3] Train Cardioid 8kb Exp 9 Stage 2 (WSD + spanmask + self-cond) $(date) ===" | tee -a "$LOG2"
  $PIXI python scripts/train.py \
    hydra.run.dir="$R2" \
    wandb_logger.save_dir=/scratch/users/diamant/wandb \
    wandb_logger.name="$N2" \
    checkpoint_every_n_epochs=1 \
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
    model.cfg.cnn_config.input_channels=5 \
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
    model.cfg.smf_span_mask_prob=0.5 \
    model.cfg.smf_span_max_count=2 \
    "model.cfg.smf_span_length=[250,1500]" \
    model.cfg.self_conditioning=true \
    model.cfg.self_conditioning_prob=0.5 \
    model.cfg.warmup_epochs=0.25 \
    model.cfg.min_lr_fraction=0.05 \
    trainer.max_epochs=4 \
    +trainer.limit_train_batches=2000 \
    init_weights="$R1/periodic/epoch24.ckpt" >> "$LOG2" 2>&1
  echo "=== Stage 2 finished $(date) ===" | tee -a "$LOG2"
fi

# ==============================================================================
# STAGE 3: Automatic Val Eval (338 pairs R=512 + 1,500 peaks + 127-region audit)
# ==============================================================================
echo "=== [STAGE 3/3] Evaluating Cardioid Exp 9 Stage 1 & Stage 2 $(date) ==="
$PIXI python "$WORK/eval_exp9_cardioid.py" | tee "$WORK/summary_exp9_cardioid.txt"

AUDIT_DIR=$WORK/dist_audit_cardioid128
VAL128_BED=$SCRATCH/smfnet_condition/exp8_anneal_span/dist_audit_cardioid128/cardioid_val128.bed
mkdir -p "$AUDIT_DIR"

sample_audit() {
  local ckpt=$1 tag=$2 steps=$3 remask=$4
  local out_dir=$AUDIT_DIR/samples_$tag
  [ -f "$out_dir/samples.h5" ] && return
  $PIXI python scripts/sample.py \
    hydra.run.dir="$out_dir" \
    checkpoint="$ckpt" \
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
    sampling.remask="$remask" \
    sampling.efficiency=0.0 \
    sampling.seed=0
}

sample_audit "$R1/periodic/epoch24.ckpt" exp9_s1_par32          32  0.0
sample_audit "$R1/periodic/epoch24.ckpt" exp9_s1_remdm128_r025  128 0.25
sample_audit "$R2/periodic/epoch3.ckpt"  exp9_s2_par32          32  0.0
sample_audit "$R2/periodic/epoch3.ckpt"  exp9_s2_remdm128_r015  128 0.15
sample_audit "$R2/periodic/epoch3.ckpt"  exp9_s2_remdm128_r025  128 0.25
sample_audit "$R2/periodic/epoch3.ckpt"  exp9_s2_remdm64_r06    64  0.6

$PIXI python /scratch/users/diamant/smfnet_condition/exp8_anneal_span/audit_distribution_metrics.py \
  --title "Cardioid Exp 9 (From-Scratch Self-Cond) Val (127 regions, R=256)" \
  --crop-width 2048 --workers 8 --ref exp9_s1_par32 \
  "exp9_s1_par32=$AUDIT_DIR/samples_exp9_s1_par32/samples.h5" \
  "exp9_s1_remdm128_r025=$AUDIT_DIR/samples_exp9_s1_remdm128_r025/samples.h5" \
  "exp9_s2_par32=$AUDIT_DIR/samples_exp9_s2_par32/samples.h5" \
  "exp9_s2_remdm128_r015=$AUDIT_DIR/samples_exp9_s2_remdm128_r015/samples.h5" \
  "exp9_s2_remdm128_r025=$AUDIT_DIR/samples_exp9_s2_remdm128_r025/samples.h5" \
  "exp9_s2_remdm64_r06=$AUDIT_DIR/samples_exp9_s2_remdm64_r06/samples.h5" | tee "$WORK/summary_exp9_dist_audit.txt"

echo "=== CARDIOID EXP 9 (FROM-SCRATCH SELF-COND) ALL DONE $(date) ==="
