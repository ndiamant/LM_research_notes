#!/bin/bash
# GM12878 16 kb Fiber-seq using our best cardioid recipe (Exp 7 -> Exp 8b):
#   1. Label-free 50% multi-CRE pair-window upsampling (gm12878_pairs50_16kb_train_val.bed,
#      20,986 pair_active windows covering 97.2% of 61,751 1.5-13.5 kb active cCRE pairs on
#      18 train chroms; val chr8+20 & test chr1,3,6 untouched from kept_windows.bed).
#   2. 1 Mb AlphaGenome trunk embeddings (long_range_dna_dir=/scratch/users/diamant/alphagenome_1mb_hg38_bf16,
#      long_range_dna_embedder=true, long_range_rc_mode=strand).
#   3. Exact cardioid b_m conditioning: per-read clamped b_m FiLM (read_cond_features=1,
#      read_cond_unet_film=true, efficiency_clamp=[-4.0, 3.0], emission_head=false) +
#      min_molecule_rate=0.02.
#   4. Two-stage WSD schedule + contiguous span masking + ReMDM evaluation:
#        Stage 1 (~12 h): 25 epochs floor85 (3,754 opt steps/ep, region_length=24576 [+-3 kb jitter]).
#        Stage 2 (~2 h) : 4 x 2,000 opt steps WSD cosine cooldown (0.0085 -> 0.05x) +
#                         50% contiguous span masking (1-2 spans, [250, 1500] bp).
#        Stage 3 (~3.5h): Automatic GM12878 eval16_pairs benchmark (Val chr8+20 & Train chr12+18,
#                         512 reads/window) on Stage 1 ep24 (par 32) and Stage 2 ep3 (par 32,
#                         ReMDM-48 r=0.4, ReMDM-64 r=0.6) scored with recipe/long16.py!
set -euo pipefail

export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH
export PIXI_CACHE_DIR=$SCRATCH/pixi-cache
export CONDA_OVERRIDE_CUDA=12.0
export PYTHONFAULTHANDLER=1
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export NUMBA_CACHE_DIR=${L_SCRATCH:-/tmp}/numba_cache_${SLURM_JOB_ID:-interactive}_gm16

PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
CODE=$SCRATCH/src/SMFNet_condition_train3
cd "$CODE"
git log -1 --oneline
hostname
nvidia-smi --query-gpu=name --format=csv,noheader
export PYTHONPATH=$CODE/src

M=/scratch/users/diamant/smf_models
F=/scratch/users/diamant/fiberseq/GM12878
FASTA=/scratch/groups/btrippe/ndiamant/reference/hg38.fa
LR_DIR=/scratch/users/diamant/alphagenome_1mb_hg38_bf16
WORK=/scratch/users/diamant/smfnet_figwig/gm12878_cardioid_recipe
BED=$WORK/gm12878_pairs50_16kb_train_val.bed

# ==============================================================================
# STAGE 1: 25 epochs floor85 (matched 3,754 opt steps/ep via bs=16 x accum=2)
# ==============================================================================
N1=GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_1mb_bm_minrate02_pairs50_j3072_unet_attn_muon_ema_k9_dilated_scratch_floor85_25ep
R1=$M/$N1
LOG1=$R1.log

if [ ! -f "$R1/periodic/epoch24.ckpt" ]; then
  RESUME=""
  if [ -f "$R1/last.ckpt" ]; then
    RESUME="ckpt_path=$R1/last.ckpt"
    [ -d "$R1/csv" ] && mv "$R1/csv" "$R1/csv_before_resume_$(date +%s)"
    echo "Resuming Stage 1 from $R1/last.ckpt" | tee -a "$LOG1"
  fi
  echo "=== [STAGE 1/3] Train GM12878 16kb Stage 1 (25 ep floor85) $(date) (job=${SLURM_JOB_ID:-interactive}) ===" | tee -a "$LOG1"
  $PIXI python scripts/train.py \
    hydra.run.dir="$R1" \
    wandb_logger.save_dir=/scratch/users/diamant/wandb \
    wandb_logger.name="$N1" \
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
    model.cfg.cnn_config.read_cond_features=1 \
    model.cfg.cnn_config.read_cond_unet_film=true \
    "model.cfg.efficiency_clamp=[-4.0,3.0]" \
    model.cfg.warmup_epochs=3 \
    model.cfg.min_lr_fraction=0.85 \
    +trainer.accumulate_grad_batches=2 \
    trainer.max_epochs=25 \
    +trainer.limit_train_batches=7508 \
    $RESUME >> "$LOG1" 2>&1
  echo "=== Stage 1 finished $(date) ===" | tee -a "$LOG1"
fi

# ==============================================================================
# STAGE 2: WSD LR-annealing cooldown (0.0085 -> 0.05x) + 50% span masking [250, 1500]
# ==============================================================================
N2=GM12878_fiberseq_figwig_16kb_cardioid_recipe_wsd_spanmask
R2=$M/$N2
LOG2=$R2.log

if [ ! -f "$R2/periodic/epoch3.ckpt" ]; then
  echo "=== [STAGE 2/3] Train GM12878 16kb Stage 2 (WSD cooldown + spanmask) $(date) ===" | tee -a "$LOG2"
  $PIXI python scripts/train.py \
    hydra.run.dir="$R2" \
    wandb_logger.save_dir=/scratch/users/diamant/wandb \
    wandb_logger.name="$N2" \
    checkpoint_every_n_epochs=1 \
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
    model.cfg.muon_lr=0.0085 \
    ema_decay=0.999 \
    model.cfg.cnn_config.unet_kernel_size=9 \
    "model.cfg.cnn_config.unet_down_dilations=[4,4,2,1,1,1,1]" \
    model.cfg.cnn_config.unet_fused_norm=true \
    model.cfg.cnn_config.unet_channels_last=true \
    model.cfg.cnn_config.output_conv_matmul=true \
    model.cfg.emission_head=false \
    model.cfg.cnn_config.read_cond_features=1 \
    model.cfg.cnn_config.read_cond_unet_film=true \
    "model.cfg.efficiency_clamp=[-4.0,3.0]" \
    model.cfg.smf_span_mask_prob=0.5 \
    model.cfg.smf_span_max_count=2 \
    "model.cfg.smf_span_length=[250,1500]" \
    model.cfg.warmup_epochs=0.25 \
    model.cfg.min_lr_fraction=0.05 \
    +trainer.accumulate_grad_batches=2 \
    trainer.max_epochs=4 \
    +trainer.limit_train_batches=4000 \
    init_weights="$R1/periodic/epoch24.ckpt" >> "$LOG2" 2>&1
  echo "=== Stage 2 finished $(date) ===" | tee -a "$LOG2"
fi

# ==============================================================================
# STAGE 3: Automatic GM12878 eval16_pairs benchmark (Val chr8+20 & Train chr12+18)
# ==============================================================================
echo "=== [STAGE 3/3] GM12878 eval16_pairs sampling + long16.py scoring $(date) ==="
EVAL_VAL=$WORK/eval16_val
EVAL_TR=$WORK/eval16_train
mkdir -p "$EVAL_VAL" "$EVAL_TR"

sample_pairs() {
  local ckpt=$1 out_dir=$2 bed=$3 split=$4 steps=$5 remask=$6
  if [ -f "$out_dir/samples.h5" ]; then
    echo "Skipping existing $out_dir/samples.h5"
    return
  fi
  $PIXI python scripts/sample.py \
    hydra.run.dir="$out_dir" \
    checkpoint="$ckpt" \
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
    "data.cfg.train_chrm=[chr12,chr18]" \
    "data.cfg.val_chrm=[chr8,chr20]" \
    "data.cfg.test_chrm=[chr1,chr3,chr6]" \
    regions.source=split \
    regions.split="$split" \
    sampling.reads_per_region=512 \
    sampling.reads_per_chunk=128 \
    sampling.regions_per_batch=8 \
    sampling.sample_steps="$steps" \
    sampling.remask="$remask" \
    sampling.efficiency=0.0 \
    sampling.seed=0
}

VAL_BED=/scratch/users/diamant/smfnet_figwig/eval16_pairs/pair_windows.bed
TR_BED=/scratch/users/diamant/smfnet_figwig/eval16_pairs_train/pair_windows.bed
VAL_PAIRS=/scratch/users/diamant/smfnet_figwig/long_range/cre_pairs_val/cre_pairs.tsv
TR_PAIRS=/scratch/users/diamant/smfnet_figwig/long_range/cre_pairs_train1218/cre_pairs.tsv
LONG16=/scratch/users/diamant/smfnet_figwig/recipe/long16.py

# Val (chr8 + chr20, 1,000 pair-dense windows, 3,494 pairs)
sample_pairs "$R1/periodic/epoch24.ckpt" "$EVAL_VAL/samples_stage1_ep24_par32" "$VAL_BED" val 32 0.0
sample_pairs "$R2/periodic/epoch3.ckpt"  "$EVAL_VAL/samples_stage2_ep3_par32"  "$VAL_BED" val 32 0.0
sample_pairs "$R2/periodic/epoch3.ckpt"  "$EVAL_VAL/samples_stage2_ep3_remdm48" "$VAL_BED" val 48 0.4
sample_pairs "$R2/periodic/epoch3.ckpt"  "$EVAL_VAL/samples_stage2_ep3_remdm64" "$VAL_BED" val 64 0.6

$PIXI python "$LONG16" "$EVAL_VAL/long16_gm_cardioid_val.json" "$VAL_PAIRS" \
  "stage1_par32=$EVAL_VAL/samples_stage1_ep24_par32/samples.h5" \
  "stage2_par32=$EVAL_VAL/samples_stage2_ep3_par32/samples.h5" \
  "stage2_remdm48=$EVAL_VAL/samples_stage2_ep3_remdm48/samples.h5" \
  "stage2_remdm64=$EVAL_VAL/samples_stage2_ep3_remdm64/samples.h5" | tee "$WORK/summary_gm12878_val.txt"

# Train (chr12 + chr18, 994 pair-dense windows, 3,677 pairs) for Stage 2 par32 & ReMDM-64
sample_pairs "$R2/periodic/epoch3.ckpt" "$EVAL_TR/samples_stage2_ep3_par32"   "$TR_BED" train 32 0.0
sample_pairs "$R2/periodic/epoch3.ckpt" "$EVAL_TR/samples_stage2_ep3_remdm64" "$TR_BED" train 64 0.6

$PIXI python "$LONG16" "$EVAL_TR/long16_gm_cardioid_train.json" "$TR_PAIRS" \
  "stage2_par32=$EVAL_TR/samples_stage2_ep3_par32/samples.h5" \
  "stage2_remdm64=$EVAL_TR/samples_stage2_ep3_remdm64/samples.h5" | tee "$WORK/summary_gm12878_train.txt"

echo "=== GM12878 CARDIOID RECIPE (STAGES 1-3) ALL DONE $(date) ==="
