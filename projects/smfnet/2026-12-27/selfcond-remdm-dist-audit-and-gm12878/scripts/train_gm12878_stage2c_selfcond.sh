#!/bin/bash
# GM12878 16 kb Stage 2c: Exact single-variable self-conditioning ablation of Stage 2
# (4 x 2,000 opt steps WSD cooldown 0.0085 -> 0.05x + 50% span mask [250, 1500] bp +
#  self_conditioning=true, self_conditioning_prob=0.5, input_channels=5)
# warm-started from GM12878 Stage 1 ep24 (zero-pads input_conv 3 -> 5).
# Then evaluates:
#   - Val eval16_pairs (999 windows, R=512): par32, ReMDM-48 (r=0.4), ReMDM-64 (r=0.6), ReMDM-96 (r=0.6)
#   - Train eval16_pairs (chr12+chr18 via fixed val_chrm=[chr12,chr18], R=512): stage2_par32, stage2c_par32, stage2c_remdm64
#   - Distribution-matching & sharpening audit across all 8 GM12878 Val .h5 arms!
set -euo pipefail

export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH
export PIXI_CACHE_DIR=$SCRATCH/pixi-cache
export CONDA_OVERRIDE_CUDA=12.0
export PYTHONFAULTHANDLER=1
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export NUMBA_CACHE_DIR=${L_SCRATCH:-/tmp}/numba_cache_${SLURM_JOB_ID:-interactive}_gm16_sc

PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
CODE=$SCRATCH/src/SMFNet_condition_train4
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

R1=$M/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_1mb_bm_minrate02_pairs50_j3072_unet_attn_muon_ema_k9_dilated_scratch_floor85_25ep
R2=$M/GM12878_fiberseq_figwig_16kb_cardioid_recipe_wsd_spanmask
N2C=GM12878_fiberseq_figwig_16kb_cardioid_recipe_wsd_spanmask_selfcond
R2C=$M/$N2C
LOG2C=$R2C.log

# ==============================================================================
# PART 1: Train GM12878 Stage 2c (+ self-conditioning, p=0.5, input_channels=5)
# ==============================================================================
if [ ! -f "$R2C/periodic/epoch3.ckpt" ]; then
  echo "=== [PART 1/4] Train GM12878 16kb Stage 2c (+ self-conditioning) $(date) ===" | tee -a "$LOG2C"
  $PIXI python scripts/train.py \
    hydra.run.dir="$R2C" \
    wandb_logger.save_dir=/scratch/users/diamant/wandb \
    wandb_logger.name="$N2C" \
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
    model.cfg.cnn_config.input_channels=5 \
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
    model.cfg.self_conditioning=true \
    model.cfg.self_conditioning_prob=0.5 \
    model.cfg.warmup_epochs=0.25 \
    model.cfg.min_lr_fraction=0.05 \
    +trainer.accumulate_grad_batches=2 \
    trainer.max_epochs=4 \
    +trainer.limit_train_batches=4000 \
    init_weights="$R1/periodic/epoch24.ckpt" >> "$LOG2C" 2>&1
  echo "=== Part 1 finished $(date) ===" | tee -a "$LOG2C"
fi

# Print Stage 2c val loss curve
$PIXI python -c "
import pandas as pd
df = pd.read_csv('$R2C/csv/metrics.csv')
cols = [c for c in ('epoch','step','val/loss','val/loss_self_cond','val/loss_cre','val/loss_cre_self_cond') if c in df.columns]
v = df[df['val/loss'].notna()][cols].copy()
if 'val/loss_self_cond' in v.columns: v['sc_gain_mn'] = (v['val/loss'] - v['val/loss_self_cond']) * 1e3
if 'val/loss_cre_self_cond' in v.columns: v['cre_sc_mn'] = (v['val/loss_cre'] - v['val/loss_cre_self_cond']) * 1e3
print('\n=== GM12878 Stage 2c Val Curve ===')
print(v.to_string(index=False))
"

# ==============================================================================
# PART 2: Val eval16_pairs (chr8+20, R=512): par32, ReMDM-48, ReMDM-64, ReMDM-96
# ==============================================================================
EVAL_VAL=$WORK/eval16_val
EVAL_TR=$WORK/eval16_train
mkdir -p "$EVAL_VAL" "$EVAL_TR"

sample_pairs() {
  local ckpt=$1 out_dir=$2 bed=$3 val_chrm=$4 steps=$5 remask=$6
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
    "data.cfg.train_chrm=[chr2]" \
    "data.cfg.val_chrm=$val_chrm" \
    "data.cfg.test_chrm=[chr1,chr3,chr6]" \
    regions.source=split \
    regions.split=val \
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

echo "=== [PART 2/4] Val eval16_pairs sampling (par32, ReMDM-48, ReMDM-64, ReMDM-96) $(date) ==="
sample_pairs "$R2C/periodic/epoch3.ckpt" "$EVAL_VAL/samples_stage2c_ep3_par32"   "$VAL_BED" "[chr8,chr20]" 32 0.0
sample_pairs "$R2C/periodic/epoch3.ckpt" "$EVAL_VAL/samples_stage2c_ep3_remdm48" "$VAL_BED" "[chr8,chr20]" 48 0.4
sample_pairs "$R2C/periodic/epoch3.ckpt" "$EVAL_VAL/samples_stage2c_ep3_remdm64" "$VAL_BED" "[chr8,chr20]" 64 0.6
sample_pairs "$R2C/periodic/epoch3.ckpt" "$EVAL_VAL/samples_stage2c_ep3_remdm96" "$VAL_BED" "[chr8,chr20]" 96 0.6

$PIXI python "$LONG16" "$EVAL_VAL/long16_gm_stage2c_val.json" "$VAL_PAIRS" \
  "stage1_par32=$EVAL_VAL/samples_stage1_ep24_par32/samples.h5" \
  "stage2_par32=$EVAL_VAL/samples_stage2_ep3_par32/samples.h5" \
  "stage2_remdm48=$EVAL_VAL/samples_stage2_ep3_remdm48/samples.h5" \
  "stage2_remdm64=$EVAL_VAL/samples_stage2_ep3_remdm64/samples.h5" \
  "stage2c_par32=$EVAL_VAL/samples_stage2c_ep3_par32/samples.h5" \
  "stage2c_remdm48=$EVAL_VAL/samples_stage2c_ep3_remdm48/samples.h5" \
  "stage2c_remdm64=$EVAL_VAL/samples_stage2c_ep3_remdm64/samples.h5" \
  "stage2c_remdm96=$EVAL_VAL/samples_stage2c_ep3_remdm96/samples.h5" | tee "$WORK/summary_gm12878_stage2c_val.txt"

# ==============================================================================
# PART 3: Train eval16_pairs (chr12+chr18 via fixed val_chrm=[chr12,chr18], R=512)
# ==============================================================================
echo "=== [PART 3/4] Train eval16_pairs sampling (chr12+chr18) $(date) ==="
sample_pairs "$R2/periodic/epoch3.ckpt"  "$EVAL_TR/samples_stage2_ep3_par32"    "$TR_BED" "[chr12,chr18]" 32 0.0
sample_pairs "$R2C/periodic/epoch3.ckpt" "$EVAL_TR/samples_stage2c_ep3_par32"   "$TR_BED" "[chr12,chr18]" 32 0.0
sample_pairs "$R2C/periodic/epoch3.ckpt" "$EVAL_TR/samples_stage2c_ep3_remdm64" "$TR_BED" "[chr12,chr18]" 64 0.6

$PIXI python "$LONG16" "$EVAL_TR/long16_gm_stage2c_train.json" "$TR_PAIRS" \
  "stage2_par32=$EVAL_TR/samples_stage2_ep3_par32/samples.h5" \
  "stage2c_par32=$EVAL_TR/samples_stage2c_ep3_par32/samples.h5" \
  "stage2c_remdm64=$EVAL_TR/samples_stage2c_ep3_remdm64/samples.h5" | tee "$WORK/summary_gm12878_stage2c_train.txt"

# ==============================================================================
# PART 4: Distribution-matching & sharpening audit across all 8 GM12878 Val arms
# ==============================================================================
echo "=== [PART 4/4] GM12878 distribution-matching & sharpening audit $(date) ==="
$PIXI python /scratch/users/diamant/smfnet_condition/exp8_anneal_span/audit_distribution_metrics.py \
  --title "GM12878 16 kb Val (999 pair windows, R=512, b_m=0)" \
  --crop-width 2048 --workers 8 --ref stage2_par32 \
  --out-dir "$WORK/dist_audit_val" \
  "stage1_par32=$EVAL_VAL/samples_stage1_ep24_par32/samples.h5" \
  "stage2_par32=$EVAL_VAL/samples_stage2_ep3_par32/samples.h5" \
  "stage2_remdm48=$EVAL_VAL/samples_stage2_ep3_remdm48/samples.h5" \
  "stage2_remdm64=$EVAL_VAL/samples_stage2_ep3_remdm64/samples.h5" \
  "stage2c_par32=$EVAL_VAL/samples_stage2c_ep3_par32/samples.h5" \
  "stage2c_remdm48=$EVAL_VAL/samples_stage2c_ep3_remdm48/samples.h5" \
  "stage2c_remdm64=$EVAL_VAL/samples_stage2c_ep3_remdm64/samples.h5" \
  "stage2c_remdm96=$EVAL_VAL/samples_stage2c_ep3_remdm96/samples.h5" | tee "$WORK/summary_gm12878_dist_audit.txt"

echo "=== GM12878 STAGE 2c (+ SELF-COND + REMDM-96 + AUDIT) ALL DONE $(date) ==="
