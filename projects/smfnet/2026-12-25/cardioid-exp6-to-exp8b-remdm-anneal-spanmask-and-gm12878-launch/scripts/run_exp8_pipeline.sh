#!/bin/bash
# Sequential 3-stage pipeline (~3.5 h total on H100 job 57014628):
#   Stage 1 (~28 min): Exp 7 ReMDM schedule sweep (remask=0.6 at 64 & 96 steps, R=512).
#   Stage 2 (~1.4 h) : Exp 8a — WSD LR-annealing cooldown off Exp 7 ep24 (min_lr_fraction=0.05, 4x2000 steps) + full eval.
#   Stage 3 (~1.5 h) : Exp 8b — WSD LR-annealing cooldown + contiguous span masking (smf_span_mask_prob=0.5, [250,1500] bp) + full eval (incl. All\B->B!).
set -euo pipefail

export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH
export PIXI_CACHE_DIR=$SCRATCH/pixi-cache
export CONDA_OVERRIDE_CUDA=12.0
export PYTHONFAULTHANDLER=1
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export NUMBA_CACHE_DIR=${L_SCRATCH:-/tmp}/numba_cache_${SLURM_JOB_ID:-interactive}_exp8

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
EXP5_OUT=$SCRATCH/smfnet_condition/exp5_pairs_ft
EXP6_BED=$SCRATCH/smfnet_condition/exp6_8kb_pairs_scratch/exp6_pairs_enriched_train_val.bed
OUT=$SCRATCH/smfnet_condition/exp8_anneal_span
mkdir -p "$OUT"

VAL_TSV=/scratch/users/diamant/smfnet_condition/cre_pairs_val_8kb/pairs_val_1to7kb.tsv
TR_TSV=$EXP5_OUT/pairs_train1218_1to7kb.tsv
INIT=$M/cardioid_002_cond_fiberseq_figwig_8kb_alphagenome_1mb_bm_minrate02_pairs50_j1536_unet_attn_muon_ema_k9_dilated_scratch_floor85_25ep/periodic/epoch24.ckpt

# ==============================================================================
# STAGE 1: ReMDM Schedule Sweep on Exp 7
# ==============================================================================
echo "=== [STAGE 1/3] Exp 7 ReMDM sweep (64 & 96 steps, r=0.6) $(date) ==="
$PIXI python "$OUT/eval_remdm_sweep_exp7.py" | tee "$OUT/summary_stage1_remdm_sweep.txt"

# ==============================================================================
# STAGE 2: Exp 8a — WSD LR-Annealing Cooldown off Exp 7 ep24
# ==============================================================================
N8A=cardioid_002_cond_8kb_exp8a_anneal_cooldown
R8A=$M/$N8A
LOG8A=$R8A.log
echo "=== [STAGE 2/3] Train Exp 8a (WSD LR annealing to 0.05x) $(date) ===" | tee -a "$LOG8A"
$PIXI python scripts/train.py \
  hydra.run.dir="$R8A" \
  wandb_logger.save_dir=/scratch/users/diamant/wandb \
  wandb_logger.name="$N8A" \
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
  model.cfg.min_lr_fraction=0.05 \
  trainer.max_epochs=4 \
  +trainer.limit_train_batches=2000 \
  init_weights="$INIT" >> "$LOG8A" 2>&1

CKPT8A=$R8A/periodic/epoch3.ckpt
echo "=== [STAGE 2/3] Eval Exp 8a (Val + Train LL/Samp + R=512 + 1,500 peaks) $(date) ==="
$PIXI python "$EXP5_OUT/score_pairs_any.py" --checkpoint "$CKPT8A" --pairs-tsv "$VAL_TSV" --out-prefix "$OUT/scores_val_exp8a_ep3" --reads 128
$PIXI python "$EXP5_OUT/score_pairs_any.py" --checkpoint "$CKPT8A" --pairs-tsv "$TR_TSV" --out-prefix "$OUT/scores_tr1218_exp8a_ep3" --reads 128
$PIXI python "$OUT/eval_exp8_model.py" \
  --run-dir "$R8A" --ckpt "$CKPT8A" --tag "Exp8a_anneal" --prefix "exp8a" \
  --val-prefix "$OUT/scores_val_exp8a_ep3" --tr-prefix "$OUT/scores_tr1218_exp8a_ep3" | tee "$OUT/summary_stage2_exp8a.txt"

# ==============================================================================
# STAGE 3: Exp 8b — WSD LR-Annealing Cooldown + Contiguous Span Masking
# ==============================================================================
N8B=cardioid_002_cond_8kb_exp8b_anneal_spanmask
R8B=$M/$N8B
LOG8B=$R8B.log
echo "=== [STAGE 3/3] Train Exp 8b (WSD LR annealing + span mask 0.5, [250,1500]) $(date) ===" | tee -a "$LOG8B"
$PIXI python scripts/train.py \
  hydra.run.dir="$R8B" \
  wandb_logger.save_dir=/scratch/users/diamant/wandb \
  wandb_logger.name="$N8B" \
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
  model.cfg.warmup_epochs=0.25 \
  model.cfg.min_lr_fraction=0.05 \
  trainer.max_epochs=4 \
  +trainer.limit_train_batches=2000 \
  init_weights="$INIT" >> "$LOG8B" 2>&1

CKPT8B=$R8B/periodic/epoch3.ckpt
echo "=== [STAGE 3/3] Eval Exp 8b (Val + Train LL/Samp + R=512 incl All\\B->B + 1,500 peaks) $(date) ==="
$PIXI python "$EXP5_OUT/score_pairs_any.py" --checkpoint "$CKPT8B" --pairs-tsv "$VAL_TSV" --out-prefix "$OUT/scores_val_exp8b_ep3" --reads 128
$PIXI python "$EXP5_OUT/score_pairs_any.py" --checkpoint "$CKPT8B" --pairs-tsv "$TR_TSV" --out-prefix "$OUT/scores_tr1218_exp8b_ep3" --reads 128
$PIXI python "$OUT/eval_exp8_model.py" \
  --run-dir "$R8B" --ckpt "$CKPT8B" --tag "Exp8b_anneal_span" --prefix "exp8b" \
  --val-prefix "$OUT/scores_val_exp8b_ep3" --tr-prefix "$OUT/scores_tr1218_exp8b_ep3" --all-minus-b | tee "$OUT/summary_stage3_exp8b.txt"

echo "=== EXP 8 PIPELINE (STAGES 1-3) ALL DONE $(date) ==="
