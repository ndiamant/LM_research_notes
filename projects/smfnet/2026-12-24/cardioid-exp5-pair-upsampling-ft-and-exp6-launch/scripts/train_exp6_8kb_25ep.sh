#!/bin/bash
# Controlled Experiment 6: From-scratch 8 kb SMF (25 epochs, step-matched to Exp 4 ep 24 = 140,400 steps)
# with:
#   1. Balanced co-lineage pair-window enrichment (exp6_pairs_enriched_train_val.bed,
#      background_fraction=0.80 -> 80% standard kept_n2_bg25_8kb_sp4096 + 20% pair_active
#      [10% Same/Mid + 10% distance-matched Disjoint], ~3x relative repeat rate per pair locus)
#   2. Tighter jitter: region_length=12288 (+-1,536 bp around 9,216 bp input / 8,192 bp SMF)
#   3. Unlabelled molecule filter: min_molecule_rate=0.02
#   4. 25 epochs (limit_train_batches=5616 -> 140,400 steps, ~10.3 h on H100), periodic ckpts every 5 ep.
#
# Usage: bash train_exp6_8kb_25ep.sh [smoke]
set -uo pipefail

MODE=${1:-full}
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH
export PIXI_CACHE_DIR=$SCRATCH/pixi-cache
export CONDA_OVERRIDE_CUDA=12.0
export PYTHONFAULTHANDLER=1
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export NUMBA_CACHE_DIR=${L_SCRATCH:-/tmp}/numba_cache_${SLURM_JOB_ID:-interactive}_exp6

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
EXP6_BED=$SCRATCH/smfnet_condition/exp6_8kb_pairs_scratch/exp6_pairs_enriched_train_val.bed

N=cardioid_002_cond_fiberseq_figwig_8kb_alphagenome_1mb_bm_minrate02_pairs20_j1536_unet_attn_muon_ema_k9_dilated_scratch_floor85_25ep
R=$M/$N
LOG=$R.log
EPOCHS=25
LIMITS="+trainer.limit_train_batches=5616"
RESUME=""

if [ "$MODE" = "smoke" ]; then
  R=$SCRATCH/smfnet_condition/exp6_8kb_pairs_scratch/smoke
  rm -rf "$R"
  mkdir -p "$R"
  LOG=$R/smoke.log
  export WANDB_MODE=disabled
  EPOCHS=1
  LIMITS="+trainer.limit_train_batches=20 +trainer.limit_val_batches=5"
elif [ -f "$R/last.ckpt" ] && [ ! -f "$R/periodic/epoch24.ckpt" ]; then
  RESUME="ckpt_path=$R/last.ckpt"
  [ -d "$R/csv" ] && mv "$R/csv" "$R/csv_before_resume_$(date +%s)"
  echo "resuming from $R/last.ckpt" | tee -a "$LOG"
fi

echo "=== train Exp 6 mode=$MODE $N $(date) (job=${SLURM_JOB_ID:-interactive})" | tee -a "$LOG"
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
  data.cfg.background_fraction=0.80 \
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
  model.cfg.warmup_epochs=3 \
  model.cfg.min_lr_fraction=0.85 \
  trainer.max_epochs="$EPOCHS" \
  $LIMITS \
  $RESUME >> "$LOG" 2>&1
rc=$?
echo "=== train Exp 6 mode=$MODE exit $rc $(date)" | tee -a "$LOG"
exit $rc
