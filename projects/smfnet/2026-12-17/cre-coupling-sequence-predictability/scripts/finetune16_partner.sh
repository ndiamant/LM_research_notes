#!/bin/bash
# Fine-tune the 16 kb flow e25 model with partner-only reads (2026-12-11). In 25% of training reads the
# network sees only one active cCRE's calls (centre +-100 bp, at t = 1) and predicts another cCRE >= 2 kb
# away (separate per-target-call term, weight 1); 25% of those reads hide the partner too (control for
# what the partner tells). MODE=control runs the same fine-tune with the standard objective only.
# Start: flow e25 EMA weights (init_weights; fresh optimizer). Micro-batch 16 x 32 reads with 2-step
# gradient accumulation (the recipe's 32 x 32; the full batch peaked at 78.5 GB). 4 "epochs" of
# FT_BATCHES micro-batches (default 2000: 32k regions each; the 2026-12-11 runs used 3000), Muon lr 0.0085 (e25's final lr) with
# 0.25-epoch warmup, cosine to 85%. Validation on the first 150 val batches each epoch.
# Code b2bff4a (nd_partner_only), detached in SMFNet_partner_runs.
# Usage: finetune16_partner.sh partner|control [SMOKE=1: 30 steps into recipe/smoke16_ft_<MODE>]
set -uo pipefail
MODE=$1
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH
export PIXI_CACHE_DIR=$SCRATCH/pixi-cache PYTHONFAULTHANDLER=1 CONDA_OVERRIDE_CUDA=12.0
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export NUMBA_CACHE_DIR=${L_SCRATCH:-/tmp}/numba_cache_${SLURM_JOB_ID:-local}
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
export CODE=$HOME/repos/SMFNet_partner_runs  # detached at b2bff4a
cd $CODE && git log -1 --oneline; hostname; nvidia-smi --query-gpu=name --format=csv,noheader
export PYTHONPATH=$CODE/src
M=/scratch/users/diamant/smf_models
B=GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095_flow
INIT=$M/$B/periodic/epoch24.ckpt
F=$SCRATCH/fiberseq/GM12878
FASTA=/scratch/groups/btrippe/ndiamant/reference/hg38.fa
case $MODE in
  partner) PROC="model.cfg.partner_only_read_fraction=0.25 model.cfg.partner_only_loss_weight=1.0";;
  control) PROC="";;
  *) echo "MODE must be partner or control"; exit 1;;
esac
WORKERS=${WORKERS:-3}
EPOCHS=4
N=${B}_ft_${MODE}
R=$M/$N
LIMITS="+trainer.limit_train_batches=${FT_BATCHES:-2000} +trainer.limit_val_batches=150"
if [ "${SMOKE:-0}" = 1 ]; then
  R=$SCRATCH/smfnet_figwig/recipe/smoke16_ft_$MODE; rm -rf $R; mkdir -p $R; export WANDB_MODE=disabled
  LIMITS="+trainer.limit_train_batches=30 +trainer.limit_val_batches=5 stop_after_epochs=1"
fi
DATA="data=figwig data.cfg.fasta_path=$FASTA \
  data.cfg.figwig_dir=$F/figwig data.cfg.regions_bed=$F/kept_windows.bed data.cfg.cre_bed=$F/active_ccre_pm100.bed \
  data.cfg.region_length=18498 data.cfg.model_input_length=18432 data.cfg.dna_flank=1024 \
  data.cfg.min_read_fraction=0.75 data.cfg.min_overlap=500 data.cfg.min_spanning_molecules=32 \
  \"data.cfg.train_chrm=[chr2,chr4,chr5,chr7,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr21,chr22,chrX]\" \
  \"data.cfg.val_chrm=[chr8,chr20]\" \"data.cfg.test_chrm=[chr1,chr3,chr6]\""
START="init_weights=$INIT"
if [ -f $R/last.ckpt ] && [ ! -f $R/periodic/epoch$((EPOCHS - 1)).ckpt ]; then
  START="ckpt_path=$R/last.ckpt"; mv $R/csv $R/csv_before_resume_$(date +%s); echo "resuming"
fi
if [ ! -f $R/periodic/epoch$((EPOCHS - 1)).ckpt ]; then
  echo "=== finetune $N smoke=${SMOKE:-0} $(date)"
  eval $PIXI python scripts/train.py hydra.run.dir=$R wandb_logger.save_dir=/scratch/users/diamant/wandb \
      wandb_logger.name=$N checkpoint_every_n_epochs=1 assay_type=fiberseq_m6a \
      $DATA data.cfg.batch_size=16 data.cfg.reads_per_region=32 data.cfg.num_workers=$WORKERS \
      +trainer.accumulate_grad_batches=2 \
      model.cfg.input_length=18432 model.cfg.cnn_config.dna_flank=1024 \
      model.cfg.cnn_config.dna_encoder_type=alphagenome model.cfg.cnn_config.smf_body_type=unet \
      model.cfg.cnn_config.unet_norm=read model.cfg.cnn_config.unet_attention_layers=2 \
      model.cfg.cnn_config.unet_cross_attention=true \
      alphagenome_weights=/scratch/users/diamant/alphagenome_pytorch/model_all_folds.safetensors \
      model.cfg.optimizer=muon model.cfg.muon_lr=0.0085 ema_decay=0.999 \
      model.cfg.cnn_config.unet_kernel_size=9 "model.cfg.cnn_config.unet_down_dilations=[4,4,2,1,1,1,1]" \
      model.cfg.cnn_config.unet_fused_norm=true model.cfg.cnn_config.unet_channels_last=true \
      model.cfg.cnn_config.output_conv_matmul=true model.cfg.generative_process=flow_matching \
      $PROC trainer.max_epochs=$EPOCHS model.cfg.warmup_epochs=0.25 model.cfg.min_lr_fraction=0.85 \
      model.cfg.adamw_beta2=0.95 $LIMITS $START >> $R.log 2>&1
  echo "=== finetune exit $? $(date)"
fi
