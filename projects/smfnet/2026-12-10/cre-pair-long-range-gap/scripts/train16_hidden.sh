#!/bin/bash
# 16 kb flow with hidden spans (2026-12-10): train16_matched.sh's flow run (e25 recipe, same data and
# settings) plus, in 50% of training reads, one active cCRE (centre +-100 bp, active_ccre_pm100.bed) and
# one random 200 bp span given as no-calls and scored in a separate term with weight LAMBDA. Tests
# whether learning to predict whole elements from the rest of the molecule improves CRE-pair coupling.
# Code 92d8fee (nd_hidden_spans), detached in SMFNet_hiddenspan_runs.
# Usage: train16_hidden.sh LAMBDA [SMOKE=1: 30 steps into $SCRATCH/smfnet_figwig/recipe/smoke16_hidden_w<LAMBDA>]
# Resumes from last.ckpt if rerun.
set -uo pipefail
LAMBDA=$1
GEN=flow
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH
export PIXI_CACHE_DIR=$SCRATCH/pixi-cache PYTHONFAULTHANDLER=1 CONDA_OVERRIDE_CUDA=12.0
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export NUMBA_CACHE_DIR=${L_SCRATCH:-/tmp}/numba_cache_${SLURM_JOB_ID:-local}
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
export CODE=$HOME/repos/SMFNet_hiddenspan_runs  # detached at 92d8fee
cd $CODE && git log -1 --oneline; hostname; nvidia-smi --query-gpu=name --format=csv,noheader
export PYTHONPATH=$CODE/src
M=/scratch/users/diamant/smf_models
F=$SCRATCH/fiberseq/GM12878
FASTA=/scratch/groups/btrippe/ndiamant/reference/hg38.fa
PROC="model.cfg.generative_process=flow_matching model.cfg.hidden_span_read_fraction=0.5 model.cfg.hidden_span_loss_weight=$LAMBDA"
EPOCHS=25
N=GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095_flow_hidden50_w$LAMBDA
R=$M/$N
LIMITS=""
if [ "${SMOKE:-0}" = 1 ]; then
  R=$SCRATCH/smfnet_figwig/recipe/smoke16_hidden_w$LAMBDA; rm -rf $R; mkdir -p $R; export WANDB_MODE=disabled
  LIMITS="+trainer.limit_train_batches=30 +trainer.limit_val_batches=5 stop_after_epochs=1"
fi
DATA="data=figwig data.cfg.fasta_path=$FASTA \
  data.cfg.figwig_dir=$F/figwig data.cfg.regions_bed=$F/kept_windows.bed data.cfg.cre_bed=$F/active_ccre_pm100.bed \
  data.cfg.region_length=18498 data.cfg.model_input_length=18432 data.cfg.dna_flank=1024 \
  data.cfg.min_read_fraction=0.75 data.cfg.min_overlap=500 data.cfg.min_spanning_molecules=32 \
  \"data.cfg.train_chrm=[chr2,chr4,chr5,chr7,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr21,chr22,chrX]\" \
  \"data.cfg.val_chrm=[chr8,chr20]\" \"data.cfg.test_chrm=[chr1,chr3,chr6]\""
RESUME=""
if [ -f $R/last.ckpt ] && [ ! -f $R/periodic/epoch$((EPOCHS - 1)).ckpt ]; then
  RESUME="ckpt_path=$R/last.ckpt"; mv $R/csv $R/csv_before_resume_$(date +%s); echo "resuming"
fi
if [ ! -f $R/periodic/epoch$((EPOCHS - 1)).ckpt ]; then
  echo "=== train $N $GEN smoke=${SMOKE:-0} $(date)"
  eval $PIXI python scripts/train.py hydra.run.dir=$R wandb_logger.save_dir=/scratch/users/diamant/wandb \
      wandb_logger.name=$N checkpoint_every_n_epochs=5 log_mask_rate_bins=true assay_type=fiberseq_m6a \
      $DATA data.cfg.batch_size=32 data.cfg.reads_per_region=32 data.cfg.num_workers=7 \
      model.cfg.input_length=18432 model.cfg.cnn_config.dna_flank=1024 \
      model.cfg.cnn_config.dna_encoder_type=alphagenome model.cfg.cnn_config.smf_body_type=unet \
      model.cfg.cnn_config.unet_norm=read model.cfg.cnn_config.unet_attention_layers=2 \
      model.cfg.cnn_config.unet_cross_attention=true \
      alphagenome_weights=/scratch/users/diamant/alphagenome_pytorch/model_all_folds.safetensors \
      model.cfg.optimizer=muon model.cfg.muon_lr=0.01 ema_decay=0.999 \
      model.cfg.cnn_config.unet_kernel_size=9 "model.cfg.cnn_config.unet_down_dilations=[4,4,2,1,1,1,1]" \
      model.cfg.cnn_config.unet_fused_norm=true model.cfg.cnn_config.unet_channels_last=true \
      model.cfg.cnn_config.output_conv_matmul=true \
      $PROC trainer.max_epochs=$EPOCHS model.cfg.warmup_epochs=2.5 model.cfg.min_lr_fraction=0.85 \
      model.cfg.adamw_beta2=0.95 $LIMITS $RESUME >> $R.log 2>&1
  echo "=== train exit $? $(date)"
fi
