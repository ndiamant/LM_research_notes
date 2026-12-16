#!/bin/bash
# Smoke test of nd_condition (2026-12-16): the 2 kb recipe config (fused norm, channels-last,
# compiled) with num_conditions=2 on GM12878 pooled with itself, init from the recipe's epoch 99.
set -uo pipefail
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache
export CONDA_OVERRIDE_CUDA=12.0 PYTHONFAULTHANDLER=1 WANDB_MODE=offline
export NUMBA_CACHE_DIR=${L_SCRATCH_JOB:-/tmp}/numba_cache
CODE=$HOME/repos/SMFNet_condition; cd $CODE; git log -1 --oneline
export PYTHONPATH=$CODE/src
F=$SCRATCH/fiberseq/GM12878
R=$SCRATCH/smfnet_condition/smoke/run
INIT=/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated_recipe_floor85_100ep/periodic/epoch99.ckpt
pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml python scripts/train.py \
  hydra.run.dir=$R wandb_logger.save_dir=$R wandb_logger.name=smoke assay_type=fiberseq_m6a \
  data=figwig data.cfg.fasta_path=/scratch/groups/btrippe/ndiamant/reference/hg38.fa \
  data.cfg.figwig_dir=$F/figwig "data.cfg.condition_figwig_dirs=[$F/figwig]" data.cfg.regions_bed=$F/kept_windows.bed \
  data.cfg.region_length=2114 data.cfg.model_input_length=2048 data.cfg.min_overlap=500 data.cfg.min_spanning_molecules=32 \
  "data.cfg.train_chrm=[chr21,chr22]" "data.cfg.val_chrm=[chr20]" "data.cfg.test_chrm=[chr1]" \
  data.cfg.max_regions_per_split=3000 data.cfg.num_workers=7 \
  model.cfg.cnn_config.dna_encoder_type=alphagenome model.cfg.cnn_config.smf_body_type=unet \
  model.cfg.cnn_config.unet_norm=read model.cfg.cnn_config.unet_attention_layers=2 \
  model.cfg.cnn_config.unet_cross_attention=true \
  alphagenome_weights=/scratch/users/diamant/alphagenome_pytorch/model_all_folds.safetensors \
  model.cfg.optimizer=muon model.cfg.muon_lr=0.01 ema_decay=0.999 \
  model.cfg.cnn_config.unet_kernel_size=9 "model.cfg.cnn_config.unet_down_dilations=[4,4,2,1,1,1,1]" \
  model.cfg.cnn_config.unet_fused_norm=true model.cfg.cnn_config.unet_channels_last=true \
  model.cfg.cnn_config.output_conv_matmul=true \
  model.cfg.cnn_config.num_conditions=2 model.cfg.condition_dropout=0.1 \
  init_weights=$INIT model.cfg.min_lr_fraction=0.85 model.cfg.warmup_epochs=1 \
  trainer.max_epochs=2 +trainer.limit_train_batches=20 +trainer.limit_val_batches=4
echo "exit $?"
