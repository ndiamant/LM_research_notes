#!/bin/bash
# Option-B single-TF HMM (TF 15-60 with 10 bp open spacers, no chaining; other_long 61-100; tapered 100-190 histone,
# mode 147, 40 bp edges; tied blocks; learned +-3 bp context offsets; global normalization) trained on the
# mESC SMF data (DataConfig defaults: ONT_mESC_acRegions.h5, mm10, cg_gc_accessibility, val chr8/chr16; train
# excludes chr1/3/6). V2 (2026-11-28): wider emission bands for SMF (open [0.01,0.45], closed [0.45,0.999]); the v1 runs saturated at open 0.05 and TF 0.995. Identical model flags to 2026-11-17_fiber_hist190_tf60_ol61_kl300_alphagenome_bf16, minus the
# Fiber-seq data block. Usage: train_optionB.sh RUN_DIR PRIOR(alphagenome|constant) KL EPOCHS OPEN TF OL HIST
set -euo pipefail
R=$1; PRIOR=$2; KL=$3; EPOCHS=$4; OPEN=$5; TF=$6; OL=$7; HIST=$8
S=/scratch/users/diamant
cd $R/code; export PYTHONPATH=$R/code
rm -rf "$R/checkpoints"   # owners preemption requeues from scratch
hostname; nvidia-smi --query-gpu=name --format=csv,noheader
echo "targets open/TF/other_long/histone = $OPEN/$TF/$OL/$HIST, KL $KL, prior $PRIOR, epochs $EPOCHS"
/home/groups/btrippe/diamant/miniforge/envs/hmm/bin/python -m smf_hmm.cli.train hydra.run.dir=$R \
  transition=fixed_blocks_single_tf_tapered_histone \
  "transition.block_specs=[{name:TF,min_duration:15,max_duration:60,occupancy:$TF},{name:other_long,min_duration:61,max_duration:100,occupancy:$OL},{name:histone,min_duration:100,max_duration:190,occupancy:$HIST,duration_mode:147,duration_scale:15.0,exit_tail_length:40}]" \
  transition.spacer_length=10 'transition.spaced_blocks=[TF]' transition.spacer_repeat_probability=0.0 'transition.tied_blocks=[TF,other_long,histone]' \
  emission.open_protected_probability=0.3 'emission.open_band=[0.01,0.45]' 'emission.closed_band=[0.45,0.999]' \
  'emission.single_tf_ordered_groups=[{name:TF,protected_probability:0.95,min_protected_probability:0.85},{name:other_long,protected_probability:0.97},{name:histone,protected_probability:0.98}]' \
  emission.histone_edge_width=40 emission.histone_edge_protected_probability=0.7 emission.histone_edge_floor=0.2 \
  emission.context_offset_k=3 \
  prior.normalization=global prior.architecture=$PRIOR \
  prior.alphagenome_checkpoint=$S/models/alphagenome-all-folds prior.alphagenome_blocks=3 \
  prior.alphagenome_adapter_features=64 prior.alphagenome_compute_dtype=bfloat16 \
  'prior.conv_features=[128,128]' prior.kernel_size=9 \
  optimizer.lr=0.001 optimizer.clip_norm=1.0 optimizer.ema_decay=0.999 \
  trainer.num_epochs=$EPOCHS trainer.verbose=true trainer.print_every=100 trainer.target_dtype=float32 \
  objective.prior_occupancy_kl_weight=$KL \
  'objective.prior_occupancy_group_labels=[open,TF,other_long,histone]' \
  "objective.prior_occupancy_target_rates=[$OPEN,$TF,$OL,$HIST]" \
  wandb.enabled=true wandb.save_dir=$S/wandb_tmp wandb.run_name=$(basename $R) \
  > $R/train.log 2>&1
echo "[$(date +%T)] train done"
