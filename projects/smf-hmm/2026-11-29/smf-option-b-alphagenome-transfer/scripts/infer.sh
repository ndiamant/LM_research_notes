#!/bin/bash
source /scratch/users/diamant/smf_optionB_2026-11-27/eval/common.sh
i=$SLURM_ARRAY_TASK_ID; n=${NAMES[$i]}
for D in $C8 $C16 $F8 $F16; do
  for mode in x1 prior; do
    if [ $mode = prior ]; then out=$D/posteriors/${n}_prior.h5; flag=--prior-only; else out=$D/posteriors/$n.h5; flag=""; fi
    if [ -f $out ]; then echo "exists $out"; continue; fi
    $PY -m smf_hmm.cli.infer_posterior $D/dataset.h5 $out --checkpoint-dir ${RUNS[$i]}/checkpoints \
      --assay-type cg_gc_accessibility --batch-size 32 $flag
    echo "[$(date +%T)] $out"
  done
done
