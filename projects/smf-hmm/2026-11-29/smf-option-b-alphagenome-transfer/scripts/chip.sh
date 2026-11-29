#!/bin/bash
source /scratch/users/diamant/smf_optionB_2026-11-27/eval/common.sh
for D in $C8 $C16 $F8 $F16; do
  P=$D/posteriors; args=()
  for n in ${NAMES[@]}; do args+=(--prediction $n=$P/$n.h5 --prediction ${n}_prior=$P/${n}_prior.h5); done
  $BIO -m evaluation.tf_chip.analyze_covariation $D/dataset.h5 "${args[@]}" \
    --prediction alphagenome_tapered=$P/alphagenome_tapered.h5 --prediction alphagenome_tapered_prior=$P/alphagenome_tapered_prior.h5 \
    --prediction phase_type=$P/phase_type.h5 --output-dir $D/analysis_smf_optionB_2026-11-28
  echo "[$(date +%T)] done $(basename $D)"
done
