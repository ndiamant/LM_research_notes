# SMF option-B evaluation (2026-11-28): v1 = TF target 0.11%, Fiber-seq bands; v2 = TF target 0.33%, wide bands.
set -euo pipefail
E=/scratch/users/diamant/smf_optionB_2026-11-27/eval; S=/scratch/users/diamant; M=$S/mesc_validation/covariation_windows
cd $E/code; export PYTHONPATH=$E/code
PY=/home/groups/btrippe/diamant/miniforge/envs/hmm/bin/python; BIO=/home/groups/btrippe/diamant/miniforge/envs/smf_clean/bin/python
C8=$M/chr8-512-valid90-reads10; C16=$M/chr16-512-valid90-reads10; F8=$M/footprint_chr8-512-valid90-reads10; F16=$M/footprint_chr16-512-valid90-reads10
NAMES=(smfB_v1_ag smfB_v1_sf smfB_v2_ag smfB_v2_sf); LABELS=(v1-AG v1-SF v2-AG v2-SF)
RUNS=($S/2026-11-27_smf_optionB_kl300_alphagenome_bf16 $S/2026-11-27_smf_optionB_kl300_constant_prior
      $S/2026-11-28_smf_optionB_kl300_tfmap_wideband_alphagenome_bf16 $S/2026-11-28_smf_optionB_kl300_tfmap_wideband_constant_prior)
BASE_RUN=$S/2026-11-06_fixed_blocks_tapered_histone_global_kl3_map_targets_alphagenome_clip_ema_bf16
RUNARGS=(); NAMEARGS=(); SEGARGS=()
for i in 0 1 2 3; do
  RUNARGS+=(--model "${NAMES[$i]}=${RUNS[$i]}:${LABELS[$i]}"); NAMEARGS+=(--model "${NAMES[$i]}:${LABELS[$i]}")
  SEGARGS+=(--segments "${NAMES[$i]}:MAP=$E/viterbi/viterbi_segments_${NAMES[$i]}.tsv.gz")
done
