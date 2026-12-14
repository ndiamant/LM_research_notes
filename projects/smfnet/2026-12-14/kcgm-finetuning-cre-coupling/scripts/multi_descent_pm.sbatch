#!/bin/bash
#SBATCH --job-name=kcgm_multi_desc_pm
#SBATCH --partition=btrippe,hns,akundaje,owners
#SBATCH --requeue
#SBATCH -C "GPU_SKU:H100_SXM5|GPU_SKU:A100_SXM4|GPU_SKU:L40S|GPU_SKU:A100_PCIE"
#SBATCH -G 1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --array=0-3
#SBATCH --output=/scratch/users/diamant/smfnet_figwig/kcgm/pilot/multi_desc_pm_%A_%a.out
# Multi-region descent check with each region's objective averaged over its pairs (--pair-mean, so regions
# weigh equally; 2026-12-13), otherwise as multidesc_*: gradient of the partial-r objective summed over the 16 top
# train pair-dense windows (128 reads each), mean over R replicates; held-out change of the objective
# (512 fixed reads) in each train window and in 8 val windows (chr8/chr20, regions_ranked_val.tsv, no
# overlaps) along it. Tasks: 0 REINFORCE eta 1 R=2, 1 REINFORCE R=8, 2 pathwise ODE (all steps) R=2, 3 pathwise R=8.
set -uo pipefail
i=$SLURM_ARRAY_TASK_ID; REPS=(2 8 2 8); N=${REPS[$i]}
if [ $i -lt 2 ]; then EST="--estimator score --etas 1.0"; TAG=score_eta1; else EST="--estimator pathwise --etas 0"; TAG=pw_kall; fi
L=$SCRATCH/smfnet_figwig/kcgm/pilot; R=$SCRATCH/smfnet_figwig
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
export PYTHONPATH=$HOME/repos/SMFNet_kcgm/src PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
P="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
CK=/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095_flow/periodic/epoch24.ckpt
cd $HOME/repos/SMFNet_kcgm && git log -1 --oneline; git diff --stat | tail -1; hostname; nvidia-smi --query-gpu=name --format=csv,noheader; echo "task $i: $TAG reps $N"
$P python scripts/kcgm_pilot.py snr --checkpoint $CK --samples $R/eval16_pairs_train/samples_flow_e25/samples.h5 \
  --pairs $R/long_range/cre_pairs_train1218/cre_pairs.tsv --region chr12:89846910-89865408 \
  --regions chr12:665743-684241 chr12:89846910-89865408 chr12:64608304-64626802 chr12:94228910-94247408 chr12:56112835-56131333 chr12:66038002-66056500 chr12:76020057-76038555 chr12:103865824-103884322 chr12:103098844-103117342 chr18:23969545-23988043 chr18:31669900-31688398 chr12:111759750-111778248 chr12:49690115-49708613 chr12:46162661-46181159 chr18:70148901-70167399 chr12:56619427-56637925  \
  --control-samples $R/eval16_pairs/samples_flow_e25/samples.h5 --control-pairs $R/long_range/cre_pairs_val/cre_pairs.tsv \
  --control-val chr8:98719150-98737648 chr8:142711817-142730315 chr8:128066237-128084735 chr20:4969725-4988223 chr8:128189792-128208290 chr8:100369983-100388481 chr8:85183961-85202459 chr8:102878555-102897053 \
  --out $L/multidesc_pm_${TAG}_r$N --pair-mean --kernels corr $EST --multi-descent --reads 128 --steps 16 --chunk 32 --reps $N 2>&1 | grep --line-buffered -v "Warn\|weights_only\|warn"
echo "=== done $(date)"
