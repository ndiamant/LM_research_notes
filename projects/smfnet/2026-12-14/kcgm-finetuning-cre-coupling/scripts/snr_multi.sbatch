#!/bin/bash
#SBATCH --job-name=kcgm_snr_multi
#SBATCH --partition=btrippe,hns,akundaje,owners
#SBATCH --requeue
#SBATCH -C "GPU_SKU:H100_SXM5|GPU_SKU:A100_SXM4|GPU_SKU:L40S|GPU_SKU:A100_PCIE"
#SBATCH -G 1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --array=0-1
#SBATCH --output=/scratch/users/diamant/smfnet_figwig/kcgm/pilot/snr_multi_%A_%a.out
# Gradient SNR with the gradient summed over 16 train pair-dense windows (top of regions_ranked.tsv,
# from pick_regions_all.py), 128 reads each, flow e25, eta 1, 16 steps, 16 replicates (2026-12-13).
set -uo pipefail
KERNELS=(corr pair_energy); KN=${KERNELS[$SLURM_ARRAY_TASK_ID]}
K=$SCRATCH/smfnet_figwig/kcgm; L=$K/pilot; R=$SCRATCH/smfnet_figwig
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
export PYTHONPATH=$HOME/repos/SMFNet_kcgm/src PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
P="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
CK=/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095_flow/periodic/epoch24.ckpt
cd $HOME/repos/SMFNet_kcgm && git log -1 --oneline; git diff --stat; hostname; nvidia-smi --query-gpu=name --format=csv,noheader; echo "kernel $KN"
$P python scripts/kcgm_pilot.py snr --checkpoint $CK --samples $R/eval16_pairs_train/samples_flow_e25/samples.h5 \
  --pairs $R/long_range/cre_pairs_train1218/cre_pairs.tsv --region chr12:89846910-89865408 \
  --regions chr12:665743-684241 chr12:89846910-89865408 chr12:64608304-64626802 chr12:94228910-94247408 chr12:56112835-56131333 chr12:66038002-66056500 chr12:76020057-76038555 chr12:103865824-103884322 chr12:103098844-103117342 chr18:23969545-23988043 chr18:31669900-31688398 chr12:111759750-111778248 chr12:49690115-49708613 chr12:46162661-46181159 chr18:70148901-70167399 chr12:56619427-56637925  \
  --out $L/snr_multi16_$KN --kernels $KN --etas 1.0 --reads 128 --steps 16 --chunk 64 --reps 16 2>&1 | grep --line-buffered -v "Warn\|weights_only\|warn"
echo "=== done $(date)"
