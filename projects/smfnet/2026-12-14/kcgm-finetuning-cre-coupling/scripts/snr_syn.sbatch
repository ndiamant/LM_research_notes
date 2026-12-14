#!/bin/bash
#SBATCH --job-name=kcgm_snr_syn
#SBATCH --partition=btrippe,hns,akundaje,owners
#SBATCH --requeue
#SBATCH -C "GPU_SKU:H100_SXM5|GPU_SKU:A100_SXM4|GPU_SKU:L40S|GPU_SKU:A100_PCIE"
#SBATCH -G 1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:30:00
#SBATCH --array=0-1
#SBATCH --output=/scratch/users/diamant/smfnet_figwig/kcgm/pilot/snr_syn_%A_%a.out
# Gradient SNR vs reads per batch (2026-12-13): LOO correlation objective and pair-energy MMD,
# flow e25, eta 1, 16 steps, 16 replicates, region chr12:89846910-89865408 synthetic target: pair (1,3) tilted, beta 0.5, as synth3.
set -uo pipefail
READS=(128 512); N=${READS[$SLURM_ARRAY_TASK_ID]}
K=$SCRATCH/smfnet_figwig/kcgm; L=$K/pilot; R=$SCRATCH/smfnet_figwig
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
export PYTHONPATH=$HOME/repos/SMFNet_kcgm/src PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
P="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
CK=/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095_flow/periodic/epoch24.ckpt
cd $HOME/repos/SMFNet_kcgm && git log -1 --oneline; hostname; nvidia-smi --query-gpu=name --format=csv,noheader; echo "reads $N"
$P python scripts/kcgm_pilot.py snr --checkpoint $CK --samples $R/eval16_pairs_train/samples_flow_e25/samples.h5 \
  --pairs $R/long_range/cre_pairs_train1218/cre_pairs.tsv --region chr12:89846910-89865408 --out $L/snr_syn_n$N --synthetic-pair 1 3 --synthetic-beta 0.5 \
  --kernels corr pair_energy --etas 1.0 --reads $N --steps 16 --chunk 64 --reps 16 2>&1 | grep --line-buffered -v "Warn\|weights_only\|warn"
echo "=== done $(date)"
