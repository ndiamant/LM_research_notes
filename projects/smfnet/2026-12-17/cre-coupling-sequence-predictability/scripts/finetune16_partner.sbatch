#!/bin/bash
#SBATCH --partition=btrippe,hns,akundaje,owners
#SBATCH --requeue
#SBATCH -C "GPU_SKU:H100_SXM5|GPU_SKU:A100_SXM4"
#SBATCH -G 1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=05:00:00
#SBATCH --output=/scratch/users/diamant/smfnet_figwig/recipe/finetune16_partner_%x_%j.out
# finetune16_partner.sh MODE as a job (the control runs here while the partner run uses the interactive
# L40S); resumes from last.ckpt when requeued after preemption.
WORKERS=7 bash /scratch/users/diamant/smfnet_figwig/recipe/finetune16_partner.sh "$1"
