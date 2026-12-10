#!/bin/bash
#SBATCH --partition=btrippe,hns,owners
#SBATCH --requeue
#SBATCH -C GPU_SKU:H100_SXM5
#SBATCH -G 1
#SBATCH --cpus-per-task=8
#SBATCH --mem=125G
#SBATCH --time=16:00:00
#SBATCH --output=/scratch/users/diamant/smfnet_figwig/recipe/train16_hidden_%x_%j.out
# train16_hidden.sh LAMBDA as a job (about 11 h; peak 78.5 GB in the smoke test); resumes from
# last.ckpt when requeued after preemption on owners.
bash /scratch/users/diamant/smfnet_figwig/recipe/train16_hidden.sh "$1"
