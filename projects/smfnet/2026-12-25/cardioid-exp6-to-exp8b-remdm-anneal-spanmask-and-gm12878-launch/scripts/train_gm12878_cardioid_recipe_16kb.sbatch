#!/bin/bash
#SBATCH --job-name=gm16_cardioid_rec
#SBATCH --partition=btrippe,hns
#SBATCH -C GPU_SKU:H100_SXM5
#SBATCH -G 1
#SBATCH --cpus-per-task=8
#SBATCH --mem=125G
#SBATCH --time=1-12:00:00
#SBATCH --output=/scratch/users/diamant/smfnet_figwig/gm12878_cardioid_recipe/train_gm12878_cardioid_recipe_%j.out

bash /scratch/users/diamant/smfnet_figwig/gm12878_cardioid_recipe/train_gm12878_cardioid_recipe_16kb.sh
