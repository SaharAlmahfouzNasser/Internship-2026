#!/bin/bash
#SBATCH -J chimera_maskpool
#SBATCH -A <charge-account>
#SBATCH -q embers
#SBATCH -N 1 -n 4
#SBATCH --mem=24G
#SBATCH -t 4:00:00
#SBATCH -o /path/to/scratch/sage_outputs/chimera/logs/%x_%j.out
# CPU job: pools the challenge's UNI tile features over whole slide / tissue / RNA mask / outside mask / random subset. Resumable.
module load anaconda3
source activate /path/to/scratch/conda_envs/sage
python ~/multimodal_ai_sage/chimera_mask_pool.py /path/to/scratch/chimera_task3 /path/to/scratch/sage_outputs/chimera/mask_pool
