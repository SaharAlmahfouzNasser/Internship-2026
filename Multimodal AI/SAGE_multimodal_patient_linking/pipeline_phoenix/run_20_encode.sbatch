#!/bin/bash
#SBATCH -J stain_encode
#SBATCH -A <charge-account>
#SBATCH -q embers
#SBATCH -p gpu-v100,gpu-rtx6000
#SBATCH --gres=gpu:1
#SBATCH -N 1 -c 8 --mem-per-cpu=4G
#SBATCH -t 01:00:00
#SBATCH -o /path/to/scratch/stain_encode_%j.out

# Finishes Step 4 of notebook 20 (the slides without a file in stain_study/arms/). Safe to resubmit: finished slides are skipped.
# Submit:  cd ~/multimodal_ai_sage && sbatch run_20_encode.sbatch
# Progress: ls /path/to/scratch/sage_outputs/stain_study/arms/ | grep -v tmp | wc -l     (198 = done)
cd ~/multimodal_ai_sage
module load anaconda3
source activate /path/to/scratch/conda_envs/sage
jupyter nbconvert --to notebook --execute 20_encode_remaining.ipynb \
    --output /path/to/scratch/stain_encode_executed_${SLURM_JOB_ID}.ipynb \
    --ExecutePreprocessor.timeout=-1
