#!/bin/bash
#SBATCH -J stain_encode
#SBATCH -A cse
#SBATCH -q coc-ice
#SBATCH -p ice-gpu
#SBATCH --gres=gpu:rtx_6000:1
#SBATCH -N 1 -c 8 --mem=32G
#SBATCH -t 01:30:00
#SBATCH -o /path/to/ice_home/scratch/stain_encode_%j.out
source /path/to/ice_home/miniconda3/etc/profile.d/conda.sh
conda activate /path/to/ice_home/scratch/conda_envs/stain_enc
nvidia-smi
cd /path/to/ice_home/scratch/stain_ice/code
python encode_desktop.py --root /path/to/ice_home/scratch/stain_ice --workers 8
