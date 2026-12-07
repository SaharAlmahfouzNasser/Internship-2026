#!/bin/bash
#SBATCH -A <charge-account>
#SBATCH -q inferno
#SBATCH -N 1 -n 8
#SBATCH --mem=32G
#SBATCH -t 6:00:00
#SBATCH -o /path/to/scratch/sage_outputs/run27/%x_%j.out
# usage: sbatch -J <name> run27B_phx.sbatch <cohort> <out dir> [--smoke]
module load anaconda3
source activate /path/to/scratch/conda_envs/sage
export OMP_NUM_THREADS=8 PYTHONUNBUFFERED=1
cd ~/scratch/run27_code && python run27_partB_a1.py "$@"
