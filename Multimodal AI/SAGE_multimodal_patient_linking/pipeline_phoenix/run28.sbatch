#!/bin/bash
#SBATCH -A cse -q coc-ice -p ice-cpu -N1 --ntasks=1 --cpus-per-task=8 --mem=32G -t 04:00:00
#SBATCH -o /home/hice1/%u/scratch/runs_nov27/%x_%j.out
# usage: sbatch -J <name> run28.sbatch <out dir> [--smoke]
S=$HOME/scratch
export HF_HOME=$S/stain_ice/hf_cache HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1
export OMP_NUM_THREADS=8 PYTHONUNBUFFERED=1
cd $S/runs_nov27/code && $S/conda_envs/stain_enc/bin/python run28_concept_scores.py "$@"
