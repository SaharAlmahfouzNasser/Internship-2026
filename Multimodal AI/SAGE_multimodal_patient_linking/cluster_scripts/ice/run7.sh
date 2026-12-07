#!/bin/bash
#SBATCH -A cse -q coc-ice -p ice-cpu -N1 --ntasks=1 --cpus-per-task=4 --mem=16G -t 01:00:00 -J run7
#SBATCH -o /home/hice1/%u/scratch/runs_nov25/%x_%j.out
cd ~/scratch/runs_nov25/code && ~/scratch/conda_envs/stain_enc/bin/python run7_leave_one_out.py ../run1/embeddings.pkl ../run7
