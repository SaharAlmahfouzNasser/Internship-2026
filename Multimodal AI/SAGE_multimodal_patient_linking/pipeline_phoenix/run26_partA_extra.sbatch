#!/bin/bash
#SBATCH -J run26Ax
#SBATCH -A <charge-account>
#SBATCH -q inferno
#SBATCH -N 1 -n 8
#SBATCH --mem=48G
#SBATCH -t 6:00:00
#SBATCH -o /path/to/scratch/sage_outputs/run26/logs/%x_%j.out
cd $HOME/multimodal_ai_sage
$HOME/scratch/conda_envs/sage/bin/python -I run26_partA_extra.py --partA /path/to/scratch/sage_outputs/run26/partA --out /path/to/scratch/sage_outputs/run26/partA_extra --pc_genes run26_protein_coding_genes.txt
