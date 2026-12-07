#!/bin/bash
#SBATCH -J kirc_k1
#SBATCH -A cse -q coc-ice -p ice-cpu
#SBATCH -N1 --ntasks=1 --cpus-per-task=8 --mem=48G -t 06:00:00
#SBATCH -o /home/hice1/%u/scratch/TCGA-KIRC/logs/%x_%j.out
# usage: sbatch kirc_k1.sbatch <out name> [--smoke]
S=$HOME/scratch; P=$S/phx_copy
export SAGE_TCGA=$P/TCGA SAGE_TCGA_WSI=$P/sage_outputs/wsi/features_none SAGE_FROZEN=$S/TCGA-BLCA-frozen/features_none
export SAGE_TCGA_MIRNA=$P/omics_retrain/mirna_log1p_matrix.csv SAGE_KIRC=$S/TCGA-KIRC
export OMP_NUM_THREADS=8 PYTHONUNBUFFERED=1
cd $S/runs_nov25/code && $S/conda_envs/stain_enc/bin/python run_kirc_k1.py $S/TCGA-KIRC/results/"$1" $2
