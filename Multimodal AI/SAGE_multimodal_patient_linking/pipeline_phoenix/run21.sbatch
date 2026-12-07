#!/bin/bash
#SBATCH -A cse -q coc-ice -p ice-cpu -N1 --ntasks=1 --cpus-per-task=8 --mem=32G -t 04:00:00
#SBATCH -o /home/hice1/%u/scratch/runs_nov27/%x_%j.out
# usage: sbatch -J <name> run11.sbatch <out dir> <part> [--smoke]
S=$HOME/scratch; P=$S/phx_copy
export SAGE_TCGA=$P/TCGA SAGE_TCGA_WSI=$P/sage_outputs/wsi/features_none SAGE_FROZEN=$S/TCGA-BLCA-frozen/features_none
export SAGE_TCGA_MIRNA=$P/omics_retrain/mirna_log1p_matrix.csv SAGE_TEXT=$S/text_emb
export OMP_NUM_THREADS=8 PYTHONUNBUFFERED=1
export R21_REFERENCE=${R21_REFERENCE:-pool}
cd $S/runs_nov27/code && $S/conda_envs/stain_enc/bin/python run21_entity_link.py "$@"
