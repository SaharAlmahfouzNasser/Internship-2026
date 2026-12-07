#!/bin/bash
#SBATCH -J kirc_load
#SBATCH -A cse -q coc-ice -p ice-cpu
#SBATCH -N1 --ntasks=1 --cpus-per-task=4 --mem=32G -t 01:00:00
#SBATCH -o /home/hice1/%u/scratch/TCGA-KIRC/logs/load_%j.out
cd $HOME/scratch/TCGA-KIRC/code && $HOME/scratch/conda_envs/stain_enc/bin/python kirc_loaders.py $HOME/scratch/TCGA-KIRC
