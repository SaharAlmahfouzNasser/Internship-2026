#!/bin/bash
#SBATCH -J kirc_dl
#SBATCH -A cse -q coc-ice -p ice-cpu
#SBATCH -N1 --ntasks=1 --cpus-per-task=4 --mem=8G -t 08:00:00
#SBATCH -o /home/hice1/%u/scratch/TCGA-KIRC/logs/dl_%j.out
# CPU-only. Re-submit to resume; verified files are skipped.
S=$HOME/scratch
python3 -I $S/TCGA-KIRC/code/kirc_download.py $S/TCGA-KIRC/kirc_manifest.json $S/TCGA-KIRC/raw --workers 4
