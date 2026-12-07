#!/bin/bash
#SBATCH -A cse -q coc-ice -p ice-cpu
#SBATCH -N1 --ntasks=1 --cpus-per-task=4 --mem=8G -t 06:00:00 --exclude=atl1-1-03-007-20-2
#SBATCH -o /home/hice1/%u/scratch/TCGA-HNSC/dx/logs/%x_%j.out
# usage: sbatch -J hdl<k> hnsc_download.sbatch <manifest name> <batch dir>
S=$HOME/scratch/TCGA-HNSC
python3 -I $S/code/hnsc_download.py $S/dx/manifests/$1 $S/raw/$2 --workers 4
