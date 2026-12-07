#!/bin/bash
#SBATCH -A cse -q coc-ice -p ice-cpu
#SBATCH -N1 --ntasks=1 --cpus-per-task=4 --mem=8G -t 06:00:00
#SBATCH -o /home/hice1/%u/scratch/TCGA-KIRC/logs/%x_%j.out
# usage: sbatch -J dxdl<k> kirc_dx_download.sbatch <k>   (downloads diagnostic batch k to raw_dx/batch<k>; resumable, md5 checked)
S=$HOME/scratch; K=$(printf %02d $1)
python3 -I $S/TCGA-KIRC/code/kirc_download.py $S/TCGA-KIRC/dx/manifests/dx_batch$K.json $S/TCGA-KIRC/raw_dx/batch$K --workers 4
