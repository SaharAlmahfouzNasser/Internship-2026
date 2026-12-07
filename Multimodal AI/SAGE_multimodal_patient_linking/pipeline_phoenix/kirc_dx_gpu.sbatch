#!/bin/bash
#SBATCH -A cse -q coc-ice -p ice-gpu
#SBATCH --gres=gpu:1 --constraint=nvidia-gpu
#SBATCH -N1 --ntasks=1 --cpus-per-task=8 --mem=48G -t 08:00:00
#SBATCH -o /home/hice1/%u/scratch/TCGA-KIRC/dx/logs/%x_%j.out
# usage: sbatch -J dxgpu<k> kirc_dx_gpu.sbatch <k>   (one diagnostic batch: segment, encode, verify, clear)
nvidia-smi -L
bash $HOME/scratch/TCGA-KIRC/dx/kirc_dx_gpu.sh $1
