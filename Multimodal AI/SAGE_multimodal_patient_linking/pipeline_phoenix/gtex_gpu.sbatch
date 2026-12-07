#!/bin/bash
#SBATCH -A cse -q coc-ice -p ice-gpu
#SBATCH --gres=gpu:1 --constraint=nvidia-gpu
#SBATCH -N1 --ntasks=1 --cpus-per-task=8 --mem=48G -t 08:00:00
#SBATCH -o /home/hice1/%u/scratch/GTEx/logs/%x_%j.out
# usage: sbatch -J gtgpu<k> gtex_gpu.sbatch <k>   (one GTEx lung batch: segment, encode, verify, clear)
nvidia-smi -L
bash $HOME/scratch/GTEx/gtex_gpu.sh $1
