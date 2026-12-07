#!/bin/bash
#SBATCH -J ptrc_gpu
#SBATCH -A cse -q coc-ice -p ice-gpu
#SBATCH --gres=gpu:1 --constraint=nvidia-gpu&localNVMe
#SBATCH -N1 --ntasks=1 --cpus-per-task=8 --mem=48G -t 08:00:00
#SBATCH -o /home/hice1/%u/scratch/PTRC-HGSOC/logs/gpu_%j.out
# GPU holder for ptrc_ice.sh (it runs its steps here with srun --overlap). Exits at once if CUDA is not usable.
nvidia-smi -L
$HOME/scratch/conda_envs/stain_enc/bin/python -c "import torch; assert torch.cuda.is_available(), \"no CUDA\"; print(torch.cuda.get_device_name(0))" || exit 1
sleep 8h
