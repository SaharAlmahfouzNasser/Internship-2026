#!/bin/bash
#SBATCH -J kdg-fix
#SBATCH -A cse
#SBATCH -q coc-ice
#SBATCH -p coc-cpu
#SBATCH -N1
#SBATCH -n1
#SBATCH -c8
#SBATCH --mem=48G
#SBATCH -t 4:00:00
#SBATCH --no-requeue
#SBATCH -o /path/to/ice_scratch/kdg_logs/fix_%j.log
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
unset PYTHONWARNINGS OUT SEED
cd /path/to/ice_scratch/kdg_fix
echo "== $(date) $(hostname) $(git rev-parse --short HEAD) status:[$(git status --porcelain)]"
[ "$(git rev-parse --short=7 HEAD)" = 8b07769 ] || { echo "ABORT: not 8b07769"; exit 1; }
time env ACT=$HOME/scratch/knowing-doing-gap/results/probe N_JOBS=8 PYTHON=/path/to/ice_scratch/knowing-doing-gap/.venv/bin/python ./run_probe_corrected.sh
echo "== DONE $(date)"
