#!/bin/bash
#SBATCH -J chim_dl
#SBATCH -A <charge-account>
#SBATCH -q embers
#SBATCH -N 1 -n 4
#SBATCH --mem=8G
#SBATCH -t 8:00:00
#SBATCH -o /path/to/scratch/chimera_task3/logs/raw_dl_%j.out
# CHIMERA task 3 raw data (176 H&E slides ~387 GB + RNA/clinical files) for re-encoding with our pipeline (approved by the student,
# Nov 27). Resumable: finished files are skipped; size and md5 checked. Re-submit if the 8 h embers limit is hit.
S=/path/to/scratch
python3 -I $S/scripts/download_chimera_s3.py v2/task3/data/ $S/chimera_task3/raw
echo "[done] $(find $S/chimera_task3/raw -name '*_HE.tif' | wc -l) HE slides"
