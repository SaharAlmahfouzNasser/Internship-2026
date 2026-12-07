#!/bin/bash
#SBATCH -J blca_frozen_dl
#SBATCH -A <charge-account>
#SBATCH -q embers
#SBATCH -N 1 -n 4
#SBATCH --mem=8G
#SBATCH -t 8:00:00
#SBATCH -o /path/to/scratch/TCGA-BLCA/svs_frozen/logs/dl_%j.out

# TCGA-BLCA frozen top/bottom-section slides (TS/BS: cut from the frozen piece whose middle was sequenced).
# CPU-only download job (embers = free QoS). Re-submit to resume; verified files are skipped.
S=/path/to/scratch
python3 -I "$S/scripts/download_htmcp_cc.py" "$S/TCGA-BLCA/svs_frozen" --project TCGA-BLCA --slides-only \
    --slide-regex='-(TS|BS)[0-9A-Z]*\.' --workers 4
