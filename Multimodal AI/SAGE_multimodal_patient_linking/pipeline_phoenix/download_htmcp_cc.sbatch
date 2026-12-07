#!/bin/bash
#SBATCH -J htmcp_dl
#SBATCH -A <charge-account>
#SBATCH -q embers
#SBATCH -N 1 -n 4
#SBATCH --mem=8G
#SBATCH -t 8:00:00
#SBATCH -o /path/to/scratch/HTMCP-CC/logs/dl_%j.out

# CPU-only download job (embers = free QoS). Re-submit to resume; verified files are skipped.
S=/path/to/scratch
cd "$S/HTMCP-CC"
python3 -I "$S/scripts/download_htmcp_cc.py" "$S/HTMCP-CC/raw" --workers 4 --he-only
