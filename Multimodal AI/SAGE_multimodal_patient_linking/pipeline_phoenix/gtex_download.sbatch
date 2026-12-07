#!/bin/bash
#SBATCH -A cse -q coc-ice -p ice-cpu
#SBATCH -N1 --ntasks=1 --cpus-per-task=4 --mem=8G -t 04:00:00
#SBATCH -o /home/hice1/%u/scratch/GTEx/logs/%x_%j.out
# usage: sbatch -J gtdl<k> gtex_download.sbatch <batch>   (GTEx lung slides of one batch from IDC; refuses if space is short; resumable)
G=$HOME/scratch/GTEx; B=$1
$HOME/scratch/conda_envs/idc/bin/python -I - <<PY
import os, shutil, subprocess, sys, pandas as pd
from idc_index import IDCClient
a = pd.read_csv("$G/gtex_lung_250.csv"); a = a[a.batch == $B]
need = a.series_size_MB.sum() * 1e6
q = subprocess.run(["pace-quota"], capture_output=True, text=True).stdout
used = [l for l in q.splitlines() if l.strip().startswith("Scratch")]
left = (300 - float(used[0].split()[1])) * 1e9 if used else shutil.disk_usage("$G").free
print(f"batch $B: {len(a)} slides, {need/1e9:.1f} GB; scratch left {left/1e9:.1f} GB", flush=True)
if left < need + 20e9:
    sys.exit("not enough free space; nothing downloaded")
IDCClient().download_from_selection(seriesInstanceUID=a.SeriesInstanceUID.tolist(), downloadDir="$G/dicom/batch$B", dirTemplate="%SeriesInstanceUID")
bad = []
for r in a.itertuples():
    d = f"$G/dicom/batch$B/{r.SeriesInstanceUID}"
    got = sum(os.path.getsize(os.path.join(d, f)) for f in os.listdir(d) if f.endswith(".dcm")) / 1e6 if os.path.isdir(d) else 0
    if abs(got - r.series_size_MB) > 0.01 * r.series_size_MB + 1:
        bad.append((r.SeriesInstanceUID, got, r.series_size_MB))
print(f"done; {len(bad)} failed", bad[:5], flush=True)
PY
