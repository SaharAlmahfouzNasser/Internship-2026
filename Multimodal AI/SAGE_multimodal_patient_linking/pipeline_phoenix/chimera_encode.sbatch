#!/bin/bash
#SBATCH -J chim_enc
#SBATCH -A <charge-account>
#SBATCH -q inferno
#SBATCH -p gpu-rtx6000,gpu-a100
#SBATCH --constraint=RTX6000|A100
# (no V100: the sage env has torch 2.14 cu130, built for sm_75 and newer only)
#SBATCH --gres=gpu:1
#SBATCH -N 1
#SBATCH --cpus-per-task=12
#SBATCH --mem=96G
#SBATCH -t 12:00:00
#SBATCH --requeue
#SBATCH -o /path/to/scratch/chimera_task3/logs/encode_%j.out
# CHIMERA task 3 H&E slides re-encoded with OUR pipeline (same as every other cohort): TRIDENT hest segmenter with artefact and pen-mark
# removal, 20x / 256 px, UNI then KEEP, max 20,000 tiles, no stain normalisation. Resumable: every stage skips finished slides; embers
# jobs can be preempted or hit 8 h, --requeue restarts them (or resubmit).
S=/path/to/scratch
C=$S/chimera_task3; RAW=$C/raw; JOB=$C/ours/trident; OUT=$C/ours/features_none
HERE=/path/to/home/multimodal_ai_sage
export TRIDENT=$S/TRIDENT
module load anaconda3
source activate $S/conda_envs/sage
export HF_HOME=$S/hf_cache
mkdir -p $JOB $OUT; export TMPDIR=$JOB/tmp_$SLURM_JOB_ID; mkdir -p $TMPDIR
nvidia-smi -L
python -c "import torch,sys; c=torch.cuda.get_device_capability(0); a=torch.cuda.get_arch_list(); print('GPU capability', c, a); sys.exit(0 if f'sm_{c[0]}{c[1]}' in a or c >= (8, 0) else 3)" || { echo "GPU not supported by this torch build; stopping before any slide"; exit 3; }
python - <<PY
import glob, os, csv
fs = sorted(glob.glob("$RAW/*/*_HE.tif"))
w = csv.writer(open("$C/ours/trident_list.csv", "w", newline="")); w.writerow(["wsi"]); w.writerows([[os.path.relpath(f, "$RAW")] for f in fs])
w = csv.writer(open("$C/ours/slides_all.csv", "w", newline="")); w.writerow(["slide_id", "path"]); w.writerows([[os.path.basename(f)[:-4], f] for f in fs])
print(len(fs), "slides listed")
PY
N=$(($(wc -l < $C/ours/trident_list.csv) - 1))
nmask() { ls $JOB/contours_geojson/*.geojson 2>/dev/null | wc -l; }
ncoord() { ls $JOB/20x_256px_0px_overlap/patches/*.h5 2>/dev/null | wc -l; }
PREV=-1; for TRY in 1 2 3 4; do CUR=$(nmask); [ $CUR -ge $N ] && break; [ $CUR -eq $PREV ] && break; PREV=$CUR
  python $HERE/trident_run.py --task seg --wsi_dir $RAW --custom_list_of_wsis $C/ours/trident_list.csv --search_nested --job_dir $JOB --gpus 0 \
      --segmenter hest --remove_artifacts --remove_penmarks; done
PREV=-1; for TRY in 1 2 3 4; do CUR=$(ncoord); [ $CUR -ge $N ] && break; [ $CUR -eq $PREV ] && break; PREV=$CUR
  python $HERE/trident_run.py --task coords --wsi_dir $RAW --custom_list_of_wsis $C/ours/trident_list.csv --search_nested --job_dir $JOB \
      --mag 20 --patch_size 256 --overlap 0; done
echo "[$(date +%T)] $(nmask) masks, $(ncoord) coordinate files for $N slides"
export HF_HUB_OFFLINE=1
python $S/scripts/ice_encode/encode_slides.py --slides-csv $C/ours/slides_all.csv --coords-root $JOB --out-dir $OUT --encoders uni,keep \
    --stain none --max-tiles 20000 --batch-size 128 --num-workers 8
echo "[encode finished] $(ls $OUT/features/keep 2>/dev/null | wc -l) KEEP slide files"
