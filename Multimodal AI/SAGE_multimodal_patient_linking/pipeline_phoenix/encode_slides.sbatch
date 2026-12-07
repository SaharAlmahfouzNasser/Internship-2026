#!/bin/bash
#SBATCH -J wsi_encode
#SBATCH -A <charge-account>
#SBATCH -q embers
#SBATCH --gres=gpu:1
#SBATCH -N 1
#SBATCH --cpus-per-task=12
#SBATCH --mem=96G
#SBATCH -t 08:00:00
#SBATCH --requeue
#SBATCH -o /path/to/scratch/sage_outputs/wsi/logs/%x_%j.out

# Usage:  sbatch --export=ALL,STAIN=none encode_slides.sbatch      (STAIN=none or reinhard)
# Safe to resubmit: finished work is skipped. embers jobs can be preempted; --requeue restarts them.
# For the charged queue, change "-q embers" to "-q inferno" (and the time limit if needed).

STAIN=${STAIN:-none}
SEGMENTER=${SEGMENTER:-hest}
S=/path/to/scratch/TCGA-BLCA
OUT=/path/to/scratch/sage_outputs/wsi
JOB=$OUT/trident          # TRIDENT job dir (tissue masks + tile coordinates)
HERE=/path/to/home/multimodal_ai_sage     # where these scripts were uploaded
TRIDENT=/path/to/scratch/TRIDENT

mkdir -p $OUT/logs
module load anaconda3
source activate /path/to/scratch/conda_envs/sage
export HF_HOME=/path/to/scratch/hf_cache

N_SLIDES=$(ls $S/svs/*.svs | wc -l)
count() { ls $JOB/20x_$1px_0px_overlap/patches/*.h5 2>/dev/null | wc -l; }

# 1) tissue segmentation + tile coordinates (skipped when already complete)
# TRIDENT runs through trident_run.py (PyTorch 'file_system' sharing strategy): job 13871052 died on a multiprocessing
# socket error. Each stage is retried until its output is complete; TRIDENT skips finished slides, so a retry only
# loses the slide that was in progress.
export TRIDENT
export TMPDIR=$OUT/tmp_$SLURM_JOB_ID; mkdir -p $TMPDIR
nmask() { ls $JOB/contours_geojson/*.geojson 2>/dev/null | wc -l; }
if [ "$(count 256)" -lt "$N_SLIDES" ] || [ "$(count 512)" -lt "$N_SLIDES" ]; then
  # a stage also stops retrying when a try added nothing (e.g. the 2 slides with no tissue mask: TCGA-G2-A2EL-...-DX2, TCGA-G2-AA3F-...-DX3)
  PREV=-1
  for TRY in 1 2 3 4 5 6; do
    CUR=$(nmask)
    [ "$CUR" -ge "$N_SLIDES" ] && break
    [ "$CUR" -eq "$PREV" ] && break
    PREV=$CUR
    echo "[sbatch] segmentation try $TRY: $CUR / $N_SLIDES masks"
    python $HERE/trident_run.py --task seg --wsi_dir $S/svs --job_dir $JOB --gpus 0 \
        --segmenter $SEGMENTER --remove_artifacts --remove_penmarks
  done
  for PX in 256 512; do
    PREV=-1
    for TRY in 1 2 3 4 5 6; do
      CUR=$(count $PX)
      [ "$CUR" -ge "$N_SLIDES" ] && break
      [ "$CUR" -eq "$PREV" ] && break
      PREV=$CUR
      echo "[sbatch] coordinates ${PX}px try $TRY: $CUR / $N_SLIDES"
      python $HERE/trident_run.py --task coords --wsi_dir $S/svs --job_dir $JOB \
          --mag 20 --patch_size $PX --overlap 0
    done
  done
fi

# 2) slide list for the encoder script
python - <<EOF
import pandas as pd, pathlib
p = sorted(pathlib.Path("$S/svs").glob("*.svs"))
pd.DataFrame({"slide_id": [x.stem for x in p], "path": [str(x) for x in p]}).to_csv("$OUT/slides_all.csv", index=False)
EOF

# 3) encode all four encoders on the same tiles
EXTRA=""
if [ "$STAIN" = "reinhard" ]; then EXTRA="--reinhard-target $OUT/reinhard_target.json"; fi
python $HERE/encode_slides.py --slides-csv $OUT/slides_all.csv --coords-root $JOB --out-dir $OUT/features_$STAIN \
    --encoders uni,uni2h,conch,keep --stain $STAIN $EXTRA --max-tiles 20000 --batch-size 128 --num-workers 10
