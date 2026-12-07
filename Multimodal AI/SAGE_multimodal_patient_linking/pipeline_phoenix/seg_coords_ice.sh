#!/bin/bash
# TRIDENT segmentation + 20x/256px coordinates on an ICE GPU, same settings as seg_coords_cpu.sbatch / encode_slides.sbatch.
# Run inside an ICE GPU allocation:  srun --jobid=<id> --overlap bash seg_coords_ice.sh <wsi_dir> <job_dir>
WSI_DIR=$1; JOB=$2
export TRIDENT=$HOME/scratch/TRIDENT
export HF_HOME=$HOME/scratch/stain_ice/hf_cache
PY=$HOME/scratch/conda_envs/stain_enc/bin/python
mkdir -p $JOB; export TMPDIR=$JOB/tmp; mkdir -p $TMPDIR
N=$(ls $WSI_DIR/*.svs | wc -l)
nmask() { ls $JOB/contours_geojson/*.geojson 2>/dev/null | wc -l; }
ncoord() { ls $JOB/20x_256px_0px_overlap/patches/*.h5 2>/dev/null | wc -l; }
PREV=-1
for TRY in 1 2 3 4 5 6; do
  CUR=$(nmask); [ "$CUR" -ge "$N" ] && break; [ "$CUR" -eq "$PREV" ] && break; PREV=$CUR
  echo "[seg] try $TRY: $CUR / $N masks"
  $PY $HOME/scratch/scripts/trident_run.py --task seg --wsi_dir $WSI_DIR --wsi_ext .svs --job_dir $JOB --gpus 0 \
      --segmenter hest --remove_artifacts --remove_penmarks
done
PREV=-1
for TRY in 1 2 3 4 5 6; do
  CUR=$(ncoord); [ "$CUR" -ge "$N" ] && break; [ "$CUR" -eq "$PREV" ] && break; PREV=$CUR
  echo "[coords] try $TRY: $CUR / $N"
  $PY $HOME/scratch/scripts/trident_run.py --task coords --wsi_dir $WSI_DIR --wsi_ext .svs --job_dir $JOB \
      --mag 20 --patch_size 256 --overlap 0
done
echo "[done] $(nmask) masks, $(ncoord) coordinate files for $N slides"
