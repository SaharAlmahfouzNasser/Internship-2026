#!/bin/bash
#SBATCH -J seg_cpu
#SBATCH -A <charge-account>
#SBATCH -q embers
#SBATCH -N 1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH -t 08:00:00
#SBATCH --requeue
#SBATCH -o /path/to/scratch/sage_outputs/wsi/logs/%x_%j.out

# TRIDENT tissue segmentation + 20x/256px tile coordinates on CPU only, with the same settings as encode_slides.sbatch
# (HEST segmenter, artifacts and pen marks removed), so slides can be encoded later on any GPU (Phoenix or ICE).
# Usage:  sbatch --export=ALL,WSI_DIR=<folder of .svs>,JOB=<output dir> seg_coords_cpu.sbatch
# Safe to resubmit: TRIDENT skips finished slides; each stage retries until it stops adding output.

: "${WSI_DIR:?set WSI_DIR}" "${JOB:?set JOB}"
NW=${NW:-4}                                     # parallel CPU workers (TRIDENT --gpus -1 repeated)
HERE=/path/to/home/multimodal_ai_sage
export TRIDENT=/path/to/scratch/TRIDENT
module load anaconda3
source activate /path/to/scratch/conda_envs/sage
export HF_HOME=/path/to/scratch/hf_cache
export OMP_NUM_THREADS=$(( SLURM_CPUS_PER_TASK / NW ))
mkdir -p $JOB; export TMPDIR=$JOB/tmp_$SLURM_JOB_ID; mkdir -p $TMPDIR
CPUS=$(yes -- -1 | head -n $NW | tr '\n' ' ')

N=$(ls $WSI_DIR/*.svs | wc -l)
nmask() { ls $JOB/contours_geojson/*.geojson 2>/dev/null | wc -l; }
ncoord() { ls $JOB/20x_256px_0px_overlap/patches/*.h5 2>/dev/null | wc -l; }
echo "[sbatch] $N slides in $WSI_DIR -> $JOB ($NW CPU workers, $OMP_NUM_THREADS threads each)"

PREV=-1
for TRY in 1 2 3 4 5 6; do
  CUR=$(nmask); [ "$CUR" -ge "$N" ] && break; [ "$CUR" -eq "$PREV" ] && break; PREV=$CUR
  echo "[sbatch] segmentation try $TRY: $CUR / $N masks"
  python $HERE/trident_run.py --task seg --wsi_dir $WSI_DIR --wsi_ext .svs --job_dir $JOB --gpus $CPUS \
      --segmenter hest --remove_artifacts --remove_penmarks
done
PREV=-1
for TRY in 1 2 3 4 5 6; do
  CUR=$(ncoord); [ "$CUR" -ge "$N" ] && break; [ "$CUR" -eq "$PREV" ] && break; PREV=$CUR
  echo "[sbatch] coordinates try $TRY: $CUR / $N"
  python $HERE/trident_run.py --task coords --wsi_dir $WSI_DIR --wsi_ext .svs --job_dir $JOB --gpus $CPUS \
      --mag 20 --patch_size 256 --overlap 0
done
echo "[sbatch] done: $(nmask) masks, $(ncoord) coordinate files for $N slides"
