#!/bin/bash
#SBATCH -J kirc_enc
#SBATCH -A cse -q coc-ice -p ice-gpu
#SBATCH --gres=gpu:1 --constraint=nvidia-gpu&localNVMe
#SBATCH -N1 --ntasks=1 --cpus-per-task=8 --mem=48G -t 08:00:00
#SBATCH -o /home/hice1/%u/scratch/TCGA-KIRC/logs/enc_%j.out
# Same settings as the TCGA-BLCA frozen slides: TRIDENT hest segmenter, 20x / 256 px, UNI then KEEP, offline weights,
# max 20,000 tiles, no stain normalisation. Resumable: finished slides are skipped at every stage.
K=$HOME/scratch/TCGA-KIRC
export HF_HOME=$HOME/scratch/stain_ice/hf_cache HF_HUB_OFFLINE=1
PY=$HOME/scratch/conda_envs/stain_enc/bin/python
nvidia-smi -L; $PY -c "import torch; assert torch.cuda.is_available(), \"no CUDA\"; print(torch.cuda.get_device_name(0))" || exit 1
bash $HOME/scratch/scripts/seg_coords_ice.sh $K/raw/Slide_Image $K/trident
$PY -I -c "
import csv, pathlib
p = sorted(pathlib.Path('$K/raw/Slide_Image').glob('*.svs'))
w = csv.writer(open('$K/slides_all.csv', 'w', newline='')); w.writerow(['slide_id', 'path']); w.writerows([[x.stem, str(x)] for x in p])
print(len(p), 'slides listed')"
cd $HOME/scratch/scripts
$PY encode_slides.py --slides-csv $K/slides_all.csv --coords-root $K/trident --out-dir $K/features_none --encoders uni,keep \
    --stain none --max-tiles 20000 --batch-size 128 --num-workers 6
echo "[encode finished] $(ls $K/features_none/features/keep 2>/dev/null | wc -l) KEEP slide files"
