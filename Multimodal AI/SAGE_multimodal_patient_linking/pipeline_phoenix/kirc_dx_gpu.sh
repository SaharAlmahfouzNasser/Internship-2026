#!/bin/bash
# KIRC diagnostic slides (KD1, kirc_dx_test_plan.md): segment, encode, verify and clear ONE downloaded batch on a GPU node.
# Same settings as the frozen slides (seg_coords_ice.sh + encode_slides.py: hest segmenter, artefact and pen-mark removal, 20x/256 px,
# UNI then KEEP, max 20,000 tiles, no stain normalisation, offline weights). Python env chosen by GPU: stain_enc_v100 on V100, else stain_enc.
# usage (inside a GPU allocation): bash kirc_dx_gpu.sh <batch number>
# Resumable: every stage skips finished slides. Raw slides of the batch are deleted only after every slide with coordinates has
# verified UNI and KEEP features; slides with no tissue are moved to raw_dx/no_tissue (kept).
set -u
K=$HOME/scratch/TCGA-KIRC; D=$K/dx; B=$(printf %02d $1)
WSI=$K/raw_dx/batch$B; JOB=$D/trident/batch$B; OUT=$D/features_none; LOG=$D/logs; mkdir -p $JOB $OUT $LOG $K/raw_dx/no_tissue
if nvidia-smi -L | grep -q V100; then PY=$HOME/scratch/conda_envs/stain_enc_v100/bin/python; else PY=$HOME/scratch/conda_envs/stain_enc/bin/python; fi
export TRIDENT=$HOME/scratch/TRIDENT HF_HOME=$HOME/scratch/stain_ice/hf_cache HF_HUB_OFFLINE=1 TMPDIR=$JOB/tmp PYTHONUNBUFFERED=1
mkdir -p $TMPDIR
echo "[$(date +%T)] batch $B, $(ls $WSI/Slide_Image/*.svs 2>/dev/null | wc -l) slides, python $PY"
$PY -c "import torch; assert torch.cuda.is_available(); x=torch.ones(8,device='cuda'); print(torch.cuda.get_device_name(0), float(x.sum()))" || exit 1
[ -f $D/manifests/dx_batch$B.json ] || exit 1
N=$(ls $WSI/Slide_Image/*.svs | wc -l)
nmask() { ls $JOB/contours_geojson/*.geojson 2>/dev/null | wc -l; }
ncoord() { ls $JOB/20x_256px_0px_overlap/patches/*.h5 2>/dev/null | wc -l; }
PREV=-1; for TRY in 1 2 3 4; do CUR=$(nmask); [ $CUR -ge $N ] && break; [ $CUR -eq $PREV ] && break; PREV=$CUR
  $PY $HOME/scratch/scripts/trident_run.py --task seg --wsi_dir $WSI/Slide_Image --wsi_ext .svs --job_dir $JOB --gpus 0 \
      --segmenter hest --remove_artifacts --remove_penmarks; done
[ $(nmask) -eq 0 ] && { echo "segmentation produced no masks; stopping"; exit 1; }
PREV=-1; for TRY in 1 2 3 4; do CUR=$(ncoord); [ $CUR -ge $N ] && break; [ $CUR -eq $PREV ] && break; PREV=$CUR
  $PY $HOME/scratch/scripts/trident_run.py --task coords --wsi_dir $WSI/Slide_Image --wsi_ext .svs --job_dir $JOB \
      --mag 20 --patch_size 256 --overlap 0; done
echo "[$(date +%T)] $(nmask) masks, $(ncoord) coordinate files for $N slides"
# slide list (only slides with coordinates), magnification record
$PY -I - "$WSI/Slide_Image" "$JOB" "$D/slides_batch$B.csv" "$D/magnification_batch$B.csv" <<'EOF'
import csv, sys, pathlib, openslide
wsi, job, out, mag = map(pathlib.Path, sys.argv[1:5])
rows, mrows = [], []
for p in sorted(wsi.glob("*.svs")):
    has = (job / "20x_256px_0px_overlap" / "patches" / f"{p.stem}_patches.h5").exists()
    s = openslide.OpenSlide(str(p)); pr = s.properties
    mrows.append([p.stem, pr.get("openslide.objective-power", ""), pr.get("openslide.mpp-x", ""), has])
    if has:
        rows.append([p.stem, str(p)])
csv.writer(open(out, "w", newline="")).writerows([["slide_id", "path"]] + rows)
csv.writer(open(mag, "w", newline="")).writerows([["slide_id", "objective_power", "mpp_x", "has_coords"]] + mrows)
print(len(rows), "slides with coordinates of", len(mrows))
EOF
cd $HOME/scratch/scripts
$PY encode_slides.py --slides-csv $D/slides_batch$B.csv --coords-root $JOB --out-dir $OUT --encoders uni,keep \
    --stain none --max-tiles 20000 --batch-size 128 --num-workers 6 || exit 1
# verify, then clear the batch
$PY -I - "$D/slides_batch$B.csv" "$JOB" "$OUT" "$D/verified_batch$B.csv" <<'EOF'
import sys, pathlib, h5py, numpy as np, pandas as pd
sl, job, out, rep = sys.argv[1], pathlib.Path(sys.argv[2]), pathlib.Path(sys.argv[3]), sys.argv[4]
rows = []
for s in pd.read_csv(sl).slide_id:
    with h5py.File(job / "20x_256px_0px_overlap" / "patches" / f"{s}_patches.h5", "r") as f:
        nc = len(f["coords"])
    r = dict(slide_id=s, coords=nc)
    for e in ("uni", "keep"):
        try:
            with h5py.File(out / "features" / e / f"{s}.h5", "r") as f:
                x = f["features"][:]; r[e] = x.shape[0] if (x.ndim == 2 and np.isfinite(x).all() and "coords" in f) else -1
        except Exception:
            r[e] = -1
    r["ok"] = r["uni"] > 0 and r["uni"] == r["keep"] and (r["keep"] == nc or r["keep"] == 20000)
    rows.append(r)
t = pd.DataFrame(rows, columns=["slide_id", "coords", "uni", "keep", "ok"]); t.to_csv(rep, index=False)
print(f"verified {int(t.ok.sum())} of {len(t)}"); sys.exit(0 if (len(t) > 0 and t.ok.all()) else 1)
EOF
VER=$?
NS=$(($(wc -l < $D/slides_batch$B.csv) - 1))
# guard: never clear a batch unless most slides got coordinates (a broken segmentation must not look like "no tissue")
if [ $VER -eq 0 ] && [ $NS -gt 0 ] && [ $((NS * 10)) -ge $((N * 8)) ]; then
  for p in $WSI/Slide_Image/*.svs; do grep -q "$(basename $p .svs)" $D/slides_batch$B.csv || mv $p $K/raw_dx/no_tissue/; done
  rm -rf $WSI && touch $D/batch$B.done && echo "[$(date +%T)] batch $B verified; raw slides removed"
else
  echo "[$(date +%T)] batch $B: verification FAILED; raw slides kept"; exit 1
fi
