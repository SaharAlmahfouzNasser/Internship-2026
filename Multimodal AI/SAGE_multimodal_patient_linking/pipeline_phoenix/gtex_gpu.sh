#!/bin/bash
# GTEx lung (gtex_lung_plan.md): segment, encode, verify and clear ONE downloaded DICOM batch on a GPU node. Same settings as every
# cohort (TRIDENT hest segmenter, artefact and pen-mark removal, 20x/256 px, UNI then KEEP, max 20,000 tiles, offline weights).
# One .dcm per series is the slide entry (OpenSlide finds the other levels in the same folder), as for CPTAC-LUAD.
# usage (inside a GPU allocation): bash gtex_gpu.sh <batch>. Resumable. Raw DICOM of the batch is deleted only after every slide with
# coordinates has verified UNI and KEEP features and at least 80% of slides got coordinates.
set -u
G=$HOME/scratch/GTEx; B=$1; W=$G/dicom/batch$B; JOB=$G/trident/batch$B; OUT=$G/features_none; mkdir -p $JOB $OUT $G/logs
if nvidia-smi -L | grep -q V100; then PY=$HOME/scratch/conda_envs/stain_enc_v100/bin/python; else PY=$HOME/scratch/conda_envs/stain_enc/bin/python; fi
export TRIDENT=$HOME/scratch/TRIDENT HF_HOME=$HOME/scratch/stain_ice/hf_cache HF_HUB_OFFLINE=1 TMPDIR=$JOB/tmp PYTHONUNBUFFERED=1
mkdir -p $TMPDIR
$PY -c "import torch; assert torch.cuda.is_available(); print(torch.cuda.get_device_name(0))" || exit 1
$PY -I - "$G" "$B" <<'EOF'
import sys, glob, os, pandas as pd
G, B = sys.argv[1], int(sys.argv[2])
a = pd.read_csv(f"{G}/gtex_lung_250.csv"); a = a[a.batch == B]
rows = []
for r in a.itertuples():
    fs = sorted(glob.glob(f"{G}/dicom/batch{B}/{r.SeriesInstanceUID}/*.dcm"))
    if fs:
        rows.append(dict(wsi=os.path.relpath(fs[0], f"{G}/dicom/batch{B}"), slide_id=os.path.basename(fs[0])[:-4], path=fs[0],
                         PatientID=r.PatientID, ContainerIdentifier=r.ContainerIdentifier, rna_sample=r.rna_sample))
df = pd.DataFrame(rows)
df[["wsi"]].to_csv(f"{G}/trident_list_batch{B}.csv", index=False)
df.to_csv(f"{G}/slide_map_batch{B}.csv", index=False)
print(len(df), "of", len(a), "slides present", flush=True)
EOF
N=$(($(wc -l < $G/trident_list_batch$B.csv) - 1))
cd $HOME/scratch/scripts
$PY trident_run.py --task seg --wsi_dir $W --custom_list_of_wsis $G/trident_list_batch$B.csv --search_nested --job_dir $JOB --gpus 0 \
    --segmenter hest --remove_artifacts --remove_penmarks
$PY trident_run.py --task coords --wsi_dir $W --custom_list_of_wsis $G/trident_list_batch$B.csv --search_nested --job_dir $JOB \
    --mag 20 --patch_size 256 --overlap 0
NC=$(ls $JOB/20x_256px_0px_overlap/patches/*.h5 2>/dev/null | wc -l)
echo "[$(date +%T)] $NC coordinate files for $N slides"
[ $NC -eq 0 ] && { echo "no coordinates; stopping"; exit 1; }
$PY -I - "$G" "$B" "$JOB" <<'EOF'
import sys, pandas as pd, pathlib
G, B, JOB = sys.argv[1], sys.argv[2], pathlib.Path(sys.argv[3])
m = pd.read_csv(f"{G}/slide_map_batch{B}.csv")
m = m[[(JOB / "20x_256px_0px_overlap" / "patches" / f"{s}_patches.h5").exists() for s in m.slide_id]]
m[["slide_id", "path"]].to_csv(f"{G}/slides_batch{B}.csv", index=False)
EOF
$PY encode_slides.py --slides-csv $G/slides_batch$B.csv --coords-root $JOB --out-dir $OUT --encoders uni,keep \
    --stain none --max-tiles 20000 --batch-size 128 --num-workers 6 || exit 1
$PY -I - "$G/slides_batch$B.csv" "$JOB" "$OUT" "$G/verified_batch$B.csv" <<'EOF'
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
NS=$(($(wc -l < $G/slides_batch$B.csv) - 1))
if [ $VER -eq 0 ] && [ $NS -gt 0 ] && [ $((NS * 10)) -ge $((N * 8)) ]; then
  rm -rf $W && touch $G/batch$B.done && echo "[$(date +%T)] GTEx batch $B verified; raw DICOM removed"
else
  echo "[$(date +%T)] GTEx batch $B: verification FAILED or too few slides with coordinates ($NS of $N); raw kept"; exit 1
fi
