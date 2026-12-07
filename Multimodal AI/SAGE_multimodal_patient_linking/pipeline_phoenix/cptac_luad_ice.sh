#!/bin/bash
# CPTAC-LUAD slides on ICE: one primary-tumour slide per patient from IDC (DICOM; lowest container suffix, e.g. C3N-00552-21),
# then TRIDENT segmentation + 20x/256px coordinates and UNI + KEEP encoding with the same settings as TCGA. Resumable.
# Usage: sbatch ... --wrap "bash cptac_luad_ice.sh download"     (CPU job: the login node kills long downloads)
#        bash cptac_luad_ice.sh process <GPU job id>                (after the download job; checks sizes first)
STAGE=$1; J=$2
H=$HOME/scratch; D=$H/CPTAC-LUAD; PY=$H/conda_envs/stain_enc/bin/python
mkdir -p $D/logs
if [ "$STAGE" = "download" ]; then
# 1) download (idc-index lives in its own env so stain_enc is untouched); a rerun resumes with s5cmd sync
$H/conda_envs/idc/bin/python - <<PY
import pandas as pd
from idc_index import IDCClient
d = pd.read_csv("$H/cptac_luad_tumour_slides.csv").sort_values("ContainerIdentifier").groupby("PatientID").head(1)
d.to_csv("$D/selected_slides.csv", index=False)
print(len(d), "slides,", round(d.series_size_MB.sum() / 1024, 1), "GB", flush=True)
IDCClient().download_from_selection(seriesInstanceUID=d.SeriesInstanceUID.tolist(), downloadDir="$D/dicom", dirTemplate="%SeriesInstanceUID")
PY
exit 0
fi
# 2a) completeness check: every selected series folder must hold its full size (within 1%) before anything is segmented
$PY - <<PY || exit 1
import pandas as pd, os, sys
sel = pd.read_csv("$D/selected_slides.csv")
bad = []
for r in sel.itertuples():
    d = f"$D/dicom/{r.SeriesInstanceUID}"
    got = sum(os.path.getsize(os.path.join(d, f)) for f in os.listdir(d) if f.endswith(".dcm")) / 1e6 if os.path.isdir(d) else 0   # IDC sizes are MB (1e6)
    if abs(got - r.series_size_MB) > 0.01 * r.series_size_MB:
        bad.append((r.ContainerIdentifier, round(got), round(r.series_size_MB)))
print(len(sel) - len(bad), "of", len(sel), "series complete", flush=True)
if bad:
    print("incomplete:", bad[:10]); sys.exit(1)
PY
# 2) one .dcm per series as the slide entry (OpenSlide finds the other levels in the same folder); slide_id = that file's stem
$PY - <<PY
import pandas as pd, glob, os
sel = pd.read_csv("$D/selected_slides.csv")
rows = []
for r in sel.itertuples():
    fs = sorted(glob.glob(f"$D/dicom/{r.SeriesInstanceUID}/*.dcm"))
    if fs:
        rows.append(dict(wsi=os.path.relpath(fs[0], "$D/dicom"), slide_id=os.path.basename(fs[0])[:-4], path=fs[0],
                         PatientID=r.PatientID, ContainerIdentifier=r.ContainerIdentifier))
df = pd.DataFrame(rows)
df[["wsi"]].to_csv("$D/trident_list.csv", index=False)
df[["slide_id", "path"]].to_csv("$D/slides_all.csv", index=False)
df.to_csv("$D/slide_map.csv", index=False)
print(len(df), "slides ready", flush=True)
PY
# 3) segmentation + coordinates, 4) encoding (UNI before KEEP)
export TRIDENT=$H/TRIDENT HF_HOME=$H/stain_ice/hf_cache
cd $H/scripts
srun --jobid=$J --overlap bash -c "$PY trident_run.py --task seg --wsi_dir $D/dicom --custom_list_of_wsis $D/trident_list.csv --search_nested --job_dir $D/trident --gpus 0 --segmenter hest --remove_artifacts --remove_penmarks && $PY trident_run.py --task coords --wsi_dir $D/dicom --custom_list_of_wsis $D/trident_list.csv --search_nested --job_dir $D/trident --mag 20 --patch_size 256 --overlap 0"
export HF_HUB_OFFLINE=1
srun --jobid=$J --overlap $PY encode_slides.py --slides-csv $D/slides_all.csv --coords-root $D/trident --out-dir $D/features_none \
    --encoders uni,keep --stain none --max-tiles 20000 --batch-size 128 --num-workers 6
echo "[done]"
