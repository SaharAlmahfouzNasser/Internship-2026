#!/bin/bash
# PTRC-HGSOC slides on ICE: copy the 348 SVS from Phoenix in 3 batches (ICE scratch cannot hold all 129 GB), TRIDENT segmentation +
# 20x/256px coordinates and UNI + KEEP encoding with the same settings as every other cohort, then remove that batch's slide copies
# (originals stay on Phoenix). Resumable: rerun to continue. Nov 26: only slides still missing UNI or KEEP features are copied
# (batch 1 was partly encoded on Nov 19), and batches are copied one at a time, never ahead, because ICE scratch has ~58 GB free.
# Needs the ICE->Phoenix ssh socket (~/.ssh/cm-phx, opened by the user on this login node) and a running ICE GPU session.
# Usage (tmux on the ICE login node that holds the socket): bash ptrc_ice.sh
H=$HOME/scratch; D=$H/PTRC-HGSOC; PY=$H/conda_envs/stain_enc/bin/python
SRC="/path/to/scratch/PTRC-HGSOC/slides/PKG - PTRC-HGSOC/data/"
SSH="ssh -o ControlPath=$HOME/.ssh/cm-phx"
export TRIDENT=$H/TRIDENT HF_HOME=$H/stain_ice/hf_cache
mkdir -p $D/slides $D/batches $D/logs
EXCL=$D/batches/exclude.txt; touch $EXCL   # slides left out on purpose, one "<file>.svs" per line (reason in exclude_reasons.txt)

gpu() {  # id of the running GPU holder job named ptrc_gpu (NVIDIA only; never another session such as a V100 Jupyter); wait for it
  while true; do
    J=$(squeue -u $USER -h -t R -n ptrc_gpu -o "%i" | head -1)
    [ -n "$J" ] && { echo $J; return; }; sleep 60
  done
}

# 0) slide sheet + three batches of whole patients (about 43 GB each), sizes taken from Phoenix
if [ ! -f $D/batches/b3.txt ]; then
  rsync -s -e "$SSH" <user>@login-phoenix.pace.gatech.edu:/path/to/scratch/PTRC-HGSOC/ptrc_slides.csv $D/ || exit 1
  $SSH <user>@login-phoenix.pace.gatech.edu "cd '$SRC' && find . -name '*.svs' -printf '%f %s\n'" > $D/batches/sizes.txt || exit 1
  $PY - <<PY
import pandas as pd
s = pd.read_csv("$D/ptrc_slides.csv", dtype=str)
sz = pd.read_csv("$D/batches/sizes.txt", sep=" ", names=["f", "b"]).set_index("f").b
s["bytes"] = [sz[f + ".svs"] for f in s["File Name"]]
per = s.groupby("Patient ID").bytes.sum().sort_index()
cut = per.cumsum() / per.sum()
for k in (1, 2, 3):
    pats = per.index[((cut > (k - 1) / 3) & (cut <= k / 3 + 1e-9)) | ((k == 1) & (cut <= 1 / 3))]
    b = s[s["Patient ID"].isin(pats)]
    (b["File Name"] + ".svs").to_csv(f"$D/batches/b{k}.txt", index=False, header=False)
    print(f"batch {k}: {b['Patient ID'].nunique()} patients, {len(b)} slides, {b.bytes.sum() / 1e9:.1f} GB", flush=True)
s.assign(slide_id=s["File Name"], path="$D/slides/" + s["File Name"] + ".svs")[["slide_id", "path"]].to_csv("$D/slides_all.csv", index=False)
PY
fi

todo() {  # slides of batch $1 that still lack a UNI or KEEP feature file -> b$1.todo.txt
  : > $D/batches/b$1.todo.txt
  while read f; do s=${f%.svs}
    grep -qxF "$f" $EXCL && continue
    { [ -f $D/features_none/features/uni/$s.h5 ] && [ -f $D/features_none/features/keep/$s.h5 ]; } || echo "$f" >> $D/batches/b$1.todo.txt
  done < $D/batches/b$1.txt
  echo "[$(date +%T)] batch $1: $(wc -l < $D/batches/b$1.todo.txt) of $(wc -l < $D/batches/b$1.txt) slides still to encode"
}

copy() {  # copy the slides of one batch still to encode (rsync resumes and verifies sizes)
  todo $1
  rsync -s -a --partial --files-from=$D/batches/b$1.todo.txt -e "$SSH" "<user>@login-phoenix.pace.gatech.edu:$SRC" $D/slides/ \
    && touch $D/batches/b$1.copied && echo "[$(date +%T)] batch $1 copied"
}

process() {  # segment, coords, encode one batch; then check every slide has both features and drop the batch's slide copies
  k=$1
  if [ ! -s $D/batches/b$k.todo.txt ]; then
    while read f; do rm -f "$D/slides/$f"; done < $D/batches/b$k.txt
    touch $D/batches/b$k.done; echo "[$(date +%T)] batch $k: nothing left to encode; its slide copies removed"; return 0
  fi
  echo "wsi" > $D/batches/b$k.trident.csv; cat $D/batches/b$k.todo.txt >> $D/batches/b$k.trident.csv
  (echo "slide_id,path"; sed "s/\.svs$//" $D/batches/b$k.todo.txt | awk -v d=$D/slides '{print $1","d"/"$1".svs"}') > $D/batches/b$k.slides.csv
  J=$(gpu); echo "[$(date +%T)] batch $k on GPU job $J"
  cd $H/scripts
  srun --jobid=$J --overlap bash -c "$PY trident_run.py --task seg --wsi_dir $D/slides --custom_list_of_wsis $D/batches/b$k.trident.csv --job_dir $D/trident --gpus 0 --segmenter hest --remove_artifacts --remove_penmarks && $PY trident_run.py --task coords --wsi_dir $D/slides --custom_list_of_wsis $D/batches/b$k.trident.csv --job_dir $D/trident --mag 20 --patch_size 256 --overlap 0" || return 1
  HF_HUB_OFFLINE=1 srun --jobid=$J --overlap $PY encode_slides.py --slides-csv $D/batches/b$k.slides.csv --coords-root $D/trident \
    --out-dir $D/features_none --encoders uni,keep --stain none --max-tiles 20000 --batch-size 128 --num-workers 6 || return 1
  miss=0
  for f in $(grep -vxFf $EXCL $D/batches/b$k.txt | sed "s/\.svs$//"); do
    for e in uni keep; do [ -f $D/features_none/features/$e/$f.h5 ] || miss=$((miss + 1)); done
  done
  [ $miss -eq 0 ] || { echo "batch $k: $miss features missing, slides kept for a rerun"; return 1; }
  while read f; do rm -f "$D/slides/$f"; done < $D/batches/b$k.txt
  touch $D/batches/b$k.done; echo "[$(date +%T)] batch $k encoded; its slide copies removed"
}

for k in 1 2 3; do
  [ -f $D/batches/b$k.done ] && continue
  copy $k || exit 1          # always recompute the to-do list; rsync skips slides already copied
  process $k || exit 1
done

# all slides: one aggregate pass (features only, no slides needed), then the replication on ICE CPU
J=$(gpu); cd $H/scripts
grep -vFf <(sed "s/\.svs$/,/" $EXCL) $D/slides_all.csv > $D/slides_use.csv   # all slides minus the excluded ones
HF_HUB_OFFLINE=1 srun --jobid=$J --overlap $PY encode_slides.py --slides-csv $D/slides_use.csv --coords-root $D/trident \
  --out-dir $D/features_none --encoders uni,keep --stain none --max-tiles 20000 --batch-size 128 --num-workers 6
rsync -s -e "$SSH" <user>@login-phoenix.pace.gatech.edu:/path/to/scratch/PTRC-HGSOC/proteome/PDC000360.json $D/
sbatch -A cse -q coc-ice -p ice-cpu -N1 -c 8 --mem=32G -t 4:00:00 -J ptrc_repl -o $H/crosscohort/logs/%x_%j.out --wrap \
  "export OMP_NUM_THREADS=8; cd $H/sage_code; $PY -u ptrc_replication.py $D/PDC000360.json $D/ptrc_slides.csv $D/features_none $H/crosscohort/ptrc"
echo "[$(date +%T)] all done; replication submitted"
