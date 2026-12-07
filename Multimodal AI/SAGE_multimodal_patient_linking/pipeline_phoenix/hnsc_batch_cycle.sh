#!/bin/bash
# HNSC run 25 batch cycle (hnsc_dx_test_plan.md, Final version change 7), run on the Mac with the cm-ice and cm-phx sockets open.
# For batch K = start..7: wait for dx/batchK.verified (or a failed encode) -> copy that batch's features ICE -> Mac -> Phoenix ->
# compare names and sizes -> append to deleted_raw_manifest.csv -> keep no-tissue slides in raw/no_tissue -> delete raw/batchK ->
# submit batch K+1 download + encode. Stops (deleting nothing) on any failed check or lost connection.
set -u
START=${1:-3}
ICE="ssh -o ControlPath=$HOME/.ssh/cm-ice -o BatchMode=yes <user>@login-ice.pace.gatech.edu"
PHX="ssh -o ControlPath=$HOME/.ssh/cm-phx -o BatchMode=yes <user>@login-phoenix.pace.gatech.edu"
T=/private/tmp/claude-501/-Users-<user>-Agentic-AI-Internship/6f5fc985-f807-44bd-b0f1-eda3ec1ccf51/scratchpad/hnsc_feat
mkdir -p $T/features_none/features
log() { echo "[$(date +%H:%M)] $*"; }
for K in $(seq $START 7); do
  B=$(printf %02d $K)
  log "batch $B: waiting for encode"
  while :; do
    st=$($ICE "cd ~/scratch/TCGA-HNSC/dx; [ -f batch$B.verified ] && echo VERIFIED || (squeue -u \$USER -h -n hgpu$B,hdl$B | wc -l)") || { log "ICE connection lost; stopping"; exit 2; }
    [ "$st" = "VERIFIED" ] && break
    if [ "$st" = "0" ]; then log "batch $B: no job running and not verified; stopping for inspection"; exit 3; fi
    sleep 300
  done
  $ICE "cut -d, -f1 ~/scratch/TCGA-HNSC/dx/verified_batch$B.csv | tail -n +2" > $T/b$B.txt || exit 2
  for e in uni keep; do sed "s#^#$e/#; s#\$#.h5#" $T/b$B.txt; done > $T/b${B}_files.txt
  log "batch $B: $(wc -l < $T/b$B.txt) verified slides; copying features"
  L='while read f; do echo "$f $(stat -c %s $f 2>/dev/null)"; done'
  if [ "${DIRECT:-0}" = "1" ]; then
    # Slow Mac uplink: the user copies ICE -> Phoenix directly (password + Duo); wait until Phoenix holds every file at ICE's size.
    log "batch $B: waiting for the direct ICE -> Phoenix copy"
    $ICE "cd ~/scratch/TCGA-HNSC/dx/features_none/features; $L" < $T/b${B}_files.txt | sort > $T/i$B || exit 2
    while :; do
      $PHX "cd /path/to/scratch/TCGA-HNSC/features_none/features; $L" < $T/b${B}_files.txt | sort > $T/p$B || { log "Phoenix connection lost; stopping"; exit 2; }
      diff -q $T/i$B $T/p$B >/dev/null && break
      sleep 300
    done
  else
  rsync -a --files-from=$T/b${B}_files.txt -e "ssh -o ControlPath=$HOME/.ssh/cm-ice" <user>@login-ice.pace.gatech.edu:scratch/TCGA-HNSC/dx/features_none/features/ $T/features_none/features/ || { log "copy from ICE failed"; exit 4; }
  rsync -a --files-from=$T/b${B}_files.txt -e "ssh -o ControlPath=$HOME/.ssh/cm-phx" $T/features_none/features/ <user>@login-phoenix.pace.gatech.edu:/path/to/scratch/TCGA-HNSC/features_none/features/ || { log "copy to Phoenix failed"; exit 4; }
  fi
  $ICE "cd ~/scratch/TCGA-HNSC/dx/features_none/features; $L" < $T/b${B}_files.txt | sort > $T/i$B
  $PHX "cd /path/to/scratch/TCGA-HNSC/features_none/features; $L" < $T/b${B}_files.txt | sort > $T/p$B
  if [ ! -s $T/i$B ] || ! diff -q $T/i$B $T/p$B >/dev/null || [ $(wc -l < $T/i$B) -ne $(wc -l < $T/b${B}_files.txt) ]; then log "batch $B: Phoenix copy does NOT match; stopping, nothing deleted"; exit 5; fi
  log "batch $B: $(wc -l < $T/i$B) feature files match on Phoenix; recording and deleting raw"
  $ICE "cd ~/scratch/TCGA-HNSC && python3 - $B" <<'EOF' || { log "manifest step failed; stopping"; exit 6; }
import json, csv, os, sys
B = sys.argv[1]
m = json.load(open(f"dx/manifests/slides_batch{B}.json"))
ver = {r["slide_id"]: r["ok"] for r in csv.DictReader(open(f"dx/verified_batch{B}.csv"))}
rows, keep = [], []
for h in m:
    p = os.path.join(f"raw/batch{B}/Slide_Image", h["file_name"]); stem = h["file_name"][:-4]
    if stem not in ver:
        keep.append(h["file_name"]); continue
    rows.append(dict(file_name=h["file_name"], gdc_file_id=h["file_id"], md5=h["md5sum"], size=h["file_size"], present=os.path.exists(p),
                     features_verified=ver[stem], phoenix_copy_checked=True, batch=B))
assert rows and all(r["present"] and r["features_verified"] == "True" for r in rows), "not all present and verified"
with open("dx/deleted_raw_manifest.csv", "a", newline="") as f:
    csv.DictWriter(f, fieldnames=list(rows[0])).writerows(rows)
if keep:
    open("dx/no_tissue_kept.txt", "a").write("\n".join(keep) + "\n")
os.makedirs("raw/no_tissue", exist_ok=True)
for k in keep:
    src = os.path.join(f"raw/batch{B}/Slide_Image", k)
    if os.path.exists(src):
        os.replace(src, os.path.join("raw/no_tissue", k))
print(len(rows), "recorded;", len(keep), "kept (no tissue)")
EOF
  $ICE "cd ~/scratch/TCGA-HNSC && rm -f raw/batch$B/Slide_Image/*.svs && rmdir raw/batch$B/Slide_Image raw/batch$B && touch dx/batch$B.raw_deleted && echo deleted" || { log "delete failed"; exit 7; }
  N=$((K + 1)); NB=$(printf %02d $N)
  if [ $N -le 7 ]; then
    sleep 60   # let the quota count catch up after deletion
    $ICE "cd ~/scratch/TCGA-HNSC/code; j=\$(sbatch --parsable -J hdl$NB hnsc_download.sbatch slides_batch$NB.json batch$NB); g=\$(sbatch --parsable -J hgpu$NB --dependency=afterok:\$j hnsc_gpu.sbatch $N); echo submitted batch $NB \$j \$g" || exit 8
  fi
done
log "all batches done"
