#!/bin/bash
# Second bf16 run, GPU reproducibility check (lives outside git).
#SBATCH -J kdg-repro
#SBATCH -A cse
#SBATCH -q coc-ice
#SBATCH -p coc-gpu
#SBATCH -N1
#SBATCH -n1
#SBATCH -c8
#SBATCH --mem=32G
#SBATCH -t 1:30:00
# GPU: swap l40s for rtx_6000, a40 or a100 (or override: sbatch --gres=gpu:a100:1 ...). Not v100 (16 GB).
#SBATCH --gres=gpu:l40s:1
#SBATCH --no-requeue
#SBATCH -o /path/to/ice_scratch/kdg_logs/repro_gpu_%j.log
#SBATCH -e /path/to/ice_scratch/kdg_logs/repro_gpu_%j.log
set -euo pipefail

cd /path/to/ice_scratch/kdg_repro
source /path/to/ice_scratch/knowing-doing-gap/.venv/bin/activate
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONWARNINGS LIMIT QUESTIONS MODEL SEED PYTHON
OUTDIR=results_repro_gpu
export HF_HOME=/path/to/ice_scratch/hf_home
export HF_HUB_OFFLINE=1
export PYTHONUNBUFFERED=1
RI=$OUTDIR/run_info.json

echo "== $(date) job ${SLURM_JOB_ID:-none} on $(hostname), commit $(git rev-parse --short HEAD)"
nvidia-smi

# Never mix with an earlier run, and make sure the precision check reads only this run's file.
if [ -e "$OUTDIR" ]; then echo "ABORT: $OUTDIR already exists."; exit 1; fi
if [ "$(git rev-parse HEAD)" != f7c9a8afcd4830a2f176900ff5703e66553df839 ] || [ -n "$(git status --porcelain)" ]; then echo "ABORT: clone is not a clean f7c9a8a"; exit 1; fi

# Preflight: the cached model loads offline, in bf16, entirely on the GPU.
echo "== preflight"
python - <<'PY'
import sys
sys.path.insert(0, "src/probe")
import torch
from hf_runtime import load_model
tok, model, info = load_model("Qwen/Qwen2.5-7B-Instruct", "bf16")
bad = [n for n, p in model.named_parameters() if p.device.type != "cuda"]
types = {p.dtype for p in model.parameters()}
print("preflight:", info, types, f"allocated {torch.cuda.memory_allocated() / 2**30:.1f} GiB")
if bad:
    sys.exit(f"ABORT: {len(bad)} parameters are not on the GPU, e.g. {bad[0]}")
if types != {torch.bfloat16}:
    sys.exit(f"ABORT: parameter dtypes are {types}, expected only bf16")
PY

check() {  # every stage recorded so far must be bf16
  python - "$RI" <<'PY'
import json, sys
d = json.load(open(sys.argv[1]))
p = {k: v["precision"] for k, v in d.items() if isinstance(v, dict) and "precision" in v}
print("precision check:", p)
sys.exit(0 if p and set(p.values()) == {"bf16"} else 1)
PY
}

echo "== run $(date)"
setsid env OUT=$OUTDIR PRECISION=bf16 N_JOBS=8 ./run_probe.sh all &
RUN=$!
trap 'kill -TERM -- -$RUN 2>/dev/null || true' TERM INT

# run_info.json first appears after the necessity stage: check it then, and stop the run if it is wrong.
while kill -0 "$RUN" 2>/dev/null && [ ! -s "$RI" ]; do sleep 10; done
if [ -s "$RI" ]; then
  sleep 5
  if ! check; then
    echo "ABORT: precision is not bf16"; kill -TERM -- -$RUN 2>/dev/null || true; exit 1
  fi
fi

rc=0; wait "$RUN" || rc=$?
if [ "$rc" -ne 0 ]; then echo "== FAILED: run_probe.sh exit $rc $(date)"; exit "$rc"; fi
check || { echo "ABORT: precision is not bf16"; exit 1; }
echo "== DONE $(date)"
