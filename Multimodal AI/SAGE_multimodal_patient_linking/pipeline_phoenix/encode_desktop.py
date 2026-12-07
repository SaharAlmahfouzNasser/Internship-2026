"""Step 4 of notebook 20 on another machine with an NVIDIA GPU (the last pilot slides, when the cluster has no GPU free).

Same computation as notebook 20, Step 4: each slide's tiles (at most 1,000, same seed) are read once, normalized four ways
(A none, B Reinhard, M Macenko, V Vahadane), and fed to UNI and KEEP; the slide vector is the mean over tiles.
Nothing is fitted here: the stain fits and the references come from the cluster's stain_fits.pkl.

Folder given by --root (everything is read from here; nothing outside it is touched):
  data/                 the slide files (.svs) and their TRIDENT coordinate files (*_patches.h5), flat
  pilot_slides.csv      from  <wsi>/pilot/pilot_slides.csv  on the cluster
  stain_fits.pkl        from  stain_study/stain_fits.pkl     (all 198 slides: the references are averages over all of them)
  reinhard_target.json  from  <wsi>/reinhard_target.json
  reference_arms/       the cluster's .npz files of 3 slides that are ALREADY encoded there (consistency check)
  hf_cache/             copy of the cluster's Hugging Face cache (UNI, KEEP); never downloads unless --allow-download
Results: out/arms/<slide>.npz (copy these to the cluster's stain_study/arms/); out/check_arms/ for the check slides.

Run:  python encode_desktop.py --root ~/stain_desktop
First the 3 check slides are encoded and compared with the cluster's files (every arm vector must have cosine >= --cos-min,
default 0.9999 (a relative difference under about 1.4%), fixed before the run); only if they agree are the other slides encoded. Safe to run again: finished slides are skipped.
"""
import argparse
import csv
import json
import os
import pickle
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

ARM_IDS = ["A", "B", "M", "V"]                       # none, Reinhard, Macenko, Vahadane
ENC_KEYS = {"uni": "features", "keep": "features_backbone"}
EMB_NAME = {"uni": "uni", "keep": "keep_backbone"}
MAX_TILES, SEED = 1000, 0


def find_coords(data_dir, sid):
    p = data_dir / f"{sid}_patches.h5"
    if p.exists():
        return p
    hits = sorted(data_dir.glob(f"{sid}*.h5"))
    return hits[0] if hits else None


def load_setup(root):
    import stain_utils as SU
    with open(root / "pilot_slides.csv", newline="") as f:
        pilot = [{"slide_id": str(r["slide_id"]), "file": Path(r["path"]).name} for r in csv.DictReader(f)]
    fits = pickle.load(open(root / "stain_fits.pkl", "rb"))
    use = [r["slide_id"] for r in pilot if r["slide_id"] in fits and fits[r["slide_id"]]["macenko"] is not None
           and fits[r["slide_id"]]["vahadane"] is not None]
    if len(use) != len(pilot):
        raise SystemExit(f"stain_fits.pkl covers {len(use)} of {len(pilot)} pilot slides: the references would differ from the "
                         "cluster's. Copy the complete file from stain_study/.")
    ref = {m: SU.make_reference([fits[s][m] for s in use]) for m in ("macenko", "vahadane")}
    rt = json.load(open(root / "reinhard_target.json"))
    r_tgt = (np.asarray(rt["mean"], np.float32), np.asarray(rt["std"], np.float32))
    return pilot, fits, ref, r_tgt


def encode_slide(row, data_dir, fits, ref, r_tgt, encoders, workers):
    import wsi_utils as W
    import stain_utils as SU
    sid = row["slide_id"]
    rec = fits[sid]
    arms = [("A", "none", None), ("B", "reinhard", (rec["lab_mean"], rec["lab_std"], *r_tgt)),
            ("M", "stain", (rec["macenko"], ref["macenko"])), ("V", "stain", (rec["vahadane"], ref["vahadane"]))]
    coords, size0, _ = W.load_coords(find_coords(data_dir, sid))
    idx = W.subsample(coords, MAX_TILES, sid, SEED)
    ds = SU.MultiArmTileDataset(data_dir / row["file"], coords[idx], size0, 256, arms)
    res, n = SU.encode_arms(ds, encoders, ENC_KEYS, len(ARM_IDS), batch_size=32, num_workers=workers)
    arrays = {f"{EMB_NAME[en]}__{ARM_IDS[a]}": v.astype(np.float32) for (en, a), v in res.items()}
    if not all(np.isfinite(v).all() for v in arrays.values()):
        return None, n
    return arrays, n


def run(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", required=True)
    ap.add_argument("--workers", type=int, default=4, help="tile-reading processes (default 4)")
    ap.add_argument("--device", default="cuda", choices=["cuda", "cpu"], help="cpu is only for testing the script")
    ap.add_argument("--cos-min", type=float, default=0.9999)
    ap.add_argument("--no-check", action="store_true", help="skip the consistency check (not recommended)")
    ap.add_argument("--limit", type=int, default=None, help="encode at most this many slides (speed test)")
    ap.add_argument("--allow-download", action="store_true", help="let Hugging Face downloads happen (off by default)")
    a = ap.parse_args(argv)
    root = Path(a.root).expanduser().resolve()
    os.environ.setdefault("HF_HOME", str(root / "hf_cache"))
    if not a.allow_download:
        os.environ["HF_HUB_OFFLINE"] = "1"

    import torch
    import wsi_utils as W
    import stain_utils as SU
    if a.device == "cuda":
        assert torch.cuda.is_available(), "no CUDA GPU visible to torch"
        print("GPU:", torch.cuda.get_device_name(0), flush=True)
    data_dir, out_dir, chk_dir = root / "data", root / "out" / "arms", root / "out" / "check_arms"
    out_dir.mkdir(parents=True, exist_ok=True)
    chk_dir.mkdir(parents=True, exist_ok=True)

    pilot, fits, ref, r_tgt = load_setup(root)
    print(f"{len(pilot)} pilot slides, references from {len(pilot)} fits", flush=True)
    ref_ids = sorted(p.stem for p in (root / "reference_arms").glob("*.npz")) if (root / "reference_arms").exists() else []
    by_id = {r["slide_id"]: r for r in pilot}

    # UNI before KEEP, once per process (loading KEEP changes timm's LayerScale class)
    encoders = [W.load_encoder("uni", a.device), W.load_encoder("keep", a.device)]

    if ref_ids and not a.no_check:
        print(f"\nConsistency check on {len(ref_ids)} slides already encoded on the cluster (cosine >= {a.cos_min} for every arm):", flush=True)
        worst, ok = 1.0, True
        for sid in ref_ids:
            arrays, _ = encode_slide(by_id[sid], data_dir, fits, ref, r_tgt, encoders, a.workers)
            if arrays is None:
                raise SystemExit(f"non-finite values for {sid}")
            SU.save_npz_atomic(chk_dir / f"{sid}.npz", **arrays)
            ref_z = np.load(root / "reference_arms" / f"{sid}.npz")
            coss = []
            for k, v in arrays.items():
                v64, r64 = v.astype(np.float64), ref_z[k].astype(np.float64)
                coss.append(float(v64 @ r64 / (np.linalg.norm(v64) * np.linalg.norm(r64))))
            worst, ok = min(worst, min(coss)), ok and min(coss) >= a.cos_min
            print(f"  {sid[:23]}  lowest cosine over the {len(coss)} arm vectors: {min(coss):.6f}", flush=True)
        print(f"lowest cosine overall {worst:.6f} -> {'AGREES with the cluster' if ok else 'DOES NOT AGREE'}", flush=True)
        if not ok:
            raise SystemExit("The encoders here give different slide vectors from the cluster's. Do not use this machine's output. "
                             "Check the library versions (transformers 4.57.6, timm 1.0.30, torch 2.14) and the weights.")
    elif not ref_ids:
        print("no reference_arms/ files: consistency check skipped", flush=True)

    todo = [r for r in pilot if r["slide_id"] not in ref_ids and (data_dir / r["file"]).exists()
            and not (out_dir / f"{r['slide_id']}.npz").exists()]
    no_coords = [r["slide_id"] for r in todo if find_coords(data_dir, r["slide_id"]) is None]
    if no_coords:
        print("no coordinate file for:", no_coords, "-- skipped", flush=True)
        todo = [r for r in todo if r["slide_id"] not in no_coords]
    if a.limit:
        todo = todo[:a.limit]
    print(f"\n{len(todo)} slides to encode", flush=True)
    t0 = time.time()
    for i, r in enumerate(todo):
        arrays, n = encode_slide(r, data_dir, fits, ref, r_tgt, encoders, a.workers)
        if arrays is None:
            print("non-finite values for", r["slide_id"], "-- not saved", flush=True)
            continue
        SU.save_npz_atomic(out_dir / f"{r['slide_id']}.npz", n_tiles=n, **arrays)
        if i < 3 or (i + 1) % 5 == 0:
            el = time.time() - t0
            print(f"[{i + 1}/{len(todo)}] {el / 60:.1f} min, about {el / (i + 1) * (len(todo) - i - 1) / 60:.0f} min left", flush=True)
    print(f"{len(list(out_dir.glob('*.npz')))} slides in {out_dir} -- copy them to stain_study/arms/ on the cluster", flush=True)


if __name__ == "__main__":
    run()
