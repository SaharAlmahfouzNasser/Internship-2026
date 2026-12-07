"""Full-cohort WSI encoding (batch job). Run via encode_slides.sbatch.

For every slide: read the TRIDENT tile coordinates, read each tile ONCE, feed the same tiles to every
encoder that uses that tile size, and save per-slide patch features (+ coordinates). Safe to re-run:
finished (slide, encoder) pairs are skipped. At the end, mean-pooled slide embeddings are written.
"""
import argparse
import json
import os
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import wsi_utils as W  # noqa: E402


def out_path(out_dir, enc, slide_id):
    return Path(out_dir) / "features" / enc / f"{slide_id}.h5"


def find_coords(coords_dir, slide_id):
    p = Path(coords_dir) / f"{slide_id}_patches.h5"
    if p.exists():
        return p
    hits = sorted(Path(coords_dir).glob(f"{slide_id}*.h5"))
    return hits[0] if hits else None


def save_features(path, res, coords, attrs):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    with h5py.File(tmp, "w") as f:
        for k, v in res.items():
            f.create_dataset(k, data=v.astype(np.float16))
        f.create_dataset("coords", data=coords)
        for k, v in attrs.items():
            f.attrs[k] = v
    os.replace(tmp, path)


def aggregate(out_dir, enc_names, slide_ids):
    """Mean-pool each slide's patch features (float32) into slide embeddings, one .npy per encoder/feature."""
    for enc in enc_names:
        rows, order = {}, []
        for sid in slide_ids:
            p = out_path(out_dir, enc, sid)
            if not p.exists():
                continue
            with h5py.File(p, "r") as f:
                for k in f.keys():
                    if k == "coords":
                        continue
                    rows.setdefault(k, []).append(f[k][:].astype(np.float32).mean(0))
                order.append(sid)
        for k, v in rows.items():
            suffix = "" if k == "features" else f"_{k.replace('features_', '')}"
            np.save(Path(out_dir) / f"slide_embeddings_{enc}{suffix}.npy", np.stack(v))
        if order:
            pd.Series(order, name="slide_id").to_csv(Path(out_dir) / f"slide_order_{enc}.csv", index=False)
        print(f"aggregated {enc}: {len(order)} slides")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--slides-csv", required=True, help="columns: slide_id, path")
    ap.add_argument("--coords-root", required=True, help="TRIDENT job dir containing 20x_256px_0px_overlap/ etc.")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--encoders", default="uni,uni2h,conch,keep")
    ap.add_argument("--stain", choices=["none", "reinhard"], default="none")
    ap.add_argument("--reinhard-target", default=None, help="json with mean/std (required for reinhard)")
    ap.add_argument("--max-tiles", type=int, default=20000)
    ap.add_argument("--batch-size", type=int, default=128)
    ap.add_argument("--num-workers", type=int, default=8)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--limit", type=int, default=None, help="only the first N slides (for a smoke test)")
    a = ap.parse_args()

    enc_names = a.encoders.split(",")
    slides = pd.read_csv(a.slides_csv)
    if a.limit:
        slides = slides.head(a.limit)
    target = None
    if a.stain == "reinhard":
        target = json.load(open(a.reinhard_target))
    groups = {}
    for n in enc_names:
        groups.setdefault(W.TILE_PX[n], []).append(n)

    todo = []
    for r in slides.itertuples():
        for px, names in groups.items():
            miss = [n for n in names if not out_path(a.out_dir, n, r.slide_id).exists()]
            if miss:
                todo.append((r, px, miss))
    print(f"{len(slides)} slides; {len(todo)} (slide, tile-size) jobs remaining", flush=True)

    encoders = {}
    if todo:
        import torch
        device = "cuda" if torch.cuda.is_available() else "cpu"
        print("device:", device, flush=True)
        for n in enc_names:
            if any(n in miss for _, _, miss in todo):
                encoders[n] = W.load_encoder(n, device)
                print("loaded", n, flush=True)

    fail_path = Path(a.out_dir) / "failures.csv"
    norm_cache = {}
    t0 = time.time()
    for i, (r, px, miss) in enumerate(todo):
        try:
            cdir = Path(a.coords_root) / f"20x_{px}px_0px_overlap" / "patches"
            cpath = find_coords(cdir, r.slide_id)
            if cpath is None:
                raise FileNotFoundError(f"no coords file for {r.slide_id} in {cdir}")
            coords, size0, attrs = W.load_coords(cpath)
            idx = W.subsample(coords, a.max_tiles, r.slide_id, a.seed)
            if r.slide_id not in norm_cache:
                norm_cache = {r.slide_id: W.make_norm(r.path, target)}
            ds = W.TileDataset(r.path, coords[idx], size0, px, norm_cache[r.slide_id])
            res = W.encode_tiles(ds, [encoders[n] for n in miss], a.batch_size, a.num_workers)
            for n in miss:
                save_features(out_path(a.out_dir, n, r.slide_id), res[n], coords[idx],
                              {"encoder": n, "stain": a.stain, "tile_px": px, "level0_tile_px": size0,
                               "n_tiles_total": int(len(coords)), "n_tiles_used": int(len(idx))})
        except Exception as e:  # keep going; failures are listed for a later retry
            print(f"FAILED {r.slide_id} ({px}px): {e}", flush=True)
            with open(fail_path, "a") as f:
                f.write(f"{r.slide_id},{px},{str(e).replace(',', ';')[:200]}\n")
        if (i + 1) % 10 == 0:
            el = time.time() - t0
            print(f"[{i + 1}/{len(todo)}] {el / 60:.1f} min elapsed, ~{el / (i + 1) * (len(todo) - i - 1) / 60:.0f} min left", flush=True)

    aggregate(a.out_dir, enc_names, slides["slide_id"].tolist())
    print("done", flush=True)


if __name__ == "__main__":
    main()
