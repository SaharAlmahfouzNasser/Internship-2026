"""CHIMERA task 3: slide vectors pooled over different tile sets, for the region-match test (a collaborator's point 1).

For every task-3 patient with an RNA mask, four slide vectors are written (plain means of the challenge's UNI tile features):
  whole    all tiles (same as chimera_uni_mean.csv; recomputed here so all arms come from one pass)
  tissue   tiles inside the challenge's tissue mask (*_HE_mask.tif). The shipped tiles cover about 2.6x the tissue-mask area
           (3A_001: only 47% of tile centres fall on it), so `whole` includes much background; this arm separates "dropping
           background" from "matching the RNA region"
  mask     tiles whose centre lies inside the RNA mask (the region that was macrodissected for RNA)
  outside  tissue tiles outside the RNA mask
  random   a random subset of tissue tiles of the same size as `mask` (control: is any gain just from using fewer tiles?)
Coordinates are level-0 pixels (x, y of the tile's top-left corner; tile_size_lv0 pixels wide). The RNA mask's level-0 frame is the
slide's, so the lookup uses the 1/16 pyramid level (same size as the challenge's tissue mask) at the tile centre.

Usage: python chimera_mask_pool.py <chimera_task3 dir> <out dir>      (resumable: one .npz per patient)
"""
import os
import sys

import numpy as np
import pandas as pd
import tifffile
import torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import safe_io

DOWN = 16           # mask pyramid level used for the lookup (level 4 = 1/16)
ARMS = ("whole", "tissue", "mask", "outside", "random")
MIN_TILES = 20      # fewer tiles inside the mask than this: the mask arm is marked missing for that patient


def mask_level(path, down=DOWN):
    with tifffile.TiffFile(path) as t:
        full = t.pages[0].shape[:2]
        for p in t.pages:
            if round(full[0] / p.shape[0]) == down:
                return p.asarray() > 0, full
    raise RuntimeError(f"{path}: no 1/{down} level")


def pool_one(feat_path, coord_path, mask_path, tissue_path, seed=0):
    c = np.load(coord_path)
    F = torch.load(feat_path, map_location="cpu", weights_only=False)
    F = F.float().numpy() if hasattr(F, "numpy") else np.asarray(F, np.float32)
    if len(F) != len(c):
        raise RuntimeError(f"{feat_path}: {len(F)} features vs {len(c)} coordinates")
    m, full = mask_level(mask_path)
    cy = np.clip((c["y"] + c["tile_size_lv0"] // 2) // DOWN, 0, m.shape[0] - 1)
    cx = np.clip((c["x"] + c["tile_size_lv0"] // 2) // DOWN, 0, m.shape[1] - 1)
    inside = m[cy, cx]
    with tifffile.TiffFile(tissue_path) as t:            # the tissue mask's first page is already the 1/16 level
        tm = t.pages[0].asarray() > 0
    tissue = tm[np.clip(cy, 0, tm.shape[0] - 1), np.clip(cx, 0, tm.shape[1] - 1)]
    out = dict(whole=F.mean(0), n_tiles=len(F), n_mask=int(inside.sum()), n_tissue=int(tissue.sum()),
               n_mask_on_tissue=int((inside & tissue).sum()))
    if tissue.sum() >= MIN_TILES:
        out["tissue"] = F[tissue].mean(0)
    if inside.sum() >= MIN_TILES:
        out["mask"] = F[inside].mean(0)
        pool = np.where(tissue)[0] if tissue.sum() >= inside.sum() else np.arange(len(F))
        rnd = np.random.default_rng(seed).choice(pool, int(inside.sum()), replace=False)
        out["random"] = F[rnd].mean(0)
    rest = tissue & ~inside
    if rest.sum() >= MIN_TILES:
        out["outside"] = F[rest].mean(0)
    return out


def main():
    root, out = sys.argv[1], sys.argv[2]
    os.makedirs(os.path.join(out, "per_patient"), exist_ok=True)
    masks = {f[:-4]: f for f in os.listdir(os.path.join(root, "rna_masks")) if f.endswith(".tif")}
    feats = sorted(f[:-6] for f in os.listdir(os.path.join(root, "features")) if f.endswith("_HE.pt"))
    rows = []
    for pid in feats:                                   # pid like 3A_001; mask name A_001
        mname = pid[1:]
        rec = dict(patient=pid, has_mask=mname in masks)
        cache = os.path.join(out, "per_patient", f"{pid}.npz")
        if rec["has_mask"]:
            if not os.path.exists(cache):
                r = pool_one(os.path.join(root, "features", f"{pid}_HE.pt"), os.path.join(root, "coordinates", f"{pid}_HE.npy"),
                             os.path.join(root, "rna_masks", masks[mname]), os.path.join(root, "he_tissue_masks", f"{pid}_HE_mask.tif"))
                tmp = cache[:-4] + ".tmp.npz"
                np.savez(tmp, **{k: v for k, v in r.items()})
                os.replace(tmp, cache)
            z = np.load(cache)
            rec.update(n_tiles=int(z["n_tiles"]), n_tissue=int(z["n_tissue"]), n_mask=int(z["n_mask"]),
                       n_mask_on_tissue=int(z["n_mask_on_tissue"]), arms=",".join(k for k in ARMS if k in z))
            print(f"{pid}: {rec['n_mask']} of {rec['n_tiles']} tiles in the RNA mask ({rec['n_tissue']} on tissue)", flush=True)
        rows.append(rec)
    summ = pd.DataFrame(rows)
    safe_io.write_csv(summ, os.path.join(out, "mask_pool_summary.csv"), index=False)
    for arm in ARMS:
        vecs = {}
        for pid in summ.patient[summ.has_mask]:
            z = np.load(os.path.join(out, "per_patient", f"{pid}.npz"))
            if arm in z:
                vecs[pid] = z[arm]
        safe_io.write_csv(pd.DataFrame(vecs).T, os.path.join(out, f"chimera_uni_{arm}.csv"), index=True)
        print(f"{arm}: {len(vecs)} patients", flush=True)


if __name__ == "__main__":
    main()
