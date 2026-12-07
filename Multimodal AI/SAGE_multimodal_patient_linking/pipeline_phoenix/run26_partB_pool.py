"""Run 26 Part B, step 1 (rules: run26_chimera_gx_plan.md, Final version, Part B): slide vectors from our pipeline's tiles, per arm.

Same arms and lookups as chimera_mask_pool.py (earlier region test), for our TRIDENT/KEEP-backbone and UNI features:
  whole, tissue (challenge tissue mask), mask (tile centre inside the RNA mask), outside (tissue outside the mask), random (random
  tissue tiles, same count as mask), plus NEW random_contig: a contiguous patch of tissue tiles of the same count as mask (the tissue
  tiles nearest a random tissue tile), so the control is as spatially clustered as the RNA region.
Earlier MIN_TILES = 20 kept for the like-for-like arms. For the win-rate (secondary), 10 matched draws per patient:
  n = min(inside, outside) capped at 500, only if inside >= 16 and outside >= 16; arms inside / outside / random_contig, each the mean of
  n tiles drawn (inside, outside) or a contiguous n-tile patch (random_contig).
Usage: python run26_partB_pool.py <chimera_task3 dir> <out dir>   (resumable; one .npz per patient)
"""
import os, sys
import numpy as np, pandas as pd, h5py, tifffile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import safe_io

DOWN, MIN_TILES, MIN_WIN, CAP, NDRAW = 16, 20, 16, 500, 10
ENC = {"keep": "features_backbone", "uni": "features"}


def mask_level(path, down=DOWN):
    with tifffile.TiffFile(path) as t:
        full = t.pages[0].shape[:2]
        for p in t.pages:
            if round(full[0] / p.shape[0]) == down:
                return p.asarray() > 0
    raise RuntimeError(f"{path}: no 1/{down} level")


def contig(xy, pool_idx, n, rng):
    c = xy[rng.choice(pool_idx)]
    d = ((xy[pool_idx] - c) ** 2).sum(1)
    return pool_idx[np.argsort(d)[:n]]


def pool_one(root, pid, mname):
    rec, out = {}, {}
    m = mask_level(os.path.join(root, "rna_masks", mname))
    with tifffile.TiffFile(os.path.join(root, "he_tissue_masks", f"{pid}_HE_mask.tif")) as t:
        tm = t.pages[0].asarray() > 0
    for enc, key in ENC.items():
        with h5py.File(os.path.join(root, "ours/features_none/features", enc, f"{pid}_HE.h5"), "r") as h:
            F, c = h[key][:].astype(np.float32), h["coords"][:]
        with h5py.File(os.path.join(root, "ours/trident/20x_256px_0px_overlap/patches", f"{pid}_HE_patches.h5"), "r") as hp:
            ts = int(hp["coords"].attrs["patch_size_level0"])   # level-0 tile size per slide (512 on 40x scans, 256 on 20x)
        cy = np.clip((c[:, 1] + ts // 2) // DOWN, 0, m.shape[0] - 1); cx = np.clip((c[:, 0] + ts // 2) // DOWN, 0, m.shape[1] - 1)
        inside = m[cy, cx]; tissue = tm[np.clip(cy, 0, tm.shape[0] - 1), np.clip(cx, 0, tm.shape[1] - 1)]
        rest = tissue & ~inside
        rec.update(n_tiles=len(F), n_tissue=int(tissue.sum()), n_mask=int(inside.sum()), n_outside=int(rest.sum()))
        rng = np.random.default_rng(0)
        out[f"{enc}_whole"] = F.mean(0)
        if tissue.sum() >= MIN_TILES:
            out[f"{enc}_tissue"] = F[tissue].mean(0)
        if inside.sum() >= MIN_TILES:
            out[f"{enc}_mask"] = F[inside].mean(0)
            pool = np.where(tissue)[0] if tissue.sum() >= inside.sum() else np.arange(len(F))
            out[f"{enc}_random"] = F[rng.choice(pool, int(inside.sum()), replace=False)].mean(0)
            out[f"{enc}_random_contig"] = F[contig(c, pool, int(inside.sum()), rng)].mean(0)
        if rest.sum() >= MIN_TILES:
            out[f"{enc}_outside"] = F[rest].mean(0)
        ii, oo, tt = np.where(inside)[0], np.where(rest)[0], np.where(tissue)[0]
        if len(ii) >= MIN_WIN and len(oo) >= MIN_WIN:
            n = min(len(ii), len(oo), CAP); r2 = np.random.default_rng(1)
            out[f"{enc}_draw_inside"] = np.stack([F[r2.choice(ii, n, replace=False)].mean(0) for _ in range(NDRAW)])
            out[f"{enc}_draw_outside"] = np.stack([F[r2.choice(oo, n, replace=False)].mean(0) for _ in range(NDRAW)])
            out[f"{enc}_draw_random_contig"] = np.stack([F[contig(c, tt, n, r2)].mean(0) for _ in range(NDRAW)])
            rec["n_draw"] = n
    return rec, out


def main():
    root, outd = sys.argv[1], sys.argv[2]
    os.makedirs(os.path.join(outd, "per_patient"), exist_ok=True)
    masks = {f[:-4]: f for f in os.listdir(os.path.join(root, "rna_masks")) if f.endswith(".tif")}
    pids = sorted(f[:-6] for f in os.listdir(os.path.join(root, "ours/features_none/features/keep")) if f.endswith("_HE.h5"))
    rows = []
    for pid in pids:
        rec = dict(patient=pid, has_mask=pid[1:] in masks)
        cache = os.path.join(outd, "per_patient", f"{pid}.npz")
        if rec["has_mask"]:
            if not os.path.exists(cache):
                r, o = pool_one(root, pid, masks[pid[1:]])
                tmp = cache[:-4] + ".tmp.npz"; np.savez(tmp, **o); os.replace(tmp, cache)
                pd.Series(r).to_json(cache[:-4] + ".json")
            rec.update(pd.read_json(cache[:-4] + ".json", typ="series").to_dict())
            print(pid, rec.get("n_mask"), "of", rec.get("n_tiles"), "in mask; draw n", rec.get("n_draw"), flush=True)
        rows.append(rec)
    S = pd.DataFrame(rows); safe_io.write_csv(S, os.path.join(outd, "mask_pool_summary.csv"), index=False)
    for enc in ENC:
        for arm in ("whole", "tissue", "mask", "outside", "random", "random_contig"):
            v = {}
            for pid in S.patient[S.has_mask]:
                z = np.load(os.path.join(outd, "per_patient", f"{pid}.npz"))
                if f"{enc}_{arm}" in z:
                    v[pid] = z[f"{enc}_{arm}"]
            os.makedirs(os.path.join(outd, enc), exist_ok=True)
            # file name as chimera_mask_align.py expects (it reads chimera_uni_<arm>.csv); folder says which encoder
            safe_io.write_csv(pd.DataFrame(v).T, os.path.join(outd, enc, f"chimera_uni_{arm}.csv"), index=True)
            print(enc, arm, len(v), "patients", flush=True)


if __name__ == "__main__":
    main()
