"""Turn the CHIMERA task-3 (bladder, BCG-treated NMIBC) folder into three small tables for notebook 15.

Run on a machine that can see the Emory share (the Mac with the VPN on), then scp the output folder to Phoenix.

    python prepare_chimera.py                      # RNA + clinical + QC tables, then mean-pooled slide features
    python prepare_chimera.py --skip-features      # only the quick tables
    python prepare_chimera.py --only 3A_001        # pool a single slide (timing test)
    python prepare_chimera.py --pool-only --feat-dir /path/to/scratch/chimera_task3/features --out ~/multimodal_ai_sage/chimera_prepared   # on Phoenix

Slide features: each slide has one tile-level file (about 240k tiles x 1024, roughly 1 GB). The slide vector is the plain
mean over tiles, computed in chunks. Every slide is cached on its own, so a stopped run resumes where it stopped.
"""
import argparse, json, os, sys, time
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import safe_io

DEFAULT_SRC = "/Volumes/madabhushi-ts/emory_datasets/rad_path_data/gu/prostate/cancer/public/chimera/task3"
DEFAULT_OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "chimera_prepared")


def patient_ids(src):
    return sorted(i for i in os.listdir(os.path.join(src, "data")) if os.path.isdir(os.path.join(src, "data", i)))


def quick_tables(src, out, ids):
    rna, clin = {}, {}
    for i in ids:
        d = os.path.join(src, "data", i)
        with open(os.path.join(d, f"{i}_RNA.json")) as f:
            rna[i] = json.load(f)
        with open(os.path.join(d, f"{i}_CD.json")) as f:
            clin[i] = json.load(f)
    rna = pd.DataFrame.from_dict(rna, orient="index")
    clin = pd.DataFrame.from_dict(clin, orient="index")
    qc = pd.read_csv(os.path.join(src, "data", "task3_quality_control.csv")).set_index("chimera_id_t3")
    qc = qc.rename(columns={"tumor_type": "qc_tumor_type", "tumor": "qc_has_tumor", "holes": "qc_holes", "wsi_quality": "qc_wsi_quality"})
    clin = clin.join(qc, how="left")
    for df in (rna, clin):
        df.index.name = "patient"
    safe_io.write_csv(rna, os.path.join(out, "chimera_rna.csv"), index=True)
    safe_io.write_csv(clin, os.path.join(out, "chimera_clinical.csv"), index=True)
    print(f"RNA {rna.shape} (patients x genes), clinical {clin.shape}; cohorts {clin['cohort'].value_counts().to_dict()}")
    print("RNA value range", float(np.nanmin(rna.values)), "to", float(np.nanmax(rna.values)), "| NaNs:", int(rna.isna().sum().sum()))
    return rna, clin


def pool_slide(path, chunk=20000):
    import torch
    try:
        x = torch.load(path, map_location="cpu", mmap=True)      # PyTorch >= 2.1: reads the file in pieces
    except (TypeError, RuntimeError):
        x = torch.load(path, map_location="cpu")                 # older PyTorch: loads the whole slide (about 1-3 GB of memory)
    n, total = x.shape[0], np.zeros(x.shape[1], dtype=np.float64)
    for s in range(0, n, chunk):
        total += x[s:s + chunk].double().sum(0).numpy()
    return total / n, n


def pool_all(feat_dir, out, ids):
    cache = os.path.join(out, "slide_means")
    os.makedirs(cache, exist_ok=True)
    t0 = time.time()
    for k, i in enumerate(ids, 1):
        dst = os.path.join(cache, f"{i}.npy")
        if os.path.exists(dst) and os.path.getsize(dst) > 0:
            continue
        t = time.time()
        vec, n = pool_slide(os.path.join(feat_dir, f"{i}_HE.pt"))
        tmp = dst + ".tmp.npy"
        np.save(tmp, np.append(vec, n))
        os.replace(tmp, dst)
        print(f"[{k}/{len(ids)}] {i}: {n} tiles, {time.time() - t:.0f}s (elapsed {(time.time() - t0) / 60:.1f} min)", flush=True)
    rows = {}
    for i in ids:
        a = np.load(os.path.join(cache, f"{i}.npy"))
        rows[i] = a[:-1]
    slide = pd.DataFrame.from_dict(rows, orient="index")
    slide.index.name = "patient"
    safe_io.write_csv(slide, os.path.join(out, "chimera_uni_mean.csv"), index=True)
    tiles = pd.Series({i: int(np.load(os.path.join(cache, f"{i}.npy"))[-1]) for i in ids}, name="n_tiles")
    safe_io.write_csv(tiles.to_frame(), os.path.join(out, "chimera_tile_counts.csv"), index=True)
    print("slide features", slide.shape, "written; tiles per slide: median", int(tiles.median()), "min", int(tiles.min()), "max", int(tiles.max()))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default=DEFAULT_SRC)
    ap.add_argument("--out", default=DEFAULT_OUT)
    ap.add_argument("--skip-features", action="store_true")
    ap.add_argument("--pool-only", action="store_true", help="only pool slide features (use on Phoenix, where only the feature files were copied)")
    ap.add_argument("--feat-dir", default=None, help="folder with the <id>_HE.pt files (default: <src>/features/features)")
    ap.add_argument("--only", default=None, help="pool just this patient id (timing test)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    feat_dir = a.feat_dir or os.path.join(a.src, "features", "features")
    ids = sorted(f[:-6] for f in os.listdir(feat_dir) if f.endswith("_HE.pt")) if a.pool_only else patient_ids(a.src)
    print(len(ids), "patients in", feat_dir if a.pool_only else a.src)
    if a.only:
        t = time.time()
        vec, n = pool_slide(os.path.join(feat_dir, f"{a.only}_HE.pt"))
        print(a.only, n, "tiles,", f"{time.time() - t:.0f}s", "| vector norm", float(np.linalg.norm(vec)))
        sys.exit()
    if not a.pool_only:
        quick_tables(a.src, a.out, ids)
    if not a.skip_features:
        pool_all(feat_dir, a.out, ids)
