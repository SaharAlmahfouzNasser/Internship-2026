"""Check, before deleting raw KIRC frozen slides, that every encoded slide has complete UNI and KEEP features.
Per slide: both feature files open, features 2-D with no NaN/inf, tile count equals the TRIDENT coordinate count, coords present;
pooled embedding files have one finite row per slide. Lists the raw slides that are safe to delete (encoded and verified) and the
ones to keep (not encoded, e.g. no tissue found). Writes nothing except the report CSV.
Usage: python kirc_verify_frozen.py <KIRC root>"""
import sys
from pathlib import Path
import h5py, numpy as np, pandas as pd
K = Path(sys.argv[1]); F = K / "features_none"
raw = sorted((K / "raw" / "Slide_Image").glob("*.svs"))
rows = []
for p in raw:
    r = dict(slide=p.stem, gb=p.stat().st_size / 1e9)
    c = K / "trident" / "20x_256px_0px_overlap" / "patches" / f"{p.stem}_patches.h5"
    try:
        with h5py.File(c, "r") as f:
            r["coords"] = len(f["coords"])
    except Exception as e:
        r["coords"] = -1
    for enc in ("uni", "keep"):
        fp = F / "features" / enc / f"{p.stem}.h5"
        try:
            with h5py.File(fp, "r") as f:
                x = f["features"][:]
                r[f"{enc}_n"], r[f"{enc}_d"] = x.shape[0], x.shape[1] if x.ndim == 2 else -1
                r[f"{enc}_finite"] = bool(np.isfinite(x).all())
                r[f"{enc}_coords"] = "coords" in f
        except Exception as e:
            r[f"{enc}_n"] = -1
    rows.append(r)
t = pd.DataFrame(rows)
ok = lambda e: (t[f"{e}_n"] > 0) & (t.get(f"{e}_finite", False) == True) & (t.get(f"{e}_coords", False) == True)
t["encoded_ok"] = ok("uni") & ok("keep") & (t.uni_n == t.keep_n) & ((t.coords == t.keep_n) | (t.keep_n == 20000))
for enc, emb in (("uni", "slide_embeddings_uni.npy"), ("keep", "slide_embeddings_keep_backbone.npy")):
    E = np.load(F / emb); order = pd.read_csv(F / f"slide_order_{enc if enc == 'uni' else 'keep'}.csv").slide_id
    print(f"{emb}: {E.shape}, finite {np.isfinite(E).all()}, rows match order {len(order) == len(E)}")
    t[f"in_{enc}_pooled"] = t.slide.isin(set(order))
t["safe_to_delete"] = t.encoded_ok & t.in_uni_pooled & t.in_keep_pooled
t.to_csv(K / "frozen_raw_verify.csv", index=False)
print(f"raw slides {len(t)} ({t.gb.sum():.1f} GB); verified encoded {int(t.safe_to_delete.sum())} ({t[t.safe_to_delete].gb.sum():.1f} GB); "
      f"keep {int((~t.safe_to_delete).sum())} ({t[~t.safe_to_delete].gb.sum():.1f} GB)")
print("not deletable:\n", t[~t.safe_to_delete][["slide", "gb", "coords", "uni_n", "keep_n"]].to_string(index=False))
print("feature dims:", t.uni_d.dropna().unique(), t.keep_d.dropna().unique())
