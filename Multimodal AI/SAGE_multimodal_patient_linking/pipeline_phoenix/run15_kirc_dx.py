"""Run 15: TCGA-KIRC frozen vs diagnostic slides (KD1). Rules: kirc_dx_test_plan.md (fixed before any diagnostic slide was downloaded).
Same 250 patients (first 250 of kirc_dx_queue.csv; failed slides dropped, not replaced), folds, seeds and pools for both slide types.

Primary (KD1): frozen minus diagnostic top-5 gain >= 0.03 at pool 20, positive in >= 80% of folds, random AND held-out hospitals, KEEP
backbone, hospital centering, PCA 64, direct. Reported with it: patient / hospital-cluster bootstrap of the paired gain (run 13 code),
shuffled null, UNI and CCA, whole-fold pool, frozen lift on these patients next to the 493-patient value, tile-count-matched version.
Usage: python run15_kirc_dx.py <out dir> [--smoke]
"""
import os
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alignment_utils as A
import crosscohort_utils as CC
import region_match_tcga as RM
import run13_patient_ci as R13
import safe_io
import tuning_utils as TU

K = Path(os.environ.get("SAGE_KIRC", os.path.expanduser("~/scratch/TCGA-KIRC")))
DX = K / "dx" / "features_none"


def pooled(feat_dir, enc, ds):
    """Mean of each slide's tile features (dataset ds) -> DataFrame indexed by patient (12 characters)."""
    rows = {}
    for p in sorted((feat_dir / "features" / enc).glob("*.h5")):
        with h5py.File(p, "r") as f:
            rows[p.stem] = f[ds][:].mean(0)
    df = pd.DataFrame(rows).T
    df.index = [s[:12] for s in df.index]
    return df[~df.index.duplicated()]


def tile_matched(ids, seed, cap=500):
    """Per patient: both slides subsampled to the same number of tiles (min of the two, at most cap), KEEP backbone, mean-pooled."""
    fz_files = {p.stem[:12]: p for p in (K / "features_none" / "features" / "keep").glob("*.h5")}
    dx_files = {p.stem[:12]: p for p in (DX / "features" / "keep").glob("*.h5")}
    rng = np.random.default_rng(seed)
    a, b = [], []
    for pid in ids:
        with h5py.File(fz_files[pid], "r") as f1, h5py.File(dx_files[pid], "r") as f2:
            n = min(len(f1["features_backbone"]), len(f2["features_backbone"]), cap)
            i1 = np.sort(rng.choice(len(f1["features_backbone"]), n, replace=False)); i2 = np.sort(rng.choice(len(f2["features_backbone"]), n, replace=False))
            a.append(f1["features_backbone"][i1].mean(0)); b.append(f2["features_backbone"][i2].mean(0))
    return np.stack(a), np.stack(b)


def fold_rule(ids, sites, xa, xb_f, xb_d, seeds, method="direct"):
    rows = []
    xa_c, f_c, d_c = (TU.site_center(x, sites) for x in (xa, xb_f, xb_d))
    for scheme in ("random", "site"):
        for s in seeds:
            for f, (tr, te) in enumerate(A.make_splits(np.arange(len(ids)), sites, scheme, 5, seed=s)):
                ra = A.Reducer(64, 2000).fit(xa_c[tr])
                for arm, xb in (("frozen", f_c), ("diagnostic", d_c)):
                    rb = A.Reducer(64, None).fit(xb[tr])
                    S = CC.similarity(ra.transform(xa_c[tr]), rb.transform(xb[tr]), ra.transform(xa_c[te]), rb.transform(xb[te]), method, s)
                    for pool in (20, len(te)):
                        r = CC.pooled_top5(S, pool, seed=s)
                        rows.append(dict(scheme=scheme, seed=s, fold=f, arm=arm, method=method, pool="20" if pool == 20 else "fold", top5=r["top5"], lift=r["lift"]))
    return pd.DataFrame(rows)


def verdict(T):
    g = T[T.pool == "20"].pivot_table(index=["scheme", "seed", "fold", "method"], columns="arm", values="top5")
    d = (g.frozen - g.diagnostic).rename("gain").reset_index()
    v = d.groupby(["scheme", "method"]).gain.agg(mean="mean", share_pos=lambda x: (x > 0).mean(), share_over_003=lambda x: (x >= 0.03).mean(), n="size").reset_index()
    v["passes"] = (v["mean"] >= 0.03) & (v.share_pos >= 0.8)
    return v


def main():
    out, smoke = Path(sys.argv[1]), "--smoke" in sys.argv
    out.mkdir(parents=True, exist_ok=True)
    seeds = (0,) if smoke else range(5)
    q = pd.read_csv(K / "dx" / "kirc_dx_queue.csv")
    planned = q[q.has_dx].head(250).patient.tolist()
    gene = pd.read_csv(K / "matrices" / "gene.csv", index_col=0)
    fz = pooled(K / "features_none", "keep", "features_backbone")      # both slide types pooled the same way
    dx = pooled(DX, "keep", "features_backbone")
    ids = [p for p in planned if p in gene.index and p in fz.index and p in dx.index]
    dropped = sorted(set(planned) - set(ids))
    print(f"KD1: {len(ids)} of {len(planned)} planned patients with RNA, frozen and diagnostic features; dropped (not replaced): {len(dropped)} {dropped[:10]}", flush=True)
    safe_io.write_csv(pd.DataFrame(dict(patient=dropped)), out / "dropped_patients.csv")
    sites = np.array([p[5:7] for p in ids])
    tiles = pd.DataFrame({"frozen": {p.stem[:12]: len(h5py.File(p, "r")["coords"]) for p in (K / "features_none" / "features" / "keep").glob("*.h5") if p.stem[:12] in ids},
                          "diagnostic": {p.stem[:12]: len(h5py.File(p, "r")["coords"]) for p in (DX / "features" / "keep").glob("*.h5") if p.stem[:12] in ids}})
    print("tiles per slide (median, 5th pct): frozen", tiles.frozen.median(), tiles.frozen.quantile(.05), "| diagnostic", tiles.diagnostic.median(), tiles.diagnostic.quantile(.05), flush=True)
    safe_io.write_csv(tiles.reset_index().rename(columns={"index": "patient"}), out / "tiles.csv")
    xa = gene.loc[ids].to_numpy(np.float64)
    xf, xd = fz.loc[ids].to_numpy(np.float64), dx.loc[ids].to_numpy(np.float64)
    T = pd.concat([fold_rule(ids, sites, xa, xf, xd, seeds, m) for m in ("direct", "cca")], ignore_index=True)
    fu = pooled(K / "features_none", "uni", "features").loc[ids].to_numpy(np.float64)
    du = pooled(DX, "uni", "features").loc[ids].to_numpy(np.float64)
    T = pd.concat([T, fold_rule(ids, sites, xa, fu, du, seeds).assign(method="direct_uni")], ignore_index=True)
    safe_io.write_csv(T, out / "folds.csv")
    V = verdict(T)
    safe_io.write_csv(V, out / "KD1_verdict.csv")
    print(T.groupby(["method", "scheme", "pool", "arm"]).lift.mean().unstack("arm").round(2).to_string())
    print(V.round(3).to_string(index=False))
    kd1 = V[V.method == "direct"].set_index("scheme").passes
    print("KD1 PASS (KEEP, direct, random AND held-out hospitals):", bool(kd1.get("random", False) and kd1.get("site", False)), flush=True)
    # patient-level intervals with shuffled null (run 13 machinery, same pools for both arms)
    P = R13.run_pairs("kd1", ids, sites, xa, {"frozen": (xf, False), "diagnostic": (xd, False), "frozen_shuffled": (xf, True)},
                      ("random", "site"), seeds, 5, out)
    R13.summarise(P, [("frozen", "diagnostic"), ("frozen", "frozen_shuffled")], out, "kd1")
    # tile-count matched (secondary)
    tm = []
    for s in ((0,) if smoke else range(5)):
        a, b = tile_matched(ids, 700 + s)
        t = fold_rule(ids, sites, xa, a, b, (s,))
        tm.append(t.assign(match_seed=s))
    TM = pd.concat(tm, ignore_index=True)
    safe_io.write_csv(TM, out / "tile_matched_folds.csv")
    print("tile-count matched:\n", verdict(TM).round(3).to_string(index=False))
    print("RUN 15 COMPLETE" + (" (SMOKE)" if smoke else ""))


if __name__ == "__main__":
    main()
