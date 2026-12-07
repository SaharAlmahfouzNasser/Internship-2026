"""Run 16: GTEx lung, gene <-> H&E slide from the same tissue sample (non-cancer, non-TCGA). Rules: gtex_lung_plan.md (G1, fixed before
any GTEx slide was downloaded).

G1: gene<->slide top-5 at pool 20 beats shuffled pairs by >= 0.03, positive in >= 80% of folds, random splits AND whole collection centres
held out (B1 vs C1; the 2 donors from centre D1 are left out of this run). KEEP backbone, centre centering, log(TPM+1), top 2,000 genes,
PCA 64, direct, 5 folds x 5 seeds. Reported: lift (pool 20 and whole fold), UNI, patient bootstrap (run 13 code), RNA variance, and the
same with autolysis score and ischemic time regressed out of both inputs inside training folds.
Usage: python run16_gtex.py <out dir> [--smoke]
"""
import gzip
import os
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alignment_utils as A
import crosscohort_utils as CC
import run13_patient_ci as R13
import safe_io
import tuning_utils as TU

G = Path(os.environ.get("SAGE_GTEX", os.path.expanduser("~/scratch/GTEx")))


def slides(enc, ds):
    m = pd.concat([pd.read_csv(p) for p in sorted(G.glob("slide_map_batch*.csv"))], ignore_index=True)
    rows = {}
    for r in m.itertuples():
        p = G / "features_none" / "features" / enc / f"{r.slide_id}.h5"
        if p.exists():
            with h5py.File(p, "r") as f:
                rows[r.PatientID] = f[ds][:].mean(0)
    return pd.DataFrame(rows).T, m.drop_duplicates("PatientID").set_index("PatientID")


def rna(samples):
    with gzip.open(G / "raw" / "gene_tpm_v10_lung.gct.gz", "rt") as f:
        f.readline(); f.readline()
        X = pd.read_csv(f, sep="\t", index_col=0)
    X = X.drop(columns=[c for c in X.columns if not c.startswith("GTEX-")])
    return np.log1p(X[samples].T.astype(float))


def fold_rule(ids, groups, xa, xb, seeds, n_splits_site, method="direct", adjust=None):
    rows = []
    xa_c, xb_c = TU.site_center(xa, groups), TU.site_center(xb, groups)
    for scheme in ("random", "site"):
        for s in seeds:
            k = n_splits_site if scheme == "site" else 5
            for f, (tr, te) in enumerate(A.make_splits(np.arange(len(ids)), groups, scheme, k, seed=s)):
                a, b = xa_c, xb_c
                if adjust is not None:
                    a, b = R13.resid(a, adjust, tr), R13.resid(b, adjust, tr)
                ra, rb = A.Reducer(64, 2000).fit(a[tr]), A.Reducer(64, None).fit(b[tr])
                for arm in ("real", "shuffled"):
                    S = CC.similarity(ra.transform(a[tr]), rb.transform(b[tr]), ra.transform(a[te]), rb.transform(b[te]),
                                      method if arm == "real" else "shuffled", s)
                    for pool in (20, len(te)):
                        r = CC.pooled_top5(S, pool, seed=s)
                        rows.append(dict(scheme=scheme, seed=s, fold=f, arm=arm, pool="20" if pool == 20 else "fold", n_test=len(te), top5=r["top5"], lift=r["lift"]))
    return pd.DataFrame(rows)


def verdict(T):
    g = T[T.pool == "20"].pivot_table(index=["scheme", "seed", "fold"], columns="arm", values="top5")
    d = (g.real - g.shuffled).rename("gain").reset_index()
    v = d.groupby("scheme").gain.agg(mean="mean", share_pos=lambda x: (x > 0).mean(), n="size").reset_index()
    v["passes"] = (v["mean"] >= 0.03) & (v.share_pos >= 0.8)
    return v


def main():
    out, smoke = Path(sys.argv[1]), "--smoke" in sys.argv
    out.mkdir(parents=True, exist_ok=True)
    seeds = (0,) if smoke else range(5)
    S, meta = slides("keep", "features_backbone")
    att = pd.read_csv(G / "raw" / "GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt", sep="\t", low_memory=False).set_index("SAMPID")
    meta = meta.loc[S.index]
    meta["center"] = meta.rna_sample.map(att.SMCENTER)
    keep = meta.index[meta.center.isin(["B1", "C1"])]
    ids = list(keep)
    X = rna(meta.loc[ids, "rna_sample"].tolist())
    X.index = ids
    groups = meta.loc[ids, "center"].to_numpy()
    print(f"G1: {len(ids)} donors with slide features and same-sample RNA (centres {pd.Series(groups).value_counts().to_dict()}); "
          f"genes {X.shape[1]}; mean per-gene variance (log TPM, top 2,000) {np.sort(X.var().to_numpy())[-2000:].mean():.3f}", flush=True)
    xa, xb = X.to_numpy(np.float64), S.loc[ids].to_numpy(np.float64)
    T = fold_rule(ids, groups, xa, xb, seeds, 2)
    U, _ = slides("uni", "features")
    TU_ = fold_rule(ids, groups, xa, U.loc[ids].to_numpy(np.float64), seeds, 2)
    cov = np.column_stack([meta.loc[ids, "rna_sample"].map(att.SMATSSCR).fillna(meta.loc[ids, "rna_sample"].map(att.SMATSSCR).median()).to_numpy(float),
                           meta.loc[ids, "rna_sample"].map(att.SMTSISCH).fillna(meta.loc[ids, "rna_sample"].map(att.SMTSISCH).median()).to_numpy(float)])
    TA = fold_rule(ids, groups, xa, xb, seeds, 2, adjust=cov)
    for name, t in (("keep", T), ("uni", TU_), ("keep_adjusted", TA)):
        safe_io.write_csv(t, out / f"G1_{name}_folds.csv")
        print(f"== {name}\n", t.groupby(["scheme", "pool", "arm"]).lift.mean().unstack("arm").round(2).to_string(), "\n", verdict(t).round(3).to_string(index=False), flush=True)
    v = verdict(T).set_index("scheme").passes
    print("G1 PASS (KEEP, random AND centres held out):", bool(v.get("random", False) and v.get("site", False)), flush=True)
    P = R13.run_pairs("g1", ids, groups, xa, {"real": (xb, False), "shuffled": (xb, True)}, ("random", "site"), seeds, 5, out)
    R13.summarise(P, [("real", "shuffled")], out, "g1", per_site=True)
    print("RUN 16 COMPLETE" + (" (SMOKE)" if smoke else ""))


if __name__ == "__main__":
    main()
