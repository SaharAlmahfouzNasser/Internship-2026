"""Run 4c (added Nov 25 AFTER seeing 4a; exploratory). 4a's raw control is whitened, so its 'first 10 components' carry no variance ordering
and the control is too weak. Here raw features keep their PCA scale (whiten=False): per modality standardize -> PCA 64 (gene: top 2,000),
each block scaled to unit total variance, concatenated, PCA 64. Same patients, folds, Cox test and rule as 4a.

Usage: python run4c_raw_unwhitened.py <out dir>
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chimera_utils as CH
import comm_run as CR
import safe_io
import survival_crosscohort as SV


def block(x, top=None):
    if top and x.shape[1] > top:
        x = x[:, np.argsort(-x.var(axis=0))[:top]]
    z = PCA(64, random_state=0).fit_transform(StandardScaler().fit_transform(x))
    return z / np.sqrt(z.var(axis=0).sum())


def main():
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    clin, G, D, F = CR.tcga_data()
    g, d, f = block(G, 2000), block(D), block(F)
    cat = lambda *b: PCA(64, random_state=0).fit_transform(np.hstack(b))
    E = {"aligned_DX": SV.aligned_mean(G, D), "aligned_frozen": SV.aligned_mean(G, F), "raw_gene": g, "raw_gene_DX": cat(g, d),
         "raw_gene_frozen": cat(g, f), "raw_frozen": f, "gene_all_unreduced_3b": G, "random": np.random.default_rng(0).normal(size=(len(G), 64))}
    parts = []
    for k in (10, 64):
        for n, e in E.items():
            b = CH.cox_benchmark(clin, np.asarray(e, float), "time", "event", k_pcs=k, penalizer=1.0, n_splits=5, n_rep=5)
            parts.append(b.assign(k=k, embedding=n, gain=b.clinical_plus_embedding - b.clinical))
        safe_io.write_csv(pd.concat(parts), out / "raw_unwhitened_folds.csv")
    res, rows = pd.concat(parts), []
    for k, r in res.groupby("k"):
        t = r.set_index(["rep", "fold", "embedding"]).gain.unstack()
        for x, y in (("aligned_DX", "raw_gene_DX"), ("aligned_frozen", "raw_gene_frozen"), ("aligned_frozen", "raw_gene"),
                     ("aligned_frozen", "gene_all_unreduced_3b"), ("raw_gene_frozen", "raw_gene")):
            v = t[x] - t[y]
            rows.append(dict(k=k, contrast=f"{x} minus {y}", mean=v.mean(), share=(v > 0).mean(), passes=bool(v.mean() >= 0.02 and (v > 0).mean() >= 0.8)))
        for x in E:
            if x != "random":
                v = t[x] - t["random"]
                rows.append(dict(k=k, contrast=f"{x} minus random", mean=v.mean(), share=(v > 0).mean(), passes=bool(v.mean() >= 0.02 and (v > 0).mean() >= 0.8)))
    s = pd.DataFrame(rows)
    safe_io.write_csv(s, out / "raw_unwhitened_summary.csv")
    print(res.groupby(["k", "embedding"])[["clinical", "clinical_plus_embedding"]].mean().round(3).to_string())
    print(s.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
