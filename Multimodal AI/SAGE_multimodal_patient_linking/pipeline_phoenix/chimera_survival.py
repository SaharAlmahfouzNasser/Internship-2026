"""Prognostic signal in CHIMERA task 3 (bladder, NMIBC; progression-free survival), with the same test as Result 5
(survival_crosscohort.run: clinical vs clinical + 10 PCs of an embedding, 5 folds x 5 repeats, random-embedding control).

It also asks the region-match question the way TCGA frozen vs diagnostic did: is an alignment built from the slide tiles INSIDE the
RNA region more prognostic than one built from all tissue tiles?
  Embeddings: gene expression; slide (UNI, mean of tissue tiles); slide (UNI, mean of RNA-region tiles); aligned gene<->tissue slide;
  aligned gene<->RNA-region slide (mean of the two 64-d direct-contrastive embeddings, fitted on all patients without outcomes).
  Slide vectors from chimera_mask_pool.py; CHIMERA ships UNI tile features only, so UNI (not KEEP) is used.
Clinical covariates as in notebook 15 (one-hot clinical columns), EXCEPT the BRS subtype: it is derived from RNA and would leak gene
information into the clinical baseline. Event: progression; time: Time_to_prog_or_FUend (months).

Rules, fixed before running: an embedding adds signal if it beats the random control by >= 0.02 C-index in >= 80% of folds (Result 5);
RNA-region vs tissue: the paired difference of their gains is reported, no pass rule (as for frozen vs diagnostic). Skipped if fewer than
20 progression events.

Usage: python chimera_survival.py <chimera_prepared dir> <mask_pool dir> <out dir>
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import safe_io
import survival_crosscohort as SV

T, E = "Time_to_prog_or_FUend", "progression"


def main():
    prep, pool, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    gene = pd.read_csv(prep / "chimera_rna.csv", index_col=0)
    raw = pd.read_csv(prep / "chimera_clinical.csv", index_col=0)
    tissue = pd.read_csv(pool / "chimera_uni_tissue.csv", index_col=0)
    region = pd.read_csv(pool / "chimera_uni_mask.csv", index_col=0)
    ids = sorted(set(gene.index) & set(raw.dropna(subset=[T, E]).index) & set(tissue.index) & set(region.index))
    ids = [p for p in ids if raw.loc[p, T] > 0]
    raw = raw.loc[ids]
    cov = raw.drop(columns=[c for c in raw.columns if c.startswith("qc_") or c in ("cohort", "BRS", E, T)])
    cov = pd.get_dummies(cov, drop_first=True, dtype=float)
    cov = cov.loc[:, cov.nunique() > 1]
    cov = cov.fillna(cov.median())
    clin = cov.join(raw[[T, E]].astype(float))
    n_ev = int(clin[E].sum())
    print(f"CHIMERA: {len(ids)} patients, {n_ev} progression events; covariates {list(cov.columns)}", flush=True)
    if n_ev < 20:
        print("fewer than 20 events: survival comparison skipped")
        return
    G = gene.loc[ids].to_numpy(np.float64)
    S_t, S_r = tissue.loc[ids].to_numpy(np.float64), region.loc[ids].to_numpy(np.float64)
    embs = {"gene": G, "slide_tissue": S_t, "slide_rna_region": S_r,
            "aligned_gene_tissue": SV.aligned_mean(G, S_t), "aligned_gene_rna_region": SV.aligned_mean(G, S_r)}
    res = SV.run(clin, embs, "CHIMERA", T, E)
    safe_io.write_csv(res, out / "chimera_survival_folds.csv", index=False)
    g = res.set_index(["rep", "fold", "embedding"]).gain.unstack()
    rows = []
    for e in g.columns:
        if e == "random_control":
            continue
        v = g[e] - g["random_control"]
        rows.append(dict(embedding=e, clinical=round(res.clinical.mean(), 3),
                         plus_embedding=round(res[res.embedding == e].clinical_plus_embedding.mean(), 3),
                         gain_vs_random=round(v.mean(), 3), share_vs_random=round((v > 0).mean(), 2),
                         passes=bool(v.mean() >= 0.02 and (v > 0).mean() >= 0.8)))
    summ = pd.DataFrame(rows)
    safe_io.write_csv(summ, out / "chimera_survival_summary.csv", index=False)
    print(summ.to_string(index=False))
    for a, b in (("slide_rna_region", "slide_tissue"), ("aligned_gene_rna_region", "aligned_gene_tissue")):
        d = (g[a] - g[b]).dropna()
        print(f"{a} minus {b}: C-index gain difference {d.mean():+.3f} (positive in {(d > 0).mean():.0%} of folds)")


if __name__ == "__main__":
    main()
