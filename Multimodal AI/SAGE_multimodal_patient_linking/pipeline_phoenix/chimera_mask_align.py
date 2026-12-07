"""CHIMERA task 3, region-match test: does gene <-> slide alignment improve when the slide vector is pooled over the RNA region?

Within-CHIMERA cross-validation (a new question; the reserved half was spent only on the earlier TCGA -> CHIMERA transfer claim, which
this does not revisit). Patients: task-3 patients with an RNA mask and every slide arm. Same split, same seeds for every arm.
Recipe: cohort A/B centering (as in notebook 15), top 2,000 variance genes, PCA 64 (32 as sensitivity), direct contrastive and CCA,
shuffled control; top-5 lift in pools of 20 (common pool for all cohorts) and the whole test fold.
Arms (from chimera_mask_pool.py): whole, tissue, mask, outside, random (size-matched tissue tiles).

Rule, fixed before running: the RNA region helps if `mask` beats BOTH `tissue` and `random` by a mean top-5 gain >= 0.03, positive in
>= 80% of folds (direct, pool 20). mask vs whole alone is not enough: whole includes background tiles.

Usage: python chimera_mask_align.py <mask_pool dir> <chimera_prepared dir> <out dir>
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import crosscohort_utils as CC
import safe_io

ARMS = ("whole", "tissue", "mask", "outside", "random")


def main():
    pool_dir, prep, out = sys.argv[1:4]
    os.makedirs(out, exist_ok=True)
    rna = pd.read_csv(os.path.join(prep, "chimera_rna.csv"), index_col=0)
    clin = pd.read_csv(os.path.join(prep, "chimera_clinical.csv"), index_col=0)
    arms = {a: pd.read_csv(os.path.join(pool_dir, f"chimera_uni_{a}.csv"), index_col=0) for a in ARMS}
    ids = sorted(set(rna.index).intersection(*[set(d.index) for d in arms.values()]))
    cohort = clin.loc[ids, "cohort"].to_numpy()
    print(f"{len(ids)} patients with RNA and all five slide arms (cohort A {int((cohort == 'A').sum())}, B {int((cohort == 'B').sum())})", flush=True)
    G = rna.loc[ids].to_numpy()
    parts = []
    for n_pca in (64, 32):
        for arm in ARMS:
            parts.append(CC.run_pair_cv(G, arms[arm].loc[ids].to_numpy(), center_groups=cohort, scheme="random", seeds=(0, 1, 2, 3, 4),
                                        n_pca=n_pca, top_a=2000, pools=(20, None), meta=dict(arm=arm, n_pca=n_pca, n_patients=len(ids))))
            print(f"  PCA {n_pca}, {arm}: done", flush=True)
            res = pd.concat(parts, ignore_index=True)
            safe_io.write_csv(res, os.path.join(out, "mask_align_folds.csv"), index=False)
    res["pool"] = res["pool"].where(res["pool"] == 20, "fold")
    summ = res.groupby(["n_pca", "arm", "method", "pool"])[["top5", "chance", "lift"]].mean().round(3).reset_index()
    safe_io.write_csv(summ, os.path.join(out, "mask_align_summary.csv"), index=False)
    gains = pd.concat([CC.paired_gain(res[res.n_pca == p].assign(n_pca=p), "arm", "mask", v).assign(n_pca=p)
                       for p in (64, 32) for v in ("whole", "tissue", "outside", "random")], ignore_index=True)
    ver = pd.concat([CC.verdict(gains[gains.n_pca == p]).assign(n_pca=p) for p in (64, 32)], ignore_index=True)
    safe_io.write_csv(ver, os.path.join(out, "mask_align_verdict.csv"), index=False)
    print(summ[summ.pool == 20].to_string(index=False))
    print(ver[(ver.method == "direct") & (ver.pool == 20)].to_string(index=False))
    main_rows = ver[(ver.n_pca == 64) & (ver.method == "direct") & (ver.pool == 20) & ver.versus.isin(["tissue", "random"])]
    print("RNA REGION HELPS (mask beats tissue and random, direct, PCA 64, pool 20):", bool(main_rows.passes.all() and len(main_rows) == 2))


if __name__ == "__main__":
    main()
