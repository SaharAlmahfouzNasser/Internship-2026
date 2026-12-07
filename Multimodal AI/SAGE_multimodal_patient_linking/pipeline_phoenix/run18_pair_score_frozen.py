"""Run 18 (Nov 27): can a pair-consistency score tell a patient's ADJACENT slide (frozen, cut next to the sequenced piece) from their
OTHER-BLOCK slide (diagnostic)? TCGA-BLCA, same patients, both slide types. Plan and rule: run17_crosscohort_plan.md (run 18 section).

One gene<->slide aligner per fold, trained on the training patients' gene-frozen AND gene-diagnostic pairs (each slide type hospital-
centered on its own). For each test patient: z(type) = similarity(own RNA, own slide of that type) z-scored against the similarities of
the same RNA to the OTHER test patients' slides of the SAME type (removes any overall frozen/diagnostic shift). Primary: share of patients
with z(frozen) > z(diagnostic), averaged over seeds (= the AUC of a paired comparison). Rule: >= 0.62 and patient-bootstrap lower bound
> 0.55. Reported: random and held-out hospitals; KEEP backbone (primary) and UNI; mean z per type.
Usage: python run18_pair_score_frozen.py <out dir> [--kirc] [--smoke]
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alignment_utils as A
import region_match_tcga as RM
import safe_io
import survival_crosscohort as SV
import tcga_preproc_check as TP
import tuning_utils as TU


def zscore_own(S):
    """S[i, j] = sim(RNA i, slide j). For each i: (S[i, i] - mean_j!=i S[i, j]) / sd_j!=i."""
    n = len(S)
    off = ~np.eye(n, dtype=bool)
    o = S[off].reshape(n, n - 1)
    return (np.diag(S) - o.mean(1)) / np.clip(o.std(1), 1e-8, None)


def main():
    out, smoke = Path(sys.argv[1]), "--smoke" in sys.argv
    out.mkdir(parents=True, exist_ok=True)
    seeds = (0,) if smoke else range(5)
    rows = []
    kirc = "--kirc" in sys.argv
    for enc in ("keep_backbone", "uni"):
        if kirc:   # TCGA-KIRC: the 249 patients of run 15, both slide types pooled the same way
            import run15_kirc_dx as R15
            ds = ("keep", "features_backbone") if enc == "keep_backbone" else ("uni", "features")
            gene = pd.read_csv(R15.K / "matrices" / "gene.csv", index_col=0)
            fz, dx = R15.pooled(R15.K / "features_none", *ds), R15.pooled(R15.DX, *ds)
        else:
            gene, dx = TP.load_gene(True), TP.load_slide(enc)
            fz = RM.frozen_table(SV.FROZEN, enc)[0]
        ids = sorted(set(gene.index) & set(dx.index) & set(fz.index))
        sites = np.array([p[5:7] for p in ids])
        G = TU.site_center(gene.loc[ids].to_numpy(np.float64), sites)
        F = TU.site_center(fz.loc[ids].to_numpy(np.float64), sites)
        D = TU.site_center(dx.loc[ids].to_numpy(np.float64), sites)
        print(f"{enc}: {len(ids)} patients", flush=True)
        for scheme in ("random", "site"):
            for s in seeds:
                for f, (tr, te) in enumerate(A.make_splits(np.arange(len(ids)), sites, scheme, 5, seed=s)):
                    rg = A.Reducer(64, 2000).fit(G[tr])
                    rs = A.Reducer(64, None).fit(np.vstack([F[tr], D[tr]]))
                    gt = rg.transform(G[tr])
                    hg, hs = A.train_direct(np.vstack([gt, gt]), rs.transform(np.vstack([F[tr], D[tr]])), dim=64, seed=s)
                    Zg = A.embed(hg, rg.transform(G[te]))
                    zf = zscore_own(Zg @ A.embed(hs, rs.transform(F[te])).T)
                    zd = zscore_own(Zg @ A.embed(hs, rs.transform(D[te])).T)
                    rows.append(pd.DataFrame(dict(encoder=enc, scheme=scheme, seed=s, fold=f, patient=np.array(ids)[te], z_frozen=zf, z_dx=zd)))
            safe_io.write_csv(pd.concat(rows, ignore_index=True), out / "pair_scores.csv")
    T = pd.concat(rows, ignore_index=True)
    res = []
    rng = np.random.default_rng(0)
    for (enc, scheme), g in T.groupby(["encoder", "scheme"]):
        p = g.groupby("patient").apply(lambda x: (x.z_frozen > x.z_dx).mean())
        bs = [p.sample(len(p), replace=True, random_state=int(rng.integers(1 << 31))).mean() for _ in range(2000)]
        lo, hi = np.percentile(bs, [2.5, 97.5])
        res.append(dict(encoder=enc, scheme=scheme, n=len(p), auc=p.mean(), lo=lo, hi=hi, z_frozen=g.z_frozen.mean(), z_dx=g.z_dx.mean(),
                        passes=bool(p.mean() >= 0.62 and lo > 0.55)))
    R = pd.DataFrame(res)
    safe_io.write_csv(R, out / "run18_summary.csv")
    print(R.round(3).to_string(index=False))
    print("RUN 18 COMPLETE" + (" (SMOKE)" if smoke else ""))


if __name__ == "__main__":
    main()
