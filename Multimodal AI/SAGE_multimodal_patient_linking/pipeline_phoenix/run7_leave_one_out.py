"""Run 7 (Nov 25): leave-one-out retrieval across modalities (asked Nov 19): given ONE modality of a held-out patient, can it retrieve ALL
of that patient's other modalities, and is this consistent whichever modality is the query? Uses the embeddings saved by run 1 (gene-hub
shared space, five modalities, slide = diagnostic or frozen; no retraining). Held-out patients with all five modalities.

Per query modality q, pool of 20 patients (100 draws; chance 0.25 per target) and the whole test fold:
  mean_lift   mean top-5 lift over the four targets
  worst_lift  lift of the weakest target
  all_hit     share of patients whose own vector is in the top 5 for ALL four targets at once (no simple chance level: the shuffled
              control, trained on broken pairs, gives it)
  fused_out   one modality -> the mean vector of the other four;   fused_in   the mean of the other four -> this modality

Rules, fixed before running. The pair lifts of run 1 are already known, so 'works' is partly known in advance (descriptive):
  works       every query modality has worst_lift >= 2 (half of the maximum), in >= 80% of folds, random and held-out hospitals, frozen
  consistent  the lowest mean_lift over query modalities is >= 80% of the highest (means over folds), both schemes, frozen
  frozen      all_hit averaged over queries is >= 0.03 higher with frozen than diagnostic slides, in >= 80% of folds, both schemes

Usage: python run7_leave_one_out.py <run1 embeddings.pkl> <out dir>
"""
import os
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import safe_io

MODS = ["gene", "slide", "meth", "mirna", "rppa"]


def unit(x):
    return x / np.clip(np.linalg.norm(x, axis=1, keepdims=True), 1e-8, None)


def hits(S, k=5):
    return (S > np.diag(S)[:, None]).sum(1) < k


def score(Z, q, idx):
    tg = [m for m in MODS if m != q]
    H = np.stack([hits(Z[q][idx] @ Z[m][idx].T) for m in tg])
    rest = unit(sum(Z[m] for m in tg))[idx]
    return dict(**{f"to_{m}": H[i].mean() for i, m in enumerate(tg)}, all_hit=H.all(0).mean(),
                fused_out=hits(Z[q][idx] @ rest.T).mean(), fused_in=hits(rest @ Z[q][idx].T).mean())


def main():
    C, out = pickle.load(open(sys.argv[1], "rb")), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for (arm, scheme, seed, fold, ts, sh), rec in C.items():
        if ts:
            continue
        common = rec["ite"][MODS[0]]
        for m in MODS[1:]:
            common = np.intersect1d(common, rec["ite"][m])
        Z = {}
        for m in MODS:
            row = {p: i for i, p in enumerate(rec["ite"][m])}
            Z[m] = unit(rec["Zte"][m][[row[p] for p in common]].astype(float))
        n = len(common)
        rng = np.random.default_rng(0)
        draws = [rng.choice(n, 20, replace=False) for _ in range(100)] if n > 20 else [np.arange(n)]
        for q in MODS:
            for pool, sets in (("20", draws), ("fold", [np.arange(n)])):
                r = pd.DataFrame([score(Z, q, i) for i in sets]).mean()
                ch = 5 / len(sets[0])
                to = r[[c for c in r.index if c.startswith("to_")]] / ch
                rows.append(dict(arm=arm, scheme=scheme, seed=seed, fold=fold, method="shuffled" if sh else "star", query=q, pool=pool, n=n, mean_lift=to.mean(),
                                 worst_lift=to.min(), worst_target=to.idxmin()[3:], all_hit=r.all_hit, fused_out_lift=r.fused_out / ch,
                                 fused_in_lift=r.fused_in / ch, **{f"lift_{k}": v for k, v in to.items()}))
    d = pd.DataFrame(rows)
    safe_io.write_csv(d, out / "leave_one_out_folds.csv")
    cols = ["mean_lift", "worst_lift", "all_hit", "fused_out_lift", "fused_in_lift"]
    s = d.groupby(["pool", "method", "scheme", "arm", "query"])[cols].mean()
    safe_io.write_csv(s.reset_index(), out / "leave_one_out_summary.csv")
    print("patients per fold:", d.groupby("scheme").n.mean().round(1).to_dict(), "smallest", d.n.min())
    print(s.round(2).to_string())
    f = d[(d.pool == "20") & (d.method == "star")]
    fz = f[f.arm == "slide_frozen"]
    w = fz.assign(ok=fz.worst_lift >= 2).groupby(["scheme", "query"]).ok.mean()
    print("\nshare of folds with worst_lift >= 2:\n", w.round(2).to_string(), "\nWORKS:", bool((w >= 0.8).all()))
    r = fz.groupby(["scheme", "query"]).mean_lift.mean().groupby("scheme").agg(lambda x: x.min() / x.max())
    print("lowest / highest mean lift:", r.round(3).to_dict(), "CONSISTENT:", bool((r >= 0.8).all()))
    g = f.groupby(["arm", "scheme", "seed", "fold"]).all_hit.mean().unstack("arm")
    g = (g.slide_frozen - g.slide_DX).groupby("scheme").agg(mean="mean", share=lambda x: (x > 0).mean())
    print("all_hit frozen minus DX:\n", g.round(3).to_string(), "\nFROZEN:", bool(((g["mean"] >= 0.03) & (g.share >= 0.8)).all()))
    print("RUN 7 COMPLETE")


if __name__ == "__main__":
    main()
