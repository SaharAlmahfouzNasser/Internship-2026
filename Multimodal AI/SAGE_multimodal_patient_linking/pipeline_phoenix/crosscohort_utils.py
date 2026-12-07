"""Shared evaluation for the cross-cohort / region-match plan (a collaborator's point 1, agreed Nov 18).

One function runs a pair of modalities through the agreed recipe on cross-validation folds and scores retrieval in random candidate
pools of a fixed size, so cohorts of different sizes are comparable:
  per fold: optional group centering (hospital, or cohort A/B; unsupervised, label only) -> Reducer fitted on the training patients
  (optional top-variance filter, standardize, whitened PCA) -> direct contrastive heads (alignment_utils.train_direct) and CCA,
  plus a shuffled-pairing control -> top-5 retrieval in pools of `pool` test patients (100 random draws), lift = top-5 / (5 / pool).
Reuses alignment_utils and tuning_utils (same heads, loss, CCA, reducer and site centering as notebooks 02 to 15).
"""
import numpy as np
import pandas as pd

import alignment_utils as A
import tuning_utils as TU

CFG = dict(dim=64, epochs=300, lr=1e-3, wd=1e-2, dropout=0.2, cca_comp=16)


def pooled_top5(S, pool, n_draws=100, seed=0, k=5):
    """Mean top-k retrieval (both directions) over random pools of `pool` test patients; all patients if the fold is smaller."""
    n = len(S)
    if n <= pool:
        r = A.retrieval_metrics(S)
        return dict(pool=n, top5=r["top5"], chance=k / n, lift=r["top5"] / (k / n))
    rng = np.random.default_rng(seed)
    t = [A.retrieval_metrics(S[np.ix_(i, i)])["top5"] for i in (rng.choice(n, pool, replace=False) for _ in range(n_draws))]
    return dict(pool=pool, top5=float(np.mean(t)), chance=k / pool, lift=float(np.mean(t)) / (k / pool))


def similarity(a_tr, b_tr, a_te, b_te, method, seed, cfg=CFG):
    if method == "cca":
        return A.cca_similarity(a_tr, b_tr, a_te, b_te, cfg["cca_comp"])
    if method == "shuffled":
        b_tr = b_tr[np.random.default_rng(seed).permutation(len(b_tr))]
    ha, hb = A.train_direct(a_tr, b_tr, dim=cfg["dim"], epochs=cfg["epochs"], lr=cfg["lr"], wd=cfg["wd"], hidden=None,
                            dropout=cfg["dropout"], seed=seed)
    return A.embed(ha, a_te) @ A.embed(hb, b_te).T


def run_pair_cv(xa, xb, *, center_groups=None, split_groups=None, scheme="random", seeds=(0, 1, 2), n_splits=5, n_pca=64,
                top_a=None, top_b=None, methods=("direct", "cca", "shuffled"), pools=(20,), meta=None):
    """xa, xb: patients x features arrays on the same patients (same order). center_groups: labels for unsupervised centering (None =
    no centering). split_groups: labels for scheme='site' (whole groups held out). Returns one row per seed x fold x method x pool."""
    xa, xb = np.asarray(xa, np.float64), np.asarray(xb, np.float64)
    if center_groups is not None:
        xa, xb = TU.site_center(xa, np.asarray(center_groups)), TU.site_center(xb, np.asarray(center_groups))
    sg = np.asarray(split_groups) if split_groups is not None else np.zeros(len(xa))
    rows = []
    for seed in seeds:
        for fold, (tr, te) in enumerate(A.make_splits(np.arange(len(xa)), sg, scheme, n_splits, seed=seed)):
            k = max(2, min(n_pca, len(tr) - 2))
            ra, rb = A.Reducer(k, top_a).fit(xa[tr]), A.Reducer(k, top_b).fit(xb[tr])
            a_tr, a_te, b_tr, b_te = ra.transform(xa[tr]), ra.transform(xa[te]), rb.transform(xb[tr]), rb.transform(xb[te])
            for m in methods:
                S = similarity(a_tr, b_tr, a_te, b_te, m, seed)
                for p in pools:
                    rows.append(dict(meta or {}, scheme=scheme, seed=seed, fold=fold, method=m, n_train=len(tr), n_test=len(te),
                                     **pooled_top5(S, p if p else len(te), seed=seed)))
    return pd.DataFrame(rows)


def paired_gain(df, arm_col, arm, versus, keys=("scheme", "seed", "fold", "method", "pool"), value="top5"):
    """Per fold: arm minus versus (same split, same method, same pool). Returns the long table of gains."""
    keys = list(keys)
    a = df[df[arm_col] == arm].set_index(keys)[value]
    b = df[df[arm_col] == versus].set_index(keys)[value]
    g = (a - b).dropna().rename("gain").reset_index()
    g["arm"], g["versus"] = arm, versus
    return g


def verdict(g, rule_gain=0.03, rule_share=0.8):
    """Rule fixed before running (same as notebooks 03 and 15): mean top-5 gain >= rule_gain and positive in >= rule_share of folds."""
    cols = [c for c in ("arm", "versus", "scheme", "method", "pool") if c in g.columns]
    s = g.groupby(cols).gain.agg(mean="mean", share_pos=lambda x: (x > 0).mean(), n="size")
    s["passes"] = (s["mean"] >= rule_gain) & (s["share_pos"] >= rule_share)
    return s.reset_index()
