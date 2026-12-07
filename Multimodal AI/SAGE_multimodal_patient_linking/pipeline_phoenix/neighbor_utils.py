"""Helpers for notebook 07b: do patients that sit close together in the shared (stage 1) space share explicit features?

The question behind it: if the patient knowledge graph is built in the shared space and linked to a literature graph through
explicit entities (mutated genes, copy-number events, subtype, stage, immune group) rather than through BGE similarity, then the
neighbors of a patient in the shared space have to carry those entities. For every held-out patient and every query modality, the
k nearest other held-out patients in the shared space (by one candidate modality) are found; the mean of their feature values is
the score for the query patient's own feature; the AUC of that score against the truth says how well neighborhoods recover the
feature. Same-modality neighbors in the unaligned PCA space are the reference.

Everything is fitted on the training patients of a fold (alignment heads, PCA) and scored on its held-out patients, and a patient's
own vectors are excluded from its neighbor pool.
"""
import itertools
import time

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

import alignment_utils as A
import joint_space_utils as J


def _unit(X):
    return X / np.clip(np.linalg.norm(X, axis=1, keepdims=True), 1e-8, None)


def _knn_scores(S, Y_c, k):
    """S: query x candidate similarities (self already masked with -inf); Y_c: candidate x feature matrix (NaN = unknown).
    Returns query x feature mean over the k most similar candidates (NaN-aware)."""
    top = np.argpartition(-S, k, axis=1)[:, :k]
    nb = Y_c[top]                                           # query x k x feature
    with np.errstate(all="ignore"):
        return np.nanmean(nb, axis=1)


def run_neighborhood(arr, mask, sites, top_var, Y, schemes, n_repeats, cfg=J.CFG, hub="gene", spokes=("slide", "meth", "mirna", "rppa"),
                     k=5, n_splits=5, min_pool=20, log=print):
    """arr/mask: from joint_space_utils.stack_modalities (no 'text' needed). Y: patients x features array of 0/1 with NaN for
    unknown. Returns records: (scheme, repeat, query modality, candidate modality, space) -> (scores, outcomes) pooled over folds,
    each (n_queries x n_features), where space is 'joint' (shared space) or 'raw' (unaligned PCA space, same modality only)."""
    rec = {}
    mods = [m for m in arr]
    t0 = time.time()
    for scheme in schemes:
        for rep in range(n_repeats):
            for fold, (tr, te) in enumerate(A.make_splits(np.arange(len(sites)), sites, scheme, n_splits, seed=rep)):
                R = J.prep_fold(arr, mask, top_var, tr, te, cfg["n_pca"])
                have = [m for m in mods if m in R]
                heads = J.train_star(R, hub, [s for s in spokes if s in R], cfg, seed=rep)
                Zte = J.embed_all(heads, R, "te")
                for q, c in itertools.product([m for m in have if m in Zte], [m for m in have if m in Zte]):
                    iq, ic = R[q]["ite"], R[c]["ite"]
                    if len(ic) < min_pool or len(iq) < 5:
                        continue
                    S = Zte[q] @ Zte[c].T
                    S = np.where(iq[:, None] == ic[None, :], -np.inf, S)
                    key = (scheme, rep, q, c, "joint")
                    rec.setdefault(key, [[], []])
                    rec[key][0].append(_knn_scores(S, Y[ic], k)); rec[key][1].append(Y[iq])
                for q in have:
                    iq = R[q]["ite"]
                    if len(iq) < min_pool:
                        continue
                    X = _unit(R[q]["Xte"])
                    S = np.where(np.eye(len(iq), dtype=bool), -np.inf, X @ X.T)
                    key = (scheme, rep, q, q, "raw")
                    rec.setdefault(key, [[], []])
                    rec[key][0].append(_knn_scores(S, Y[iq], k)); rec[key][1].append(Y[iq])
                log(f"  {scheme} repeat {rep} fold {fold} done ({(time.time() - t0) / 60:.1f} min elapsed)")
    return {key: (np.vstack(v[0]), np.vstack(v[1])) for key, v in rec.items()}


def _auc(score, y):
    ok = ~(np.isnan(score) | np.isnan(y))
    if ok.sum() < 20 or len(np.unique(y[ok])) < 2 or min((y[ok] == 0).sum(), (y[ok] == 1).sum()) < 8:
        return np.nan
    return roc_auc_score(y[ok], score[ok])


def auc_table(records, feature_names, n_perm=500, seed=0, perm_candidate="gene"):
    """One row per (scheme, query, candidate, space, feature): AUC averaged over repeats. The permutation p (shuffled outcomes, repeat 0)
    is computed only for the headline neighborhoods: random splits, shared space, candidate modality = perm_candidate (the hub)."""
    rng = np.random.default_rng(seed)
    rows = []
    for (scheme, rep, q, c, space), (S, Yq) in records.items():
        for j, f in enumerate(feature_names):
            rows.append(dict(scheme=scheme, repeat=rep, query=q, candidate=c, space=space, feature=f, auc=_auc(S[:, j], Yq[:, j])))
    d = pd.DataFrame(rows)
    out = d.groupby(["scheme", "query", "candidate", "space", "feature"], as_index=False).auc.mean()
    ps = {}
    for (scheme, rep, q, c, space), (S, Yq) in records.items():
        if rep != 0 or scheme != "random" or space != "joint" or c != perm_candidate:
            continue
        for j, f in enumerate(feature_names):
            obs = _auc(S[:, j], Yq[:, j])
            if np.isnan(obs):
                continue
            null = np.array([_auc(S[:, j], rng.permutation(Yq[:, j])) for _ in range(n_perm)])
            ps[(scheme, q, c, space, f)] = (1 + np.sum(null >= obs)) / (1 + n_perm)
    out["perm_p"] = [ps.get((r.scheme, r.query, r.candidate, r.space, r.feature), np.nan) for r in out.itertuples()]
    return out
