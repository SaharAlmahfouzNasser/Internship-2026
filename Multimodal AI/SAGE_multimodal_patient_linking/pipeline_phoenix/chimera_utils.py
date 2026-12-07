"""Helpers for notebook 15: using a second, paired cohort (CHIMERA: slide, RNA, clinical data on the same patients) without the unpaired aligner.

Three uses of the paired patients, each scored on gene-expression-to-slide retrieval (top-5 lift over chance, both directions):
  1. transfer      fit the alignment on TCGA-BLCA, apply it to the second cohort's true pairs
  2. pooled        train on TCGA plus part of the second cohort, test on held-out TCGA sites and on the held-out part of the second cohort
  3. few pairs     an orthogonal map (and our contrastive alignment) fitted on k pairs of the second cohort, scored on the rest
and an optional fourth, a Cox benchmark for the second cohort's progression endpoint.

Harmonization before anything is fitted (the two cohorts use different RNA pipelines and slides come from different centers):
shared genes only, top-variance genes chosen on the source, every cohort centered on its own mean (the source by tissue site, the target
by cohort because its centers are not used), every cohort z-scored per feature on its own. All of it is unsupervised.

Retrieval uses pools of a fixed size (default 76, the held-out pool of the TCGA folds) so that lifts are comparable across cohorts.
"""
import time

import numpy as np
import pandas as pd

import alignment_utils as A
import tuning_utils as TU
import unpaired_utils as U

CFG = dict(dim=64, epochs=300, lr=1e-3, wd=1e-2, dropout=0.2)


# ----------------------------------------------------------------------------- harmonization
def shared_top_genes(src_df, tgt_df, top_var=2000):
    """Genes present in both cohorts, restricted to the `top_var` of highest variance in the source. Returns the gene list."""
    shared = [g for g in src_df.columns if g in set(tgt_df.columns)]
    v = src_df[shared].var(axis=0).to_numpy()
    keep = np.argsort(-v)[:top_var]
    return [shared[i] for i in sorted(keep)]


def zscore(X, floor=1e-6):
    X = np.asarray(X, np.float64)
    return (X - X.mean(0)) / np.clip(X.std(0), floor, None)


def harmonize(src_g, src_s, sites, tgt_g, tgt_s, target_centering="cohort", tgt_groups=None):
    """src_g, src_s, tgt_g, tgt_s: numpy arrays on the same genes and slide features. Source: centered by tissue site, then z-scored;
    target: centered by cohort mean (target_centering='cohort') or left as is ('none'), then z-scored (cohort) or only scaled by the
    source's own scale ('none'). If tgt_groups is given (one label per target patient, for example CHIMERA's cohorts A and B, which were
    sequenced with different protocols), the target is centered within each group instead of as one cohort, the way the source is
    centered by site; this uses only the group labels, no outcome. Returns the four arrays."""
    sg, ss = zscore(TU.site_center(src_g, sites)), zscore(TU.site_center(src_s, sites))
    if target_centering == "cohort":
        if tgt_groups is not None:
            groups = np.asarray(tgt_groups)
            return sg, ss, zscore(TU.site_center(tgt_g, groups)), zscore(TU.site_center(tgt_s, groups))
        return sg, ss, zscore(tgt_g), zscore(tgt_s)
    return sg, ss, np.asarray(tgt_g, np.float64), np.asarray(tgt_s, np.float64)


# ----------------------------------------------------------------------------- the aligner
class Aligner:
    """PCA reducers and direct contrastive heads for gene expression and slide, fitted on a set of paired patients (inputs already
    harmonized). shuffle=True breaks the pairing in training (control)."""

    def __init__(self, n_pca=64, top_var=None, seed=0, shuffle=False, **cfg):
        self.n_pca, self.top_var, self.seed, self.shuffle = n_pca, top_var, seed, shuffle
        self.cfg = {**CFG, **cfg}

    def fit(self, Xg, Xs):
        k = max(2, min(self.n_pca, len(Xg) - 2))
        self.rg, self.rs = A.Reducer(k, self.top_var).fit(Xg), A.Reducer(k, None).fit(Xs)
        Pg, Ps = self.rg.transform(Xg), self.rs.transform(Xs)
        if self.shuffle:
            Ps = Ps[np.random.default_rng(self.seed).permutation(len(Ps))]
        self.hg, self.hs = A.train_direct(Pg, Ps, dim=self.cfg["dim"], epochs=self.cfg["epochs"], lr=self.cfg["lr"], wd=self.cfg["wd"],
                                          hidden=None, dropout=self.cfg["dropout"], seed=self.seed)
        return self

    def embed(self, Xg, Xs):
        return A.embed(self.hg, self.rg.transform(Xg)), A.embed(self.hs, self.rs.transform(Xs))


def pooled_lift(Za, Zb, pool=76, n_draws=100, seed=0, k=5):
    """Mean top-k retrieval (both directions) over random pools of `pool` patients (all patients if fewer), and its lift over chance k/pool."""
    n = len(Za)
    S = Za @ Zb.T
    if n <= pool:
        r = A.retrieval_metrics(S)
        return dict(top5=r["top5"], chance=r["chance_top5"], lift=r["top5"] / r["chance_top5"], pool=n)
    rng = np.random.default_rng(seed)
    t = []
    for _ in range(n_draws):
        idx = rng.choice(n, pool, replace=False)
        t.append(A.retrieval_metrics(S[np.ix_(idx, idx)])["top5"])
    return dict(top5=float(np.mean(t)), chance=k / pool, lift=float(np.mean(t)) / (k / pool), pool=pool)


# ----------------------------------------------------------------------------- 1. transfer
def internal_reference(sg, ss, sites, n_pca, top_var, seeds=(0,), n_splits=5, pool=76, **cfg):
    """Held-out-site cross-validation inside the source with the same harmonized inputs: what alignment gives on unseen TCGA sites."""
    rows = []
    for seed in seeds:
        for fold, (tr, te) in enumerate(A.make_splits(np.arange(len(sg)), sites, "site", n_splits, seed=seed)):
            m = Aligner(n_pca, top_var, seed=seed, **cfg).fit(sg[tr], ss[tr])
            Za, Zb = m.embed(sg[te], ss[te])
            rows.append(dict(seed=seed, fold=fold, **pooled_lift(Za, Zb, pool=min(pool, len(te)), seed=seed)))
    return pd.DataFrame(rows)


def transfer_test(sg, ss, tg, ts, n_pca, top_var, seeds=(0, 1, 2), pool=76, **cfg):
    """Fit on all source pairs, score on all target pairs (pools of `pool`); plus a shuffled-training control. Inputs harmonized."""
    rows = []
    for seed in seeds:
        for name, shuf in (("transfer", False), ("transfer_shuffled_control", True)):
            m = Aligner(n_pca, top_var, seed=seed, shuffle=shuf, **cfg).fit(sg, ss)
            Za, Zb = m.embed(tg, ts)
            rows.append(dict(method=name, seed=seed, **pooled_lift(Za, Zb, pool=pool, seed=seed)))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- 2. pooled training
def pooled_training(sg, ss, sites, tg, ts, n_pca, top_var, n_splits=5, seed=0, pool_src=76, **cfg):
    """Source folds hold out whole tissue sites, target folds are random; for fold i: train on the source training sites only, on the
    target training part only, and on both together; score each on the held-out source sites and on the held-out target part."""
    from sklearn.model_selection import KFold
    rows = []
    src_folds = A.make_splits(np.arange(len(sg)), sites, "site", n_splits, seed=seed)
    tgt_folds = list(KFold(n_splits, shuffle=True, random_state=seed).split(np.arange(len(tg))))
    for fold, ((str_, ste), (ttr, tte)) in enumerate(zip(src_folds, tgt_folds)):
        fits = {"source_only": (sg[str_], ss[str_]), "target_only": (tg[ttr], ts[ttr]),
                "pooled": (np.vstack([sg[str_], tg[ttr]]), np.vstack([ss[str_], ts[ttr]]))}
        for name, (Xg, Xs) in fits.items():
            m = Aligner(n_pca, top_var, seed=seed, **cfg).fit(Xg, Xs)
            for where, (Eg, Es) in (("source_heldout_sites", (sg[ste], ss[ste])), ("target_heldout", (tg[tte], ts[tte]))):
                Za, Zb = m.embed(Eg, Es)
                rows.append(dict(fold=fold, method=name, test=where, **pooled_lift(Za, Zb, pool=pool_src, seed=seed)))
    return pd.DataFrame(rows)


def pooled_contrast(df, rule_gain=0.03, rule_share=0.8):
    """Paired by fold: pooled minus source_only and pooled minus target_only, per test set. 'helps' if the mean top-5 gain is at least
    `rule_gain` and the gain is positive in at least `rule_share` of the folds."""
    piv = df.pivot_table(index=["test", "fold"], columns="method", values="top5")
    rows = []
    for test, g in piv.groupby(level="test"):
        for ref in ("source_only", "target_only"):
            d = (g["pooled"] - g[ref]).dropna()
            verdict = "pooled helps" if d.mean() >= rule_gain and (d > 0).mean() >= rule_share else "pooled worse" if d.mean() <= -rule_gain and (d < 0).mean() >= rule_share else "tie"
            rows.append(dict(test=test, versus=ref, mean_top5_gain=round(d.mean(), 3), folds_positive=f"{int((d > 0).sum())}/{len(d)}", fold_sd=round(d.std(), 3), verdict=verdict))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- 3. few pairs
def few_pair_curve(tg, ts, ks=(5, 10, 20, 50, 100), n_pca=64, top_var=None, n_rep=20, test_frac=0.4, seed=0, use_direct=True, **cfg):
    """Random split of the target patients into a test set and a training pool; k pairs are drawn from the pool. Orthogonal map from the
    k pairs (the training pool's unlabeled rows set the centering and PCA), our contrastive alignment on the same k pairs, and a random-map
    control. Pools for scoring = the whole test set."""
    rows = []
    n = len(tg)
    for rep in range(n_rep):
        rng = np.random.default_rng([seed, rep])
        perm = rng.permutation(n)
        n_te = int(np.ceil(test_frac * n))
        te, pool = perm[:n_te], perm[n_te:]
        ra, rb = U.Reducer2(n_pca, top_var).fit(tg[pool]), U.Reducer2(n_pca, None).fit(ts[pool])
        A_pool, B_pool, A_te, B_te = ra.transform(tg[pool]), rb.transform(ts[pool]), ra.transform(tg[te]), rb.transform(ts[te])
        chance = 5 / len(te)
        for k in ks:
            if k > len(pool):
                continue
            pp = U.PairedProcrustes().fit(A_pool[:k], B_pool[:k], A_pool, B_pool)
            rows.append(dict(rep=rep, k=k, method="procrustes", lift=A.retrieval_metrics(pp.similarity(A_te, B_te))["top5"] / chance))
            rows.append(dict(rep=rep, k=k, method="random_map_control", lift=A.retrieval_metrics(U.random_map_similarity(A_pool, B_pool, A_te, B_te, seed=rep))["top5"] / chance))
            if use_direct and k >= 8:
                kk = max(2, min(n_pca, k - 2))
                rg, rs = A.Reducer(kk, top_var).fit(tg[pool][:k]), A.Reducer(kk, None).fit(ts[pool][:k])
                ha, hb = A.train_direct(rg.transform(tg[pool][:k]), rs.transform(ts[pool][:k]), dim=CFG["dim"], epochs=CFG["epochs"], lr=CFG["lr"],
                                        wd=CFG["wd"], hidden=None, dropout=CFG["dropout"], seed=rep)
                S = A.embed(ha, rg.transform(tg[te])) @ A.embed(hb, rs.transform(ts[te])).T
                rows.append(dict(rep=rep, k=k, method="contrastive", lift=A.retrieval_metrics(S)["top5"] / chance))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- 4. progression benchmark (optional)
def cox_benchmark(clin, emb, time_col, event_col, k_pcs=10, penalizer=1.0, n_splits=5, n_rep=3, seed=0):
    """Cross-validated C-index of a Cox model on the clinical covariates alone and on the covariates plus the first `k_pcs` principal
    components of the aligned embedding (fitted on the training patients). clin: DataFrame with numeric covariates plus time and event
    columns; emb: array (n x d) in the same patient order. Returns one row per repeat and fold."""
    from lifelines import CoxPHFitter
    from lifelines.utils import concordance_index
    from sklearn.decomposition import PCA
    from sklearn.model_selection import KFold
    cov = [c for c in clin.columns if c not in (time_col, event_col)]
    rows = []
    for rep in range(n_rep):
        for fold, (tr, te) in enumerate(KFold(n_splits, shuffle=True, random_state=seed + rep).split(np.arange(len(clin)))):
            Xtr, Xte = clin[cov].iloc[tr].to_numpy(float), clin[cov].iloc[te].to_numpy(float)
            mu, sd = Xtr.mean(0), np.clip(Xtr.std(0), 1e-8, None)
            Xtr, Xte = (Xtr - mu) / sd, (Xte - mu) / sd
            pca = PCA(n_components=min(k_pcs, len(tr) - 2), random_state=0).fit(emb[tr])
            Ptr, Pte = pca.transform(emb[tr]), pca.transform(emb[te])
            psd = np.clip(Ptr.std(0), 1e-8, None)
            Ptr, Pte = Ptr / psd, Pte / psd
            out = dict(rep=rep, fold=fold)
            for name, (a, b) in (("clinical", (Xtr, Xte)), ("clinical_plus_embedding", (np.hstack([Xtr, Ptr]), np.hstack([Xte, Pte])))):
                cols = [f"x{i}" for i in range(a.shape[1])]
                df = pd.DataFrame(a, columns=cols)
                df["T"], df["E"] = clin[time_col].iloc[tr].to_numpy(float), clin[event_col].iloc[tr].to_numpy(float)
                m = CoxPHFitter(penalizer=penalizer).fit(df, duration_col="T", event_col="E")
                risk = m.predict_partial_hazard(pd.DataFrame(b, columns=cols)).to_numpy()
                out[name] = concordance_index(clin[time_col].iloc[te].to_numpy(float), -risk, clin[event_col].iloc[te].to_numpy(float))
            rows.append(out)
    return pd.DataFrame(rows)


def cox_oof_risks(clin, emb, time_col, event_col, k_pcs=10, penalizer=1.0, n_splits=5, n_rep=3, seed=0):
    """Same models and folds as cox_benchmark, but returns every test patient's out-of-fold risk score (log partial hazard; higher = higher
    risk) for the clinical-only model and the clinical + embedding model, in the long format that survival_utils.metrics_table,
    paired_vs_reference and km_figure take: model, split (= the repeat), seed (0), fold, id, time, event, score. Because the folds and the
    random state are the same, the C-index of each fold equals the one cox_benchmark reports."""
    from lifelines import CoxPHFitter
    from sklearn.decomposition import PCA
    from sklearn.model_selection import KFold
    cov = [c for c in clin.columns if c not in (time_col, event_col)]
    parts = []
    for rep in range(n_rep):
        for fold, (tr, te) in enumerate(KFold(n_splits, shuffle=True, random_state=seed + rep).split(np.arange(len(clin)))):
            Xtr, Xte = clin[cov].iloc[tr].to_numpy(float), clin[cov].iloc[te].to_numpy(float)
            mu, sd = Xtr.mean(0), np.clip(Xtr.std(0), 1e-8, None)
            Xtr, Xte = (Xtr - mu) / sd, (Xte - mu) / sd
            pca = PCA(n_components=min(k_pcs, len(tr) - 2), random_state=0).fit(emb[tr])
            Ptr, Pte = pca.transform(emb[tr]), pca.transform(emb[te])
            psd = np.clip(Ptr.std(0), 1e-8, None)
            Ptr, Pte = Ptr / psd, Pte / psd
            for name, (a, b) in (("clinical", (Xtr, Xte)), ("clinical + embedding", (np.hstack([Xtr, Ptr]), np.hstack([Xte, Pte])))):
                cols = [f"x{i}" for i in range(a.shape[1])]
                df = pd.DataFrame(a, columns=cols)
                df["T"], df["E"] = clin[time_col].iloc[tr].to_numpy(float), clin[event_col].iloc[tr].to_numpy(float)
                m = CoxPHFitter(penalizer=penalizer).fit(df, duration_col="T", event_col="E")
                score = m.predict_log_partial_hazard(pd.DataFrame(b, columns=cols)).to_numpy().reshape(-1)
                parts.append(pd.DataFrame(dict(model=name, split=rep, seed=0, fold=fold, id=clin.index[te], time=clin[time_col].iloc[te].to_numpy(float),
                                               event=clin[event_col].iloc[te].to_numpy(float), score=score)))
    return pd.concat(parts, ignore_index=True)


# ----------------------------------------------------------------------------- reserved half and the one-time final score
def reserve_split(ids, groups, events, frac=0.5, seed=2026):
    """Splits the target patients into a development part and a reserved part (the final-score half). Stratified by cohort group and
    progression event so that both halves keep the same share of cohort A and B and of events; uses no feature and no result. Returns
    (dev_idx, final_idx), sorted index arrays into `ids`. The notebook saves the split once and reloads it, so it never changes."""
    strata = np.array([f"{g}|{int(e)}" for g, e in zip(groups, events)])
    rng = np.random.default_rng(seed)
    final = []
    for s in np.unique(strata):
        idx = rng.permutation(np.where(strata == s)[0])
        final.extend(idx[: int(round(frac * len(idx)))].tolist())
    final = np.array(sorted(final), dtype=int)
    dev = np.setdiff1d(np.arange(len(strata)), final)
    return dev, final


def final_retrieval(sg, ss, dg, ds, fg, fs, n_pca, top_var=None, seeds=(0, 1, 2), pool=76, methods=None, **cfg):
    """Gene-to-slide retrieval on the reserved half (fg, fs; harmonized on their own). Four aligners, each scored on the reserved half only:
    source_only (fit on TCGA, = the transfer test), source_shuffled_control (TCGA with the pairing broken), dev_only (fit on the development
    half of the second cohort) and pooled (TCGA plus the development half). methods = names to run (default all). Returns one row per method and seed."""
    rows = []
    pool = min(pool, len(fg))
    fits = {"source_only": (sg, ss, False), "source_shuffled_control": (sg, ss, True), "dev_only": (dg, ds, False),
            "pooled": (np.vstack([sg, dg]), np.vstack([ss, ds]), False)}
    for seed in seeds:
        for name, (Xg, Xs, shuf) in fits.items():
            if methods is not None and name not in methods:
                continue
            m = Aligner(n_pca, top_var, seed=seed, shuffle=shuf, **cfg).fit(Xg, Xs)
            Za, Zb = m.embed(fg, fs)
            rows.append(dict(method=name, seed=seed, **pooled_lift(Za, Zb, pool=pool, seed=seed)))
    return pd.DataFrame(rows)


def final_few_pairs(dg, ds, fg, fs, ks=(20, 50), n_pca=32, top_var=None, n_rep=20, seed=0):
    """k true pairs drawn from the development half, an orthogonal map (the development half's unlabeled rows set the centering and PCA),
    our contrastive alignment on the same k pairs and a random-map control, all scored on the whole reserved half."""
    rows = []
    chance = 5 / len(fg)
    for rep in range(n_rep):
        perm = np.random.default_rng([seed, rep]).permutation(len(dg))
        ra, rb = U.Reducer2(n_pca, top_var).fit(dg), U.Reducer2(n_pca, None).fit(ds)
        A_dev, B_dev, A_fin, B_fin = ra.transform(dg)[perm], rb.transform(ds)[perm], ra.transform(fg), rb.transform(fs)
        for k in ks:
            if k > len(dg):
                continue
            pp = U.PairedProcrustes().fit(A_dev[:k], B_dev[:k], A_dev, B_dev)
            rows.append(dict(rep=rep, k=k, method="procrustes", lift=A.retrieval_metrics(pp.similarity(A_fin, B_fin))["top5"] / chance))
            rows.append(dict(rep=rep, k=k, method="random_map_control", lift=A.retrieval_metrics(U.random_map_similarity(A_dev, B_dev, A_fin, B_fin, seed=rep))["top5"] / chance))
            if k >= 8:
                kk = max(2, min(n_pca, k - 2))
                gd, sd_ = dg[perm][:k], ds[perm][:k]
                rg, rs = A.Reducer(kk, top_var).fit(gd), A.Reducer(kk, None).fit(sd_)
                ha, hb = A.train_direct(rg.transform(gd), rs.transform(sd_), dim=CFG["dim"], epochs=CFG["epochs"], lr=CFG["lr"], wd=CFG["wd"],
                                        hidden=None, dropout=CFG["dropout"], seed=rep)
                S = A.embed(ha, rg.transform(fg)) @ A.embed(hb, rs.transform(fs)).T
                rows.append(dict(rep=rep, k=k, method="contrastive", lift=A.retrieval_metrics(S)["top5"] / chance))
    return pd.DataFrame(rows)


def final_progression(clin_dev, emb_dev, clin_fin, emb_fin, time_col, event_col, k_pcs=10, penalizer=1.0):
    """Cox models fitted on the development half, scored once on the reserved half: clinical covariates alone, and plus the first `k_pcs`
    principal components of the embedding (PCA fitted on the development half). Returns the risk scores in the long format of
    survival_utils.metrics_table (model, split 0, seed 0, fold 0, id, time, event, score)."""
    from lifelines import CoxPHFitter
    from sklearn.decomposition import PCA
    cov = [c for c in clin_dev.columns if c not in (time_col, event_col)]
    Xtr, Xte = clin_dev[cov].to_numpy(float), clin_fin[cov].to_numpy(float)
    mu, sd = Xtr.mean(0), np.clip(Xtr.std(0), 1e-8, None)
    Xtr, Xte = (Xtr - mu) / sd, (Xte - mu) / sd
    pca = PCA(n_components=min(k_pcs, len(clin_dev) - 2), random_state=0).fit(emb_dev)
    Ptr, Pte = pca.transform(emb_dev), pca.transform(emb_fin)
    psd = np.clip(Ptr.std(0), 1e-8, None)
    Ptr, Pte = Ptr / psd, Pte / psd
    parts = []
    for name, (a, b) in (("clinical", (Xtr, Xte)), ("clinical + embedding", (np.hstack([Xtr, Ptr]), np.hstack([Xte, Pte])))):
        cols = [f"x{i}" for i in range(a.shape[1])]
        df = pd.DataFrame(a, columns=cols)
        df["T"], df["E"] = clin_dev[time_col].to_numpy(float), clin_dev[event_col].to_numpy(float)
        m = CoxPHFitter(penalizer=penalizer).fit(df, duration_col="T", event_col="E")
        score = m.predict_log_partial_hazard(pd.DataFrame(b, columns=cols)).to_numpy().reshape(-1)
        parts.append(pd.DataFrame(dict(model=name, split=0, seed=0, fold=0, id=clin_fin.index, time=clin_fin[time_col].to_numpy(float),
                                       event=clin_fin[event_col].to_numpy(float), score=score)))
    return pd.concat(parts, ignore_index=True)


def bootstrap_c_gain(risks, ref="clinical", new="clinical + embedding", n_boot=1000, seed=0):
    """C-index of `new` minus `ref` on the reserved half, with a bootstrap over its patients: mean gain, 95% interval, share of resamples
    with a positive gain. One test set, so this is the only spread available for the final score."""
    from lifelines.utils import concordance_index
    a = risks[risks.model == ref].set_index("id")
    b = risks[risks.model == new].set_index("id").loc[a.index]
    t, e, sa, sb = a.time.to_numpy(), a.event.to_numpy(), a.score.to_numpy(), b.score.to_numpy()
    rng = np.random.default_rng(seed)
    gains = []
    for _ in range(n_boot):
        i = rng.integers(0, len(t), len(t))
        if e[i].sum() < 2:
            continue
        gains.append(concordance_index(t[i], -sb[i], e[i]) - concordance_index(t[i], -sa[i], e[i]))
    gains = np.array(gains)
    return dict(c_ref=float(concordance_index(t, -sa, e)), c_new=float(concordance_index(t, -sb, e)), gain=float(np.mean(gains)),
                lo=float(np.percentile(gains, 2.5)), hi=float(np.percentile(gains, 97.5)), share_positive=float((gains > 0).mean()))


# ----------------------------------------------------------------------------- exploratory: per cohort (development half only)
def _hits(S, k=5):
    """1 if the true partner is among the k most similar, for each patient in both directions (2n values: gene to slide, then slide to gene)."""
    d = np.diag(S)
    return np.concatenate([((S > d[:, None]).sum(1) < k), ((S > d[None, :]).sum(0) < k)]).astype(float)


def cohort_check(sg, ss, variants, groups, n_pca, seeds=(0, 1, 2), pool=24, n_draws=200, **cfg):
    """Exploratory split of the transfer test by CHIMERA cohort. variants: {name: (harmonized target genes, harmonized target slides)};
    groups: cohort label per target patient. Scores gene-to-slide retrieval inside cohort A, inside cohort B and in both together with
    the SAME pool size (default 24, the size of the smaller cohort, so chance is equal and the numbers are comparable), plus the pool of 76
    used in the main test as a check. Returns one row per method, variant, subset and seed. Development half only."""
    groups = np.asarray(groups)
    subsets = {f"cohort {g}": groups == g for g in sorted(set(groups))}
    subsets[f"both cohorts (pool {pool})"] = np.ones(len(groups), bool)
    rows = []
    for seed in seeds:
        models = {"transfer": Aligner(n_pca, None, seed=seed, **cfg).fit(sg, ss),
                  "transfer_shuffled_control": Aligner(n_pca, None, seed=seed, shuffle=True, **cfg).fit(sg, ss)}
        for mname, m in models.items():
            for vname, (tg, ts) in variants.items():
                Za, Zb = m.embed(tg, ts)
                for sname, mask in subsets.items():
                    idx = np.where(mask)[0]
                    rows.append(dict(method=mname, variant=vname, subset=sname, seed=seed, n=len(idx),
                                     **pooled_lift(Za[idx], Zb[idx], pool=pool, n_draws=n_draws, seed=seed)))
                rows.append(dict(method=mname, variant=vname, subset="both cohorts (pool 76, as in Step 1)", seed=seed, n=len(Za),
                                 **pooled_lift(Za, Zb, pool=76, seed=seed)))
    return pd.DataFrame(rows)


def cohort_bootstrap(sg, ss, tg, ts, groups, n_pca, seeds=(0, 1, 2), n_boot=2000, **cfg):
    """Uncertainty for the per-cohort numbers: each cohort is one pool (all its patients), each patient's hits are averaged over the
    seeds' models, and patients are resampled with replacement. Returns top-5, its 95% interval and chance (5 / cohort size) per cohort."""
    groups = np.asarray(groups)
    per = []
    for seed in seeds:
        Za, Zb = Aligner(n_pca, None, seed=seed, **cfg).fit(sg, ss).embed(tg, ts)
        per.append({g: _hits(Za[groups == g] @ Zb[groups == g].T) for g in sorted(set(groups))})
    rng = np.random.default_rng(0)
    rows = []
    for g in sorted(set(groups)):
        h = np.mean([p[g] for p in per], axis=0)
        n = len(h) // 2
        pat = (h[:n] + h[n:]) / 2                                   # one number per patient: mean of the two directions
        boots = np.array([pat[rng.integers(0, n, n)].mean() for _ in range(n_boot)])
        chance = 5 / n
        rows.append(dict(cohort=g, n=n, top5=pat.mean(), lo=np.percentile(boots, 2.5), hi=np.percentile(boots, 97.5), chance=chance,
                         lift=pat.mean() / chance, lift_lo=np.percentile(boots, 2.5) / chance, lift_hi=np.percentile(boots, 97.5) / chance))
    return pd.DataFrame(rows)
