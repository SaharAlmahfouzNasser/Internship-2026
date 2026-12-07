"""Helpers for notebook 09: survival prediction from the aligned (BGE-space) embeddings, compared with raw per-modality features.

Why cross-fitting. The alignment (joint space + projection into BGE) is trained on the training patients of a survival fold. If the
survival model were then trained on those same patients' embeddings, it would see embeddings that are tighter than the ones it is
tested on (the test patients were not used to fit the alignment). So the training patients get OUT-OF-FOLD embeddings: five inner
alignment models, each embedding the inner patients it did not train on. The test patients are embedded by one alignment model fitted
on all training patients. Every model maps into the same fixed BGE target space (the text targets are the anchor), so the inner
models' outputs are comparable with each other -- which is the practical reason for the anchor. The alignment never sees survival
information, and no test patient's features or sentence enter any fit.
"""
import json
import safe_io as SIO
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.model_selection import KFold

import fusion_lib as FL
import joint_space_utils as J


# ----------------------------------------------------------------------------- representations
def raw_branches(R, ids, mods):
    """PCA features (fitted on the fold's training patients) for each modality, as DataFrames of the patients that have it."""
    out = {}
    for m in mods:
        if m not in R:
            continue
        rows = np.concatenate([R[m]["itr"], R[m]["ite"]])
        out[m] = pd.DataFrame(np.vstack([R[m]["Xtr"], R[m]["Xte"]]), index=[ids[i] for i in rows])
    return out


def _fit_align(arr, mask, top_var, Tc, tr, te, cfg, hub, spokes, seed):
    """One alignment model on patients `tr`; returns {modality: (patient positions of te, embeddings in the BGE-centered space)}."""
    R = J.prep_fold(arr, mask, top_var, tr, te, cfg["n_pca"], min_test=1)
    if hub not in R:
        return {}
    heads = J.train_star(R, hub, list(spokes), cfg, seed=seed)
    Ztr, Zte = J.embed_all(heads, R, "tr"), J.embed_all(heads, R, "te")
    mask_t = mask["text"]
    pairs = {}
    for m in Ztr:
        ok = mask_t[R[m]["itr"]]
        pairs[m] = (Ztr[m][ok], Tc[R[m]["itr"][ok]])
    proj = J.train_projection(pairs, cfg["dim"], Tc.shape[1], cfg, seed=seed)
    return {m: (R[m]["ite"], J.apply_projection(proj, Zte[m])) for m in Zte}


def aligned_fold(arr, mask, top_var, Traw, tr, te, cfg, hub, spokes, n_inner=5, seed=0):
    """Out-of-fold embeddings for the training patients, one-model embeddings for the test patients (see module docstring).
    arr/mask must hold only the modalities to align plus 'text' (mask only; the text features themselves are not used here).
    Returns (train, test): modality -> (positions, embeddings)."""
    Tc, _ = J.text_targets(Traw, mask["text"], tr)
    arr_m = {m: arr[m] for m in [hub] + list(spokes)}
    test = _fit_align(arr_m, mask, top_var, Tc, tr, te, cfg, hub, spokes, seed)
    oof = {}
    for a, b in KFold(n_inner, shuffle=True, random_state=seed + 1000).split(tr):
        part = _fit_align(arr_m, mask, top_var, Tc, tr[a], tr[b], cfg, hub, spokes, seed)
        for m, (idx, Z) in part.items():
            oof.setdefault(m, []).append((idx, Z))
    train = {m: (np.concatenate([i for i, _ in v]), np.vstack([z for _, z in v])) for m, v in oof.items()}
    return train, test


def reduce_aligned(train, test, n_comp):
    """The aligned embeddings live in the 1,024-d BGE space but have rank at most the joint dimension; keep their principal
    directions (fitted on the pooled training embeddings of all modalities)."""
    pca = PCA(n_comp, random_state=0).fit(np.vstack([Z for _, Z in train.values()]))
    f = lambda d: {m: (idx, pca.transform(Z).astype(np.float32)) for m, (idx, Z) in d.items()}
    return f(train), f(test)


def to_frames(d, ids):
    return {m: pd.DataFrame(Z, index=[ids[i] for i in idx]) for m, (idx, Z) in d.items()}


def mean_embedding(frames, mods):
    """Per patient: the mean of the aligned embeddings over the listed modalities the patient has (a modality-agnostic patient vector)."""
    acc = {}
    for m in mods:
        if m not in frames:
            continue
        for pid, row in zip(frames[m].index, frames[m].to_numpy()):
            acc.setdefault(pid, []).append(row)
    return pd.DataFrame({p: np.mean(v, axis=0) for p, v in acc.items()}).T


# ----------------------------------------------------------------------------- one survival fold
def build_fold(arr, mask, top_var, Traw, ids, train_ids, test_ids, clin_df, cfg, hub, spokes, omics, aln_dim=64, n_inner=5, seed=0):
    """All branch tables for one fold, as {branch name: DataFrame indexed by patient id}.
    raw_<m>  PCA features of modality m (fit on the training patients);  aln_<m>  aligned embedding of m (cross-fitted);
    alnmean_omics / alnmean_all  mean aligned embedding over the omics / all modalities;  clin  GatorTron sentence embedding."""
    pos = {p: i for i, p in enumerate(ids)}
    tr = np.array([pos[p] for p in train_ids])
    te = np.array([pos[p] for p in test_ids])
    mods = [hub] + [s for s in spokes if s in arr]
    arr_m = {m: arr[m] for m in mods}
    R = J.prep_fold(arr_m, mask, top_var, tr, te, cfg["n_pca"], min_test=1)
    branches = {"clin": clin_df}
    for m, df in raw_branches(R, ids, mods).items():
        branches[f"raw_{m}"] = df
    train, test = aligned_fold(dict(arr_m, text=arr["text"]), mask, top_var, Traw, tr, te, cfg, hub, spokes, n_inner, seed)
    train, test = reduce_aligned(train, test, aln_dim)
    f_tr, f_te = to_frames(train, ids), to_frames(test, ids)
    frames = {m: pd.concat([f_tr[m], f_te[m]]) for m in f_tr if m in f_te}
    for m, df in frames.items():
        branches[f"aln_{m}"] = df
    branches["alnmean_omics"] = mean_embedding(frames, omics)
    branches["alnmean_all"] = mean_embedding(frames, mods)
    return branches


# ----------------------------------------------------------------------------- the grid
def make_sets(omics, with_slide="slide"):
    """name -> list of branch names. Singles say which representation carries survival signal; multis fuse with clinical."""
    sets = {"clin": ["clin"]}
    for m in omics + [with_slide]:
        sets[f"raw:{m}"] = [f"raw_{m}"]
        sets[f"aln:{m}"] = [f"aln_{m}"]
    sets["aln:mean_omics"] = ["alnmean_omics"]
    sets["aln:mean_all"] = ["alnmean_all"]
    o = ["clin"]
    sets["RAW clin+omics"] = o + [f"raw_{m}" for m in omics]
    sets["RAW clin+omics+slide"] = sets["RAW clin+omics"] + [f"raw_{with_slide}"]
    sets["ALN clin+omics"] = o + [f"aln_{m}" for m in omics]
    sets["ALN clin+omics+slide"] = sets["ALN clin+omics"] + [f"aln_{with_slide}"]
    sets["ALNMEAN clin+omics"] = ["clin", "alnmean_omics"]
    sets["ALNMEAN clin+omics+slide"] = ["clin", "alnmean_all"]
    return sets


def run_grid(folds, sets, methods, seeds, results_path, n_epochs=200, shuffle_control=True, log=print):
    """folds: list of dicts(train_ids, test_ids, branches, t_tr, e_tr, t_te, e_te). Every (set, method, fold, seed) is saved as it
    finishes. A label-shuffled control (training labels permuted) is run for the clinical branch and one fused set."""
    results_path = Path(results_path)
    results = json.load(open(results_path)) if results_path.exists() else {}
    jobs = []
    for s, names in sets.items():
        for m in (["single"] if len(names) == 1 else methods):
            for f in range(len(folds)):
                for seed in seeds:
                    jobs.append((s, m, f, seed, False))
    if shuffle_control:
        for s, m in (("clin", "single"), ("ALN clin+omics", "concat_linear")):
            if s in sets:
                for f in range(len(folds)):
                    jobs.append((s, m, f, seeds[0], True))
    todo = [j for j in jobs if f"{j[0]}|{j[1]}|{j[2]}|{j[3]}|{int(j[4])}" not in results]
    log(f"{len(results)} results on disk; {len(todo)} trainings to run")
    for k, (s, m, f, seed, shuf) in enumerate(todo, 1):
        d = folds[f]
        names = sets[s]
        fr = {n: FL.assemble_frozen(d["branches"][n], d["train_ids"], d["test_ids"]) for n in names}
        t_tr, e_tr = d["t_tr"], d["e_tr"]
        if shuf:
            p = np.random.default_rng(seed).permutation(len(t_tr))
            t_tr, e_tr = t_tr[p], e_tr[p]
        c, info = FL.train_and_score(m, None, None, {n: v[0] for n, v in fr.items()}, {n: v[1] for n, v in fr.items()},
                                     {n: v[2] for n, v in fr.items()}, {n: v[3] for n, v in fr.items()},
                                     t_tr, e_tr, d["t_te"], d["e_te"], seed=seed, n_epochs=n_epochs)
        results[f"{s}|{m}|{f}|{seed}|{int(shuf)}"] = {"c": c, **info}
        if k % 10 == 0:
            SIO.dump_json(results, results_path)
            log(f"  {k}/{len(todo)} done")
    SIO.dump_json(results, results_path)
    return results


def results_frame(results):
    rows = []
    for k, v in results.items():
        s, m, f, seed, shuf = k.split("|")
        rows.append(dict(set=s, method=m, fold=int(f), seed=int(seed), shuffled=bool(int(shuf)), c=v["c"]))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- learning curve for the survival models
def _is_nan(x):
    return x is None or (isinstance(x, float) and x != x)


def _subsample(train_ids, frac, seed, fold):
    """A random subset (fraction `frac`) of a fold's training patients; the test patients never change."""
    if frac >= 1:
        return list(train_ids), np.arange(len(train_ids))
    rng = np.random.default_rng(10_000 * seed + fold)
    idx = np.sort(rng.choice(len(train_ids), int(round(frac * len(train_ids))), replace=False))
    return [train_ids[i] for i in idx], idx


def _cox_c(fold, clin4, extra, k, pen, sub_ids, idx):
    """Penalized Cox on the four clinical variables (+ the first k principal components of one extra branch), trained on the subset
    `sub_ids` of the fold's training patients, scored (C-index) on the fold's untouched test patients."""
    from lifelines import CoxPHFitter
    te_ids = fold["test_ids"]
    A_tr, A_te = clin4.loc[sub_ids].to_numpy(float), clin4.loc[te_ids].to_numpy(float)
    if extra:
        Xtr, Xte, _, _ = FL.assemble_frozen(fold["branches"][extra], sub_ids, te_ids)
        A_tr, A_te = np.hstack([A_tr, Xtr[:, :k]]), np.hstack([A_te, Xte[:, :k]])
    mu, sd = A_tr.mean(0), A_tr.std(0)
    keep = sd > 1e-8                      # a variable that is constant in the subset (for example no low-grade patient among 80) carries no
    A_tr, A_te = (A_tr[:, keep] - mu[keep]) / sd[keep], (A_te[:, keep] - mu[keep]) / sd[keep]     # information and breaks the Cox fit: drop it
    cols = [f"x{i}" for i in range(A_tr.shape[1])]
    df = pd.DataFrame(A_tr, columns=cols)
    df["T"], df["E"] = fold["t_tr"][idx], fold["e_tr"][idx]
    m = CoxPHFitter(penalizer=pen).fit(df, duration_col="T", event_col="E")
    risk = m.predict_partial_hazard(pd.DataFrame(A_te, columns=cols)).to_numpy()
    return FL.concordance_index(fold["t_te"], -risk, fold["e_te"])


def learning_curve(folds, clin4, nets, coxes, fracs, seeds, results_path, n_epochs=200, log=print):
    """Survival learning curve: every model is trained on a random fraction of each fold's training patients and scored on the whole
    test fold, so the folds, test patients and scoring are the same at every fraction.
      nets  : name -> (list of branch names, fusion operator)   neural-network Cox models (as in notebooks 09 and 10)
      coxes : name -> (extra branch or None, k, penalizer)     penalized Cox on the 4 clinical variables (+ first k PCs of one branch)
    The aligned embeddings were built once on each fold's full training set (out-of-fold), so only the survival model sees fewer
    patients. Results are saved as they finish (key name|fraction|fold|seed) and skipped on a rerun."""
    results_path = Path(results_path)
    res = json.load(open(results_path)) if results_path.exists() else {}
    t0, done = time.time(), 0
    for f, fold in enumerate(folds):
        for frac in fracs:
            for seed in seeds:
                sub_ids, idx = _subsample(fold["train_ids"], frac, seed, f)
                t_tr, e_tr = fold["t_tr"][idx], fold["e_tr"][idx]
                meta = {"n": int(len(idx)), "events": int(e_tr.sum())}
                for name, (branches, method) in nets.items():
                    key = f"{name}|{frac}|{f}|{seed}"
                    if key in res and not _is_nan(res[key]["c"]):
                        continue
                    fr = {n: FL.assemble_frozen(fold["branches"][n], sub_ids, fold["test_ids"]) for n in branches}
                    c, _ = FL.train_and_score(method, None, None, {n: v[0] for n, v in fr.items()}, {n: v[1] for n, v in fr.items()},
                                              {n: v[2] for n, v in fr.items()}, {n: v[3] for n, v in fr.items()},
                                              t_tr, e_tr, fold["t_te"], fold["e_te"], seed=seed, n_epochs=n_epochs)
                    res[key] = dict(c=float(c), **meta)
                    done += 1
                for name, (extra, k, pen) in coxes.items():
                    key = f"{name}|{frac}|{f}|{seed}"
                    if key in res and not _is_nan(res[key]["c"]):         # earlier failed fits (NaN) are retried
                        continue
                    try:
                        c = float(_cox_c(fold, clin4, extra, k, pen, sub_ids, idx))
                    except Exception as e:                       # a Cox fit can fail to converge on a very small subset
                        log(f"  {name} at {frac} (fold {f}, seed {seed}) failed: {type(e).__name__}")
                        c = float("nan")
                    res[key] = dict(c=c, **meta)
        SIO.dump_json(res, results_path)
        log(f"  fold {f} done ({(time.time() - t0) / 60:.1f} min elapsed, {done} network trainings)")
    return res


def learning_curve_frame(res):
    rows = []
    for key, v in res.items():
        name, frac, f, seed = key.rsplit("|", 3)
        rows.append(dict(name=name, frac=float(frac), fold=int(f), seed=int(seed), **v))
    return pd.DataFrame(rows)


def learning_curve_tables(df):
    """(1) C-index per model and training fraction: mean and sd across folds (each fold = mean over seeds); training patients and
    deaths per fraction. (2) The gain from the smallest to the largest fraction, paired by fold, and the gap to the clinical Cox model."""
    pf = df.groupby(["name", "frac", "fold"]).agg(c=("c", "mean"), n=("n", "mean"), events=("events", "mean")).reset_index()
    t1 = pf.groupby(["name", "frac"]).agg(c_mean=("c", "mean"), c_sd=("c", "std"), train_patients=("n", "mean"), train_deaths=("events", "mean")).round(3)
    lo, hi = pf.frac.min(), pf.frac.max()
    rows = []
    for name, g in pf.groupby("name"):
        a = g[g.frac == lo].set_index("fold").c
        b = g[g.frac == hi].set_index("fold").c
        d = (b - a).dropna()
        rows.append(dict(model=name, **{f"c at {lo:.0%}": round(a.mean(), 3), f"c at {hi:.0%}": round(b.mean(), 3)},
                         gain=round(d.mean(), 3), folds_improved=f"{int((d > 0).sum())}/{len(d)}", fold_sd=round(d.std(), 3)))
    return t1, pd.DataFrame(rows)


# ----------------------------------------------------------------------------- survival metrics beyond the C-index (step 12 of notebook 09)
def _cox_scores(fold, clin4, extra, k, pen):
    """Penalized Cox on the four clinical variables (+ the first k principal components of one extra branch), trained on the fold's training
    patients; returns the test patients' log partial hazard (higher = higher predicted risk)."""
    from lifelines import CoxPHFitter
    tr_ids, te_ids = fold["train_ids"], fold["test_ids"]
    A_tr, A_te = clin4.loc[tr_ids].to_numpy(float), clin4.loc[te_ids].to_numpy(float)
    if extra:
        Xtr, Xte, _, _ = FL.assemble_frozen(fold["branches"][extra], tr_ids, te_ids)
        A_tr, A_te = np.hstack([A_tr, Xtr[:, :k]]), np.hstack([A_te, Xte[:, :k]])
    mu, sd = A_tr.mean(0), A_tr.std(0)
    keep = sd > 1e-8
    A_tr, A_te = (A_tr[:, keep] - mu[keep]) / sd[keep], (A_te[:, keep] - mu[keep]) / sd[keep]
    cols = [f"x{i}" for i in range(A_tr.shape[1])]
    df = pd.DataFrame(A_tr, columns=cols)
    df["T"], df["E"] = fold["t_tr"], fold["e_tr"]
    m = CoxPHFitter(penalizer=pen).fit(df, duration_col="T", event_col="E")
    return m.predict_log_partial_hazard(pd.DataFrame(A_te, columns=cols)).to_numpy().reshape(-1)


def collect_risks(split_folds, clin4, models, seeds, cache_path=None, n_epochs=200, log=print):
    """Out-of-fold risk scores for every test patient, for each model, split and (for networks) seed.
      split_folds : {split label: list of fold dicts (train_ids, test_ids, branches, t_tr, e_tr, t_te, e_te)}
      models      : name -> ("cox", extra branch or None, k, penalizer)  or  ("net", [branch names], fusion operator)
    Cox models are deterministic (seed column 0); networks are trained once per seed. Cached per (model, split, fold, seed) and resumable.
    Returns a DataFrame: model, split, seed, fold, id, time, event, score (higher score = higher predicted risk)."""
    import pickle
    cache = pickle.load(open(cache_path, "rb")) if cache_path and Path(cache_path).exists() else {}
    t0 = time.time()
    for split, folds in split_folds.items():
        for f, fold in enumerate(folds):
            for name, spec in models.items():
                for seed in ((0,) if spec[0] == "cox" else seeds):
                    key = (name, split, f, seed)
                    if key in cache:
                        continue
                    if spec[0] == "cox":
                        cache[key] = _cox_scores(fold, clin4, spec[1], spec[2], spec[3])
                    else:
                        br = {**fold["branches"], **({"clin4": clin4} if "clin4" not in fold["branches"] else {})}
                        fr = {n: FL.assemble_frozen(br[n], fold["train_ids"], fold["test_ids"]) for n in spec[1]}
                        _, info = FL.train_and_score(spec[2], None, None, {n: v[0] for n, v in fr.items()}, {n: v[1] for n, v in fr.items()},
                                                     {n: v[2] for n, v in fr.items()}, {n: v[3] for n, v in fr.items()},
                                                     fold["t_tr"], fold["e_tr"], fold["t_te"], fold["e_te"], seed=seed, n_epochs=n_epochs,
                                                     return_risk=True)
                        cache[key] = np.asarray(info["risk"], float)
            if cache_path:
                SIO.dump_pickle(cache, cache_path)
            log(f"  split {split}, fold {f} done ({(time.time() - t0) / 60:.1f} min elapsed)")
    rows = []
    for (name, split, f, seed), sc in cache.items():
        if name not in models or split not in split_folds:
            continue
        fold = split_folds[split][f]
        rows.append(pd.DataFrame(dict(model=name, split=split, seed=seed, fold=f, id=fold["test_ids"], time=fold["t_te"], event=fold["e_te"], score=sc)))
    return pd.concat(rows, ignore_index=True)


def risk_group_metrics(d):
    """Survival metrics for one model / split / seed from out-of-fold scores (columns fold, time, event, score). Patients are split into a
    high-risk and a low-risk group at the MEDIAN OF THEIR OWN TEST FOLD (risk scores of different folds' models are not on one scale), then
    pooled. Returns the C-index (mean over folds), the log-rank p-value for the split, the hazard ratio of high against low risk with its 95%
    confidence interval and p-value, and the hazard ratio per 1 SD of the (fold-standardized) score."""
    from lifelines import CoxPHFitter
    from lifelines.statistics import logrank_test
    d = d.copy()
    d["high"] = d.groupby("fold").score.transform(lambda s: (s > s.median())).astype(int)
    d["z"] = d.groupby("fold").score.transform(lambda s: (s - s.mean()) / (s.std() + 1e-12))
    c = float(np.mean([FL.concordance_index(g.time.to_numpy(), -g.score.to_numpy(), g.event.to_numpy()) for _, g in d.groupby("fold")]))
    hi, lo = d[d.high == 1], d[d.high == 0]
    lr = logrank_test(hi.time, lo.time, hi.event, lo.event)
    s1 = CoxPHFitter().fit(d[["time", "event", "high"]], "time", "event").summary.loc["high"]
    s2 = CoxPHFitter().fit(d[["time", "event", "z"]], "time", "event").summary.loc["z"]
    return dict(c_index=c, logrank_p=float(lr.p_value), hr=float(s1["exp(coef)"]), hr_lo=float(s1["exp(coef) lower 95%"]),
                hr_hi=float(s1["exp(coef) upper 95%"]), hr_p=float(s1["p"]), hr_per_sd=float(s2["exp(coef)"]),
                hr_per_sd_lo=float(s2["exp(coef) lower 95%"]), hr_per_sd_hi=float(s2["exp(coef) upper 95%"]),
                n=int(len(d)), events_high=int(hi.event.sum()), events_low=int(lo.event.sum()))


def metrics_table(risks):
    """One row per model / split / seed (see risk_group_metrics), with ci_excludes_1: the hazard-ratio interval does not cross 1."""
    rows = []
    for (m, sp, sd), g in risks.groupby(["model", "split", "seed"]):
        rows.append(dict(model=m, split=sp, seed=sd, **risk_group_metrics(g)))
    t = pd.DataFrame(rows)
    t["ci_excludes_1"] = (t.hr_lo > 1) | (t.hr_hi < 1)
    return t


def metrics_summary(tab):
    """Per model over its runs (split seeds, and network seeds): mean C-index, geometric-mean hazard ratio (high against low risk) with the mean
    of the interval ends, the median log-rank p, and how many runs have p below 0.05 and an interval that excludes 1."""
    g = tab.groupby("model", sort=False)
    out = pd.DataFrame({
        "runs": g.size(), "c_index": g.c_index.mean(),
        "hr_high_vs_low": g.hr.apply(lambda h: float(np.exp(np.log(h).mean()))),
        "hr_ci_low": g.hr_lo.mean(), "hr_ci_high": g.hr_hi.mean(),
        "logrank_p_median": g.logrank_p.median(), "runs_p_below_0.05": g.logrank_p.apply(lambda p: int((p < 0.05).sum())),
        "runs_ci_excludes_1": g.ci_excludes_1.sum(), "hr_per_sd": g.hr_per_sd.apply(lambda h: float(np.exp(np.log(h).mean())))})
    return out.round(3)


def paired_vs_reference(tab, refs):
    """Each model against its reference (refs: model -> reference model), paired by split and seed: mean difference in C-index and in log hazard
    ratio, and the share of paired runs in which the model is better on each. For two Cox models the pairs are the split seeds; networks
    are paired by split and network seed."""
    rows = []
    for m, r in refs.items():
        a, b = tab[tab.model == m].set_index(["split", "seed"]), tab[tab.model == r].set_index(["split", "seed"])
        j = a.join(b, lsuffix="_m", rsuffix="_r", how="inner")
        if j.empty:
            continue
        dc, dh = j.c_index_m - j.c_index_r, np.log(j.hr_m) - np.log(j.hr_r)
        rows.append(dict(model=m, reference=r, pairs=len(j), mean_dC=round(dc.mean(), 4), share_C_better=round((dc > 0).mean(), 2),
                         mean_dlogHR=round(dh.mean(), 3), share_HR_better=round((dh > 0).mean(), 2),
                         adds_over_reference=bool(dc.mean() >= 0.02 and (dh > 0).mean() >= 0.8)))
    return pd.DataFrame(rows)


def km_figure(risks, models, splits, title=None):
    """Kaplan-Meier curves of the high- and low-risk groups (median split inside each test fold), one panel per model and split; for a network
    the lowest seed is shown. Titles carry the log-rank p and the hazard ratio with its confidence interval."""
    import matplotlib.pyplot as plt
    from lifelines import KaplanMeierFitter
    fig, axes = plt.subplots(len(models), len(splits), figsize=(4.4 * len(splits), 3.4 * len(models)), squeeze=False)
    for i, m in enumerate(models):
        for j, sp in enumerate(splits):
            ax = axes[i][j]
            g = risks[(risks.model == m) & (risks.split == sp)]
            g = g[g.seed == g.seed.min()].copy()
            g["high"] = g.groupby("fold").score.transform(lambda s: (s > s.median())).astype(bool)
            for flag, lab, col in ((True, "high risk", "tab:red"), (False, "low risk", "tab:blue")):
                x = g[g.high == flag]
                KaplanMeierFitter().fit(x.time, x.event, label=f"{lab} (n={len(x)})").plot_survival_function(ax=ax, ci_show=True, color=col)
            r = risk_group_metrics(g)
            ax.set_title(f"{m}\nsplit {sp}: log-rank p={r['logrank_p']:.3g}, HR={r['hr']:.2f} ({r['hr_lo']:.2f} to {r['hr_hi']:.2f})", fontsize=7)
            ax.set_xlabel("months"); ax.set_ylabel("survival"); ax.legend(fontsize=6)
    if title:
        fig.suptitle(title, y=0.995)
    plt.tight_layout(rect=(0, 0, 1, 0.975 if title else 1))
    return fig
