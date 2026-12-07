"""Helpers for notebook 03: what limits direct gene <-> slide alignment (data size, or choices made before alignment)?

Everything here reuses alignment_utils (same heads, same InfoNCE loss, same retrieval metrics, same split makers as notebook 02),
so results are directly comparable with notebook 02's.

Ideas tested (each one is a switch in a config dict):
  n_pca   how many PCA components each modality is reduced to (02 used 128 with only ~300 training patients)
  epochs  training length
  aug     'tile-subset views': every epoch each patient's slide input is the mean of a different random 25% of its tiles
  center  subtract each tissue-source-site's mean from the raw gene and slide features (unsupervised; uses no pairing information)
and a learning curve (train on 25/50/75/100% of the training patients) to separate 'too little data' from 'wrong features/model'.
"""
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn

import alignment_utils as A
import unpaired_utils as U

BASE_CFG = dict(dim=64, epochs=300, lr=1e-3, wd=1e-2, dropout=0.2, n_pca=128, top_var=2000, cca_comp=16, aug=False, center=False)


def cfg_id(cfg):
    """Identifies a config in the result cache. Settings added after the first runs (whiten, dropout, lr, wd) only appear when they differ
    from the defaults, so ids of earlier runs are unchanged and their cached rows stay valid."""
    s = f"p{cfg['n_pca']}_e{cfg['epochs']}_aug{int(cfg['aug'])}_c{int(cfg['center'])}"
    if not cfg.get("whiten", True):
        s += "_w0"
    if cfg.get("dropout", 0.2) != 0.2:
        s += f"_do{cfg['dropout']}"
    if cfg.get("lr", 1e-3) != 1e-3:
        s += f"_lr{cfg['lr']}"
    if cfg.get("wd", 1e-2) != 1e-2:
        s += f"_wd{cfg['wd']}"
    return s


# ----------------------------------------------------------------------------- tile-subset views
def build_slide_views(h5_dir, slide_ids, dataset="features", K=16, frac=0.25, seed=0):
    """For every slide: K different slide embeddings, each the mean of a random `frac` of that slide's tile features."""
    import h5py
    out = None
    for i, sid in enumerate(slide_ids):
        with h5py.File(Path(h5_dir) / f"{sid}.h5", "r") as f:
            X = f[dataset][:].astype(np.float32)
        n = len(X)
        m = max(1, int(round(frac * n)))
        rng = np.random.default_rng([seed, i])
        if out is None:
            out = np.zeros((len(slide_ids), K, X.shape[1]), np.float32)
        for k in range(K):
            out[i, k] = X[rng.choice(n, m, replace=False)].mean(0)
    return out


def patient_views(views, slide_ids):
    """Average the same view index across a patient's slides -> (sorted patient ids, (n_patients, K, d))."""
    pats = np.array([s[:12] for s in slide_ids])
    uniq = sorted(set(pats))
    return uniq, np.stack([views[pats == p].mean(0) for p in uniq])


def site_center(X, sites, min_n=5, ref=None):
    """Subtract each site's mean (computed on `ref`, default X itself) for sites with at least `min_n` patients.
    Unsupervised: uses no pairing or label information. X may be (n, d) or (n, K, d)."""
    X = X.copy()
    ref = X if ref is None else ref
    for s in np.unique(sites):
        m = sites == s
        if m.sum() >= min_n:
            X[m] -= ref[m].mean(0)
    return X


def make_data(G, W, Wv, TX, sites):
    """Bundle one slide-encoder variant's arrays, including the site-centered copies."""
    return dict(G=G, W=W, Wv=Wv, TX=TX,
                Gc=site_center(G, sites), Wc=site_center(W, sites), Wvc=site_center(Wv, sites, ref=W))


# ----------------------------------------------------------------------------- training with views
def train_direct_views(Xa, Xb_views, dim=64, epochs=300, lr=1e-3, wd=1e-2, hidden=None, dropout=0.2, seed=0):
    """Same as alignment_utils.train_direct, but the slide-side input of each patient is a randomly chosen view every epoch."""
    torch.manual_seed(seed)
    Xa, V = A._tensor(Xa), A._tensor(Xb_views)
    n, K, _ = V.shape
    ha, hb = A.Head(Xa.shape[1], dim, hidden, dropout), A.Head(V.shape[2], dim, hidden, dropout)
    scale = nn.Parameter(torch.tensor(np.log(1 / 0.07), dtype=torch.float32))
    opt = torch.optim.AdamW(list(ha.parameters()) + list(hb.parameters()) + [scale], lr=lr, weight_decay=wd)
    ar = torch.arange(n)
    for _ in range(epochs):
        ha.train(); hb.train()
        opt.zero_grad()
        k = torch.randint(K, (n,))
        loss = A.info_nce(ha(Xa), hb(V[ar, k]), scale)
        loss.backward(); opt.step()
    ha.eval(); hb.eval()
    return ha, hb


# ----------------------------------------------------------------------------- one fold
class _PlainPCA:
    """Unwhitened PCA scores (so the leading components keep their larger variance), divided by one global scalar so the overall input scale
    matches the whitened case; used only for the `whiten=False` switch."""

    def __init__(self, n_comp, top_var=None):
        self.r = U.Reducer2(n_comp, top_var, False)

    def fit(self, X):
        self.r.fit(X)
        self.s = float(self.r.transform(X).std()) or 1.0
        return self

    def transform(self, X):
        return (self.r.transform(X) / self.s).astype(np.float32)


def make_reducer(cfg, top_var=None):
    return A.Reducer(cfg["n_pca"], top_var) if cfg.get("whiten", True) else _PlainPCA(cfg["n_pca"], top_var)


def prep_fold(data, tr, te, cfg):
    """Fit the feature reducers on the training patients only, transform train and test."""
    g = data["Gc"] if cfg["center"] else data["G"]
    w = data["Wc"] if cfg["center"] else data["W"]
    wv = data["Wvc"] if cfg["center"] else data["Wv"]
    P = {}
    gr = make_reducer(cfg, cfg["top_var"]).fit(g[tr])
    P["g_tr"], P["g_te"] = gr.transform(g[tr]), gr.transform(g[te])
    if cfg["aug"]:
        V = wv[tr]
        n, K, d = V.shape
        wr = make_reducer(cfg).fit(V.reshape(n * K, d))
        P["w_tr_views"] = wr.transform(V.reshape(n * K, d)).reshape(n, K, -1)
    else:
        wr = make_reducer(cfg).fit(w[tr])
        P["w_tr_views"] = None
    P["w_tr"], P["w_te"] = wr.transform(w[tr]), wr.transform(w[te])
    tx = A.Reducer(cfg["n_pca"]).fit(data["TX"][tr])
    P["t_tr"] = tx.transform(data["TX"][tr])
    return P


def fit_eval(method, P, cfg, s_te, seed, shuffle=False):
    """shuffle=True breaks the gene<->slide pairing in the training set (control; direct only)."""
    kw = dict(epochs=cfg["epochs"], lr=cfg["lr"], wd=cfg["wd"], hidden=None, dropout=cfg["dropout"], seed=seed)
    if shuffle:
        perm = np.random.default_rng(seed).permutation(len(P["w_tr"]))
        P = dict(P, w_tr=P["w_tr"][perm], w_tr_views=None)
    if method == "direct":
        if P["w_tr_views"] is not None:
            ha, hb = train_direct_views(P["g_tr"], P["w_tr_views"], dim=cfg["dim"], **kw)
        else:
            ha, hb = A.train_direct(P["g_tr"], P["w_tr"], dim=cfg["dim"], **kw)
        S = A.embed(ha, P["g_te"]) @ A.embed(hb, P["w_te"]).T
    elif method == "anchored":
        ga, gb, _ = A.train_anchored(P["g_tr"], P["w_tr"], P["t_tr"], **kw)
        S = A.embed(ga, P["g_te"]) @ A.embed(gb, P["w_te"]).T
    elif method == "cca":
        S = A.cca_similarity(P["g_tr"], P["w_tr"], P["g_te"], P["w_te"], cfg["cca_comp"])
    else:
        raise ValueError(method)
    return A.retrieval_metrics(S, s_te)


# ----------------------------------------------------------------------------- result cache (resumable)
KEY_COLS = ["tag", "variant", "scheme", "repeat", "fold", "frac", "cfg_id"]


class Cache:
    def __init__(self, path):
        self.path = Path(path)
        self.rows = []
        if self.path.exists():
            try:
                self.rows = pd.read_csv(self.path).to_dict("records")
            except pd.errors.EmptyDataError:
                # a save that was cut off (full disk quota, killed session) leaves an empty file; do not silently start over
                bak = self.path.with_suffix(".csv.bak")
                if bak.exists() and bak.stat().st_size > 0:
                    print(f"WARNING: {self.path.name} is empty; reading the previous copy {bak.name} instead")
                    self.rows = pd.read_csv(bak).to_dict("records")
                else:
                    raise RuntimeError(f"{self.path} exists but is empty (a save was probably cut off; check disk quota with "
                                       f"pace-quota) and there is no usable .bak copy. Delete the file to start from scratch.")
        self.done = {self._k(r) for r in self.rows}

    @staticmethod
    def _k(r):
        return tuple(str(r[c]) for c in KEY_COLS)

    def has(self, key):
        return tuple(str(x) for x in key) in self.done

    def add(self, row):
        self.rows.append(row)
        self.done.add(self._k(row))

    def save(self):
        # write to a temporary file first and swap it in only if the write worked, keeping the previous version as .bak
        tmp = self.path.with_suffix(".csv.tmp")
        pd.DataFrame(self.rows).to_csv(tmp, index=False)
        if tmp.stat().st_size == 0:
            raise RuntimeError(f"wrote an empty {tmp.name}; not replacing {self.path.name}")
        if self.path.exists() and self.path.stat().st_size > 0:
            os.replace(self.path, self.path.with_suffix(".csv.bak"))
        os.replace(tmp, self.path)

    def df(self):
        return pd.DataFrame(self.rows)


def _row(tag, variant, scheme, rep, fold, frac, cfg, method, n_train, metrics, extra=None):
    return {"tag": tag, "variant": variant, "scheme": scheme, "repeat": rep, "fold": fold, "frac": frac, "cfg_id": cfg_id(cfg),
            "method": method, "n_train": n_train, "n_pca": cfg["n_pca"], "epochs": cfg["epochs"], "aug": cfg["aug"],
            "center": cfg["center"], **(extra or {}), **metrics}


def _splits(n, sites, scheme, rep, n_splits):
    return A.make_splits(np.arange(n), sites, scheme, n_splits, seed=rep)


# ----------------------------------------------------------------------------- experiments
def run_curve(cache, data_by_variant, sites, schemes, fracs, n_repeats, cfg=BASE_CFG, methods=("direct", "anchored", "cca"),
              n_splits=5, tag="curve"):
    """Train on a fraction of each fold's training patients; always test on the full test fold."""
    t0 = time.time()
    for variant, data in data_by_variant.items():
        for scheme in schemes:
            for rep in range(n_repeats):
                for fold, (tr, te) in enumerate(_splits(len(sites), sites, scheme, rep, n_splits)):
                    for frac in fracs:
                        if cache.has((tag, variant, scheme, rep, fold, frac, cfg_id(cfg))):
                            continue
                        sub = np.random.default_rng([rep, fold]).permutation(tr)[: max(20, int(round(frac * len(tr))))]
                        P = prep_fold(data, sub, te, cfg)
                        for m in methods:
                            cache.add(_row(tag, variant, scheme, rep, fold, frac, cfg, m, len(sub), fit_eval(m, P, cfg, sites[te], rep)))
                cache.save()
            print(f"  {tag}: {variant} / {scheme} done ({(time.time() - t0) / 60:.1f} min elapsed)", flush=True)


def run_configs(cache, data_by_variant, sites, schemes, cfgs, fracs, n_repeats, n_splits=5, tag="grid", method="direct", reps=None, shuffle=False):
    """Evaluate a list of configs (direct alignment) on the same folds. `reps` (default range(n_repeats)) picks the split seeds, so a later
    run can use FRESH splits; shuffle=True trains with the pairing broken (control, rows labelled direct_shuffled_control)."""
    t0 = time.time()
    label = "direct_shuffled_control" if shuffle else method
    for variant, data in data_by_variant.items():
        for scheme in schemes:
            for rep in (range(n_repeats) if reps is None else reps):
                for fold, (tr, te) in enumerate(_splits(len(sites), sites, scheme, rep, n_splits)):
                    for frac in fracs:
                        sub = np.random.default_rng([rep, fold]).permutation(tr)[: max(20, int(round(frac * len(tr))))]
                        for cfg in cfgs:
                            if cache.has((tag, variant, scheme, rep, fold, frac, cfg_id(cfg))):
                                continue
                            P = prep_fold(data, sub, te, cfg)
                            cache.add(_row(tag, variant, scheme, rep, fold, frac, cfg, label, len(sub),
                                           fit_eval(method, P, cfg, sites[te], rep, shuffle=shuffle)))
                cache.save()
            print(f"  {tag}: {variant} / {scheme} done ({(time.time() - t0) / 60:.1f} min elapsed)", flush=True)


def run_curve_traintest(cache, data_by_variant, sites, schemes, fracs, reps, cfgs, n_splits=5, tag="curve_tt"):
    """Learning curve with BOTH scores: retrieval of the held-out test patients and retrieval among the TRAINING patients themselves (heads in
    eval mode, no dropout). A large train-test gap means overfitting; a small gap with low scores points to the features or the model. Train
    pools are larger than test pools, so compare the two as lift over chance (top-5 divided by chance top-5), not as raw top-5."""
    t0 = time.time()
    for variant, data in data_by_variant.items():
        for scheme in schemes:
            for rep in reps:
                for fold, (tr, te) in enumerate(_splits(len(sites), sites, scheme, rep, n_splits)):
                    for frac in fracs:
                        sub = np.random.default_rng([rep, fold]).permutation(tr)[: max(20, int(round(frac * len(tr))))]
                        for cfg in cfgs:
                            if cache.has((tag, variant, scheme, rep, fold, frac, cfg_id(cfg))):
                                continue
                            assert not cfg["aug"], "the train-test curve does not support tile-subset views"
                            P = prep_fold(data, sub, te, cfg)
                            ha, hb = A.train_direct(P["g_tr"], P["w_tr"], dim=cfg["dim"], epochs=cfg["epochs"], lr=cfg["lr"], wd=cfg["wd"],
                                                    hidden=None, dropout=cfg["dropout"], seed=rep)
                            te_m = A.retrieval_metrics(A.embed(ha, P["g_te"]) @ A.embed(hb, P["w_te"]).T, sites[te])
                            tr_m = A.retrieval_metrics(A.embed(ha, P["g_tr"]) @ A.embed(hb, P["w_tr"]).T, sites[sub])
                            cache.add(_row(tag, variant, scheme, rep, fold, frac, cfg, "direct", len(sub), te_m,
                                           extra={"train_top1": tr_m["top1"], "train_top5": tr_m["top5"], "train_mrr": tr_m["mrr"],
                                                  "train_chance_top5": tr_m["chance_top5"]}))
                cache.save()
            print(f"  {tag}: {variant} / {scheme} done ({(time.time() - t0) / 60:.1f} min elapsed)", flush=True)


# ----------------------------------------------------------------------------- summaries for Part E of notebook 03
def curve_summary(df, tag="curve_tt"):
    """Per variant / split / config / training fraction: patients, test top-5 (mean, sd over folds), test lift and train lift over chance."""
    d = df[df.tag == tag].copy()
    d["test_lift"] = d.top5 / d.chance_top5
    d["train_lift"] = d.train_top5 / d.train_chance_top5
    g = d.groupby(["variant", "scheme", "cfg_id", "frac"])
    out = g.agg(n_train=("n_train", "mean"), test_top5=("top5", "mean"), test_top5_sd=("top5", "std"), test_lift=("test_lift", "mean"),
                train_lift=("train_lift", "mean")).round(3)
    out["gap_lift"] = (out.train_lift - out.test_lift).round(3)
    return out


def curve_gains(df, tag="curve_tt", last_gain=0.02, share=0.6):
    """Gain in test top-5 from 50% and from 75% of the training patients to 100%, paired by fold, per variant / split / config. 'Still rising'
    (pre-specified): the mean 75% -> 100% gain is at least `last_gain` and positive in at least `share` of the folds."""
    d = df[df.tag == tag]
    piv = d.pivot_table(index=["variant", "scheme", "cfg_id", "repeat", "fold"], columns="frac", values="top5")
    rows = []
    for (v, sc, cid), g in piv.groupby(level=["variant", "scheme", "cfg_id"]):
        a, b = (g[1.0] - g[0.75]).dropna(), (g[1.0] - g[0.5]).dropna()
        rows.append(dict(variant=v, scheme=sc, cfg_id=cid, gain_75_to_100=round(a.mean(), 3), folds_up_75_100=f"{int((a > 0).sum())}/{len(a)}",
                         gain_50_to_100=round(b.mean(), 3), folds_up_50_100=f"{int((b > 0).sum())}/{len(b)}",
                         still_rising=bool(a.mean() >= last_gain and (a > 0).mean() >= share)))
    return pd.DataFrame(rows)


def _fit_power(n, y):
    """y = a - b * (n / n_max) ** (-c), the usual saturating learning-curve form; returns a function of n or None if the fit fails."""
    from scipy.optimize import curve_fit
    n, y = np.asarray(n, float), np.asarray(y, float)
    nm = n.max()
    f = lambda x, a, b, c: a - b * np.power(x, -c)
    try:
        p, _ = curve_fit(f, n / nm, y, p0=(min(1.0, y.max() + 0.1), 0.3, 0.7), bounds=([y.max(), 0.0, 0.1], [1.0, 5.0, 3.0]), maxfev=20000)
    except Exception:
        return None
    return lambda m: f(np.asarray(m, float) / nm, *p)


def extrapolate(df, cfg_id_, tag="curve_tt", mults=(2, 3), n_boot=300, seed=0):
    """ROUGH extrapolation of the test top-5 curve to `mults` times the largest training size, per variant / split: a saturating power law
    fitted to the fold-averaged curve, with a bootstrap over folds (5th to 95th percentile). With 5 curve points and a fixed test pool this is
    a guide to the curve's bending, not a forecast; top-5 cannot exceed 1."""
    rng = np.random.default_rng(seed)
    d = df[(df.tag == tag) & (df.cfg_id == cfg_id_)]
    rows = []
    for (v, sc), g in d.groupby(["variant", "scheme"]):
        ids = g[["repeat", "fold"]].drop_duplicates().to_numpy()
        by = {tuple(k): x for k, x in g.groupby(["repeat", "fold"])}
        nmax = g.n_train.max()

        def curve(sel):
            x = pd.concat([by[tuple(i)] for i in sel])
            m = x.groupby("frac").agg(n=("n_train", "mean"), y=("top5", "mean"))
            return m.n.to_numpy(), m.y.to_numpy()
        n0, y0 = curve(ids)
        f0 = _fit_power(n0, y0)
        preds = {m: [] for m in mults}
        for _ in range(n_boot):
            nb, yb = curve(ids[rng.integers(0, len(ids), len(ids))])
            fb = _fit_power(nb, yb)
            if fb is not None:
                for m in mults:
                    preds[m].append(float(fb(m * nmax)))
        row = dict(variant=v, scheme=sc, now_top5=round(float(y0[-1]), 3))
        for m in mults:
            row[f"x{m}_fit"] = round(float(f0(m * nmax)), 3) if f0 else np.nan
            row[f"x{m}_5to95"] = f"{np.percentile(preds[m], 5):.3f} to {np.percentile(preds[m], 95):.3f}" if len(preds[m]) > 20 else "n/a"
        rows.append(row)
    return pd.DataFrame(rows)


def compare_configs(df, tag, base_id, other_ids, rule_gain=0.03, rule_share=0.8, frac=1.0):
    """Paired by fold (same split seeds): top-5 of each config in `other_ids` minus the base config, per variant / split. Pre-specified rule:
    'confirmed' if the mean gain is at least `rule_gain` and the config is better in at least `rule_share` of the folds."""
    d = df[(df.tag == tag) & (df.frac == frac)]
    piv = d.pivot_table(index=["variant", "scheme", "repeat", "fold"], columns="cfg_id", values="top5")
    rows = []
    for (v, sc), g in piv.groupby(level=["variant", "scheme"]):
        for cid in other_ids:
            if cid not in g or base_id not in g:
                continue
            diff = (g[cid] - g[base_id]).dropna()
            rows.append(dict(variant=v, scheme=sc, config=cid, base=round(g[base_id].mean(), 3), config_top5=round(g[cid].mean(), 3),
                             mean_gain=round(diff.mean(), 3), folds_better=f"{int((diff > 0).sum())}/{len(diff)}", fold_sd=round(diff.std(), 3),
                             confirmed=bool(diff.mean() >= rule_gain and (diff > 0).mean() >= rule_share)))
    return pd.DataFrame(rows)


def run_nested(cache, data_by_variant, sites, schemes, cfgs, n_repeats, n_splits=5, tag="nested", default_cfg=BASE_CFG):
    """Honest tuning: inside each training set, hold out part of it, score every config on that part (by MRR), pick the best,
    retrain on the whole training set with it, and only then look at the test fold. Also scores the default config on the same fold."""
    t0 = time.time()
    for variant, data in data_by_variant.items():
        for scheme in schemes:
            for rep in range(n_repeats):
                for fold, (tr, te) in enumerate(_splits(len(sites), sites, scheme, rep, n_splits)):
                    if any(r["tag"] == tag and r["variant"] == variant and r["scheme"] == scheme and r["repeat"] == rep
                           and r["fold"] == fold and r.get("role") == "default" for r in cache.rows):
                        continue          # this fold finished in an earlier run
                    inner_tr_pos, inner_va_pos = A.make_splits(np.arange(len(tr)), sites[tr], scheme, n_splits, seed=100 + rep)[0]
                    itr, iva = tr[inner_tr_pos], tr[inner_va_pos]
                    scores = []
                    for cfg in cfgs:
                        P = prep_fold(data, itr, iva, cfg)
                        scores.append(fit_eval("direct", P, cfg, sites[iva], rep)["mrr"])
                    best = cfgs[int(np.argmax(scores))]
                    for label, cfg in (("selected", best), ("default", default_cfg)):
                        k = (tag, variant, scheme, rep, fold, 1.0, cfg_id(cfg) + "_" + label)
                        if cache.has(k):
                            continue
                        P = prep_fold(data, tr, te, cfg)
                        row = _row(tag, variant, scheme, rep, fold, 1.0, cfg, "direct", len(tr), fit_eval("direct", P, cfg, sites[te], rep),
                                   extra={"role": label, "best_inner_mrr": float(max(scores))})
                        row["cfg_id"] = cfg_id(cfg) + "_" + label
                        cache.add(row)
                cache.save()
            print(f"  {tag}: {variant} / {scheme} done ({(time.time() - t0) / 60:.1f} min elapsed)", flush=True)


# ----------------------------------------------------------------------------- fair comparison: every method tuned the same way
def run_nested_methods(cache, data_by_variant, sites, schemes, methods, cfgs, n_repeats, n_splits=5, tag="fair"):
    """For every variant / scheme / fold: inside the training set, score each config for EACH method on a held-out part,
    let each method pick its own best config (by MRR), retrain on the whole training set, and score the test fold.
    Also scores a shuffled-pairing control for direct alignment with its selected config."""
    t0 = time.time()
    for variant, data in data_by_variant.items():
        for scheme in schemes:
            for rep in range(n_repeats):
                for fold, (tr, te) in enumerate(_splits(len(sites), sites, scheme, rep, n_splits)):
                    if any(r["tag"] == tag and r["variant"] == variant and r["scheme"] == scheme and r["repeat"] == rep
                           and r["fold"] == fold and r.get("role") == "control" for r in cache.rows):
                        continue
                    ipos_tr, ipos_va = A.make_splits(np.arange(len(tr)), sites[tr], scheme, n_splits, seed=100 + rep)[0]
                    itr, iva = tr[ipos_tr], tr[ipos_va]
                    inner = {m: [] for m in methods}
                    for cfg in cfgs:
                        P = prep_fold(data, itr, iva, cfg)
                        for m in methods:
                            inner[m].append(fit_eval(m, P, cfg, sites[iva], rep)["mrr"])
                    final_preps, chosen = {}, {}
                    for m in methods:
                        j = int(np.argmax(inner[m]))
                        chosen[m] = cfgs[j]
                        cid = cfg_id(cfgs[j])
                        if cid not in final_preps:
                            final_preps[cid] = prep_fold(data, tr, te, cfgs[j])
                        row = _row(tag, variant, scheme, rep, fold, 1.0, cfgs[j], m, len(tr),
                                   fit_eval(m, final_preps[cid], cfgs[j], sites[te], rep),
                                   extra={"role": "selected", "best_inner_mrr": float(max(inner[m]))})
                        row["cfg_id"] = cid + "_" + m
                        cache.add(row)
                    if "direct" in chosen:
                        cfg = chosen["direct"]
                        row = _row(tag, variant, scheme, rep, fold, 1.0, cfg, "direct_shuffled_control", len(tr),
                                   fit_eval("direct", final_preps[cfg_id(cfg)], cfg, sites[te], rep, shuffle=True),
                                   extra={"role": "control"})
                        row["cfg_id"] = cfg_id(cfg) + "_control"
                        cache.add(row)
                cache.save()
            print(f"  {tag}: {variant} / {scheme} done ({(time.time() - t0) / 60:.1f} min elapsed)", flush=True)


# ----------------------------------------------------------------------------- any pair of modalities
def prep_pair(xa, xb, tr, te, cfg, top_a=None, top_b=None):
    ra = A.Reducer(cfg["n_pca"], top_a).fit(xa[tr])
    rb = A.Reducer(cfg["n_pca"], top_b).fit(xb[tr])
    return dict(a_tr=ra.transform(xa[tr]), a_te=ra.transform(xa[te]), b_tr=rb.transform(xb[tr]), b_te=rb.transform(xb[te]))


def fit_eval_pair(P, cfg, s_te, seed, method="direct", shuffle=False):
    b_tr = P["b_tr"]
    if shuffle:
        b_tr = b_tr[np.random.default_rng(seed).permutation(len(b_tr))]
    if method == "direct":
        ha, hb = A.train_direct(P["a_tr"], b_tr, dim=cfg["dim"], epochs=cfg["epochs"], lr=cfg["lr"], wd=cfg["wd"],
                                hidden=None, dropout=cfg["dropout"], seed=seed)
        S = A.embed(ha, P["a_te"]) @ A.embed(hb, P["b_te"]).T
    elif method == "cca":
        S = A.cca_similarity(P["a_tr"], P["b_tr"], P["a_te"], P["b_te"], cfg["cca_comp"])
    else:
        raise ValueError(method)
    return A.retrieval_metrics(S, s_te)


def run_pairs(cache, mods, top_var, pairs, schemes, cfgs, n_repeats, n_splits=5, min_patients=60, tag="pair"):
    """Direct alignment between every listed pair of modalities (mods: name -> patients x features DataFrame).
    Per pair, the patients are those that have both modalities. Settings (PCA size, site centering) are chosen by nested
    selection exactly as in run_nested; CCA and a shuffled-pairing control use the selected settings."""
    t0 = time.time()
    for a, b in pairs:
        name = f"{a}|{b}"
        common = sorted(set(mods[a].index) & set(mods[b].index))
        if len(common) < min_patients:
            print(f"  skipping {name}: only {len(common)} patients with both")
            continue
        sites = np.array([p[5:7] for p in common])
        xa, xb = mods[a].loc[common].to_numpy(np.float64), mods[b].loc[common].to_numpy(np.float64)
        xac, xbc = site_center(xa, sites), site_center(xb, sites)
        for scheme in schemes:
            for rep in range(n_repeats):
                for fold, (tr, te) in enumerate(_splits(len(common), sites, scheme, rep, n_splits)):
                    if any(r["tag"] == tag and r["variant"] == name and r["scheme"] == scheme and r["repeat"] == rep
                           and r["fold"] == fold and r.get("role") == "control" for r in cache.rows):
                        continue
                    ipos_tr, ipos_va = A.make_splits(np.arange(len(tr)), sites[tr], scheme, n_splits, seed=100 + rep)[0]
                    itr, iva = tr[ipos_tr], tr[ipos_va]

                    def get(cfg, tr_, te_):
                        return prep_pair(xac if cfg["center"] else xa, xbc if cfg["center"] else xb, tr_, te_, cfg,
                                         top_var.get(a), top_var.get(b))
                    scores = [fit_eval_pair(get(cfg, itr, iva), cfg, sites[iva], rep)["mrr"] for cfg in cfgs]
                    best = cfgs[int(np.argmax(scores))]
                    P = get(best, tr, te)
                    meta = dict(n_patients=len(common), pair_a=a, pair_b=b, best_inner_mrr=float(max(scores)))
                    for m, shuf, role in (("direct", False, "selected"), ("direct_shuffled_control", True, "control"), ("cca", False, "cca")):
                        row = _row(tag, name, scheme, rep, fold, 1.0, best, m, len(tr),
                                   fit_eval_pair(P, best, sites[te], rep, "cca" if m == "cca" else "direct", shuf),
                                   extra=dict(meta, role=role))
                        row["cfg_id"] = cfg_id(best) + "_" + m
                        cache.add(row)
                cache.save()
        print(f"  {tag}: {name} done ({len(common)} patients; {(time.time() - t0) / 60:.1f} min elapsed)", flush=True)


# ----------------------------------------------------------------------------- Part 3 of notebook 04 (checks added after review)
def pair_similarity(P, cfg, seed, method="direct", shuffle=False):
    """Test-by-test similarity matrix (rows: modality A test patients, columns: modality B) for one pair and one fold."""
    b_tr = P["b_tr"]
    if shuffle:
        b_tr = b_tr[np.random.default_rng(seed).permutation(len(b_tr))]
    if method == "direct":
        ha, hb = A.train_direct(P["a_tr"], b_tr, dim=cfg["dim"], epochs=cfg["epochs"], lr=cfg["lr"], wd=cfg["wd"], hidden=None,
                                dropout=cfg["dropout"], seed=seed)
        return A.embed(ha, P["a_te"]) @ A.embed(hb, P["b_te"]).T
    if method == "cca":
        return A.cca_similarity(P["a_tr"], P["b_tr"], P["a_te"], P["b_te"], cfg["cca_comp"])
    raise ValueError(method)


def _pair_inputs(mods, a, b, min_patients):
    common = sorted(set(mods[a].index) & set(mods[b].index))
    if len(common) < min_patients:
        return None
    sites = np.array([p[5:7] for p in common])
    xa, xb = mods[a].loc[common].to_numpy(np.float64), mods[b].loc[common].to_numpy(np.float64)
    return common, sites, xa, xb, site_center(xa, sites), site_center(xb, sites)


def run_pairs_fair(cache, mods, top_var, pairs, schemes, cfgs, reps, n_splits=5, min_patients=60, tag="pair3", strata_fn=None):
    """Part 2 of notebook 04 redone so that CCA is tuned like direct alignment. For every pair, split and fold: an inner search (as in
    run_pairs) picks the best config for direct alignment AND, separately, for CCA (both by validation MRR); each is retrained and scored
    on the test fold, with a shuffled-pairing control for direct. `reps` = split seeds (use fresh ones). strata_fn(ids) -> {name: labels}
    adds, for the selected direct model, the retrieval restricted to candidates of the same stratum (columns <name>_within_top1 / _chance)."""
    t0 = time.time()
    for a, b in pairs:
        name = f"{a}|{b}"
        inp = _pair_inputs(mods, a, b, min_patients)
        if inp is None:
            print(f"  skipping {name}: fewer than {min_patients} patients with both")
            continue
        common, sites, xa, xb, xac, xbc = inp
        strata = strata_fn(common) if strata_fn else {}
        for scheme in schemes:
            for rep in reps:
                for fold, (tr, te) in enumerate(_splits(len(common), sites, scheme, rep, n_splits)):
                    if any(r["tag"] == tag and r["variant"] == name and r["scheme"] == scheme and r["repeat"] == rep
                           and r["fold"] == fold and r.get("role") == "control" for r in cache.rows):
                        continue
                    ipos_tr, ipos_va = A.make_splits(np.arange(len(tr)), sites[tr], scheme, n_splits, seed=100 + rep)[0]
                    itr, iva = tr[ipos_tr], tr[ipos_va]

                    def get(cfg, tr_, te_):
                        return prep_pair(xac if cfg["center"] else xa, xbc if cfg["center"] else xb, tr_, te_, cfg, top_var.get(a), top_var.get(b))
                    best, best_mrr = {}, {}
                    for method in ("direct", "cca"):
                        scores = [fit_eval_pair(get(cfg, itr, iva), cfg, sites[iva], rep, method)["mrr"] for cfg in cfgs]
                        best[method], best_mrr[method] = cfgs[int(np.argmax(scores))], float(max(scores))
                    meta = dict(n_patients=len(common), pair_a=a, pair_b=b)
                    for method, role, shuf in (("direct", "selected_direct", False), ("cca", "selected_cca", False), ("direct", "control", True)):
                        cfg = best["cca"] if role == "selected_cca" else best["direct"]
                        S = pair_similarity(get(cfg, tr, te), cfg, rep, method, shuf)
                        extra = dict(meta, role=role, best_inner_mrr=best_mrr[method if not shuf else "direct"])
                        if role == "selected_direct":
                            for sn, lab in strata.items():
                                m2 = A.retrieval_metrics(S, np.asarray(lab)[te])
                                extra[f"{sn}_within_top1"], extra[f"{sn}_within_chance"] = m2["within_group_top1"], m2["within_group_chance"]
                        row = _row(tag, name, scheme, rep, fold, 1.0, cfg, "direct_shuffled_control" if shuf else method, len(tr),
                                   A.retrieval_metrics(S, sites[te]), extra=extra)
                        row["cfg_id"] = cfg_id(cfg) + "_" + role
                        cache.add(row)
                cache.save()
        print(f"  {tag}: {name} done ({len(common)} patients; {(time.time() - t0) / 60:.1f} min elapsed)", flush=True)


def run_pairs_fixed(cache, mods, top_var, pairs, schemes, cfg, reps, n_splits=5, min_patients=40, tag="pairfix"):
    """Direct alignment, CCA and a shuffled-pairing control with ONE fixed config (no inner search): for small patient numbers, where an
    inner validation set of a handful of patients would make the selection noise."""
    t0 = time.time()
    for a, b in pairs:
        name = f"{a}|{b}"
        inp = _pair_inputs(mods, a, b, min_patients)
        if inp is None:
            print(f"  skipping {name}: fewer than {min_patients} patients with both")
            continue
        common, sites, xa, xb, xac, xbc = inp
        for scheme in schemes:
            for rep in reps:
                for fold, (tr, te) in enumerate(_splits(len(common), sites, scheme, rep, n_splits)):
                    if cache.has((tag, name, scheme, rep, fold, 1.0, cfg_id(cfg) + "_control")):
                        continue
                    P = prep_pair(xac if cfg["center"] else xa, xbc if cfg["center"] else xb, tr, te, cfg, top_var.get(a), top_var.get(b))
                    for method, role, shuf in (("direct", "direct", False), ("cca", "cca", False), ("direct", "control", True)):
                        S = pair_similarity(P, cfg, rep, method, shuf)
                        row = _row(tag, name, scheme, rep, fold, 1.0, cfg, "direct_shuffled_control" if shuf else method, len(tr),
                                   A.retrieval_metrics(S, sites[te]), extra=dict(n_patients=len(common), pair_a=a, pair_b=b, role=role))
                        row["cfg_id"] = cfg_id(cfg) + "_" + role
                        cache.add(row)
                cache.save()
        print(f"  {tag}: {name} done ({len(common)} patients; {(time.time() - t0) / 60:.1f} min elapsed)", flush=True)


def run_pair_curve(cache, mods, top_var, pairs, schemes, fracs, reps, cfg, n_splits=5, min_patients=60, tag="pair_curve"):
    """Learning curve per pair: direct alignment with ONE config on a fraction of each fold's training patients, scored on the whole test fold."""
    t0 = time.time()
    for a, b in pairs:
        name = f"{a}|{b}"
        inp = _pair_inputs(mods, a, b, min_patients)
        if inp is None:
            print(f"  skipping {name}: fewer than {min_patients} patients with both")
            continue
        common, sites, xa, xb, xac, xbc = inp
        for scheme in schemes:
            for rep in reps:
                for fold, (tr, te) in enumerate(_splits(len(common), sites, scheme, rep, n_splits)):
                    for frac in fracs:
                        if cache.has((tag, name, scheme, rep, fold, frac, cfg_id(cfg))):
                            continue
                        sub = np.random.default_rng([rep, fold]).permutation(tr)[: max(20, int(round(frac * len(tr))))]
                        P = prep_pair(xac if cfg["center"] else xa, xbc if cfg["center"] else xb, sub, te, cfg, top_var.get(a), top_var.get(b))
                        S = pair_similarity(P, cfg, rep, "direct")
                        cache.add(_row(tag, name, scheme, rep, fold, frac, cfg, "direct", len(sub), A.retrieval_metrics(S, sites[te]),
                                       extra=dict(n_patients=len(common), pair_a=a, pair_b=b, role="curve")))
                cache.save()
        print(f"  {tag}: {name} done ({len(common)} patients; {(time.time() - t0) / 60:.1f} min elapsed)", flush=True)


# ----------------------------------------------------------------------------- summaries for Part 3
def pairs_overview(df, tag="pair3"):
    """One row per pair: patients, chance top-5, and top-5 of the selected direct model, the independently tuned CCA and the shuffled control
    on random and held-out-site splits, with lifts over chance (lift = top-5 / chance top-5; its ceiling is 1 / chance)."""
    d = df[(df.tag == tag) & df.role.isin(["selected_direct", "selected_cca", "direct", "cca", "control"])].copy()
    d["role"] = d.role.replace({"selected_direct": "direct", "selected_cca": "cca"})
    g = d.groupby(["variant", "scheme", "role"]).agg(top5=("top5", "mean"), top1=("top1", "mean"), chance=("chance_top5", "mean"),
                                                   chance1=("chance_top1", "mean"), n=("n_patients", "first")).reset_index()
    out = pd.DataFrame(index=sorted(g.variant.unique()))
    out["patients"] = g.groupby("variant").n.first()
    out["chance_top5"] = g.groupby("variant").chance.mean().round(3)
    for sc, ab in (("random", "rand"), ("site", "site")):
        for role in ("direct", "cca", "control"):
            s = g[(g.scheme == sc) & (g.role == role)].set_index("variant").top5
            out[f"{ab}_{role}"] = s.round(3)
        out[f"{ab}_lift"] = (out[f"{ab}_direct"] / out.chance_top5).round(2)
    out["rand_top1"] = g[(g.scheme == "random") & (g.role == "direct")].set_index("variant").top1.round(3)
    return out.sort_values("rand_lift", ascending=False)


def direct_vs_cca(df, tag="pair3", rule_gain=0.03, rule_share=0.8):
    """Per pair and split type, paired by fold: direct minus the independently tuned CCA (top-5). 'direct' / 'cca' if the mean difference is at
    least `rule_gain` and the winner is better in at least `rule_share` of the folds, else 'tie'."""
    d = df[(df.tag == tag) & df.role.isin(["selected_direct", "selected_cca", "direct", "cca"])].copy()
    d["role"] = d.role.replace({"selected_direct": "direct", "selected_cca": "cca"})
    piv = d.pivot_table(index=["variant", "scheme", "repeat", "fold"], columns="role", values="top5")
    rows = []
    for (v, sc), g in piv.groupby(level=["variant", "scheme"]):
        diff = (g["direct"] - g["cca"]).dropna()
        better = (diff > 0).mean()
        verdict = "direct" if diff.mean() >= rule_gain and better >= rule_share else "cca" if -diff.mean() >= rule_gain and (1 - better) >= rule_share else "tie"
        rows.append(dict(pair=v, scheme=sc, direct=round(g["direct"].mean(), 3), cca=round(g["cca"].mean(), 3), mean_diff=round(diff.mean(), 3),
                         folds_direct_better=f"{int((diff > 0).sum())}/{len(diff)}", fold_sd=round(diff.std(), 3), verdict=verdict))
    return pd.DataFrame(rows)


def lifts_two_runs(df_a, df_b, tag_a="pair", tag_b="pair3", role_a="selected", role_b="selected_direct"):
    """Top-5 lift per pair and split type in two independent runs (different split seeds), side by side: how much do the lifts move?"""
    def lifts(df, tag, role):
        d = df[(df.tag == tag) & (df.role == role)]
        g = d.groupby(["variant", "scheme"]).agg(top5=("top5", "mean"), chance=("chance_top5", "mean"))
        return (g.top5 / g.chance).rename("lift")
    a, b = lifts(df_a, tag_a, role_a), lifts(df_b, tag_b, role_b)
    m = pd.concat([a.rename("lift_run1"), b.rename("lift_run2")], axis=1).dropna()
    m["diff"] = (m.lift_run2 - m.lift_run1).round(2)
    return m.round(2)


def site_diagnostics(df, tag="pair3", scheme="random"):
    """For the selected direct model: top-1 lift, how often the top match comes from the query's own site (against chance), accuracy among
    same-site candidates only (against chance), and the shuffled control against chance. The plain same-site share rises with accuracy
    (a correct match is always same-site), so `same_site_rate_among_wrong` removes the correct matches: among WRONG top-1 matches, how often
    is the candidate from the query's own site, to be compared with `same_site_chance` (about the share of candidates from that site);
    `wrong_vs_chance` near 1 means no residual site shortcut in the errors."""
    d = df[(df.tag == tag) & (df.scheme == scheme)]
    sel = d[d.role.isin(["selected_direct", "direct"])].groupby("variant").agg(
        top1=("top1", "mean"), chance_top1=("chance_top1", "mean"), same_site_top1=("same_group_top1", "mean"),
        same_site_chance=("same_group_chance", "mean"), within_site_top1=("within_group_top1", "mean"),
        within_site_chance=("within_group_chance", "mean"))
    wrong_rate = (sel.same_site_top1 - sel.top1) / (1 - sel.top1)        # a CORRECT top-1 match is same-site by definition, so remove those
    out = pd.DataFrame({"top1_lift": sel.top1 / sel.chance_top1, "same_site_share_vs_chance": sel.same_site_top1 / sel.same_site_chance,
                        "same_site_rate_among_wrong": wrong_rate, "wrong_vs_chance": wrong_rate / sel.same_site_chance,
                        "within_site_top1": sel.within_site_top1, "within_site_chance": sel.within_site_chance,
                        "within_site_lift": sel.within_site_top1 / sel.within_site_chance})
    ctl = d[d.role == "control"].groupby("variant").agg(control_top5=("top5", "mean"), chance_top5=("chance_top5", "mean"))
    out["control_top5"], out["chance_top5"] = ctl.control_top5, ctl.chance_top5
    out["control_above_chance_by_0.03"] = out.control_top5 > out.chance_top5 + 0.03
    return out.round(3).sort_values("top1_lift", ascending=False)


def strata_table(df, names, tag="pair3", scheme="random", min_ratio=3.0, min_top1_lift=5.0):
    """Retrieval restricted to candidates of the same stratum (for example the same histologic subtype). All candidates then share the
    label, so a model that only knows the patient group scores 1x its chance; `<name>_within_ratio` = within-stratum top-1 over its
    chance says how many times better than that the pair finds the individual patient. A pair `survives` if its overall top-1 lift is at
    least `min_top1_lift` (otherwise 'too weak to judge') and the ratio is at least `min_ratio` in every stratum; else 'group-driven'.
    `<name>_retained` (ratio / overall top-1 lift) is kept for reference only: it is 1 for a model at chance and about the stratum's
    share of the pool (1/3 for tertiles) for perfect retrieval, so it must not be read as 'higher is better'."""
    d = df[(df.tag == tag) & (df.scheme == scheme) & df.role.isin(["selected_direct"])]
    g = d.groupby("variant")
    out = pd.DataFrame({"top1_lift": (g.top1.mean() / g.chance_top1.mean())})
    ratios = []
    for n in names:
        if f"{n}_within_top1" in d:
            out[f"{n}_within_ratio"] = g[f"{n}_within_top1"].mean() / g[f"{n}_within_chance"].mean()
            out[f"{n}_retained"] = out[f"{n}_within_ratio"] / out.top1_lift
            ratios.append(f"{n}_within_ratio")
    if ratios:
        out["min_within_ratio"] = out[ratios].min(axis=1)
        out["verdict"] = np.where(out.top1_lift < min_top1_lift, "too weak to judge",
                                  np.where(out.min_within_ratio >= min_ratio, "survives", "group-driven"))
    return out.round(2).sort_values("top1_lift", ascending=False)


def hub_table(overview):
    """Descriptive: per modality, the number of patients and its lifts over all pairs it takes part in (from pairs_overview)."""
    rows = []
    mods = sorted({m for p in overview.index for m in p.split("|")})
    for m in mods:
        sub = overview[[m in p.split("|") for p in overview.index]]
        rows.append(dict(modality=m, n_pairs=len(sub), mean_patients=round(sub.patients.mean()), mean_rand_lift=round(sub.rand_lift.mean(), 2),
                         mean_site_lift=round(sub.site_lift.mean(), 2), pairs_with_lift_5_plus=int((sub.rand_lift >= 5).sum())))
    return pd.DataFrame(rows).sort_values("mean_rand_lift", ascending=False)


def pair_curve_table(df, tag="pair_curve", last_gain=0.02, share=0.6, saturated=0.95):
    """Per pair and split type: top-5 at each fraction of the training patients, the gain from 75 to 100 percent paired by fold, and flags:
    still_rising (gain >= last_gain and positive in >= share of folds) or saturated (top-5 at 100 percent >= `saturated`)."""
    d = df[df.tag == tag]
    piv = d.pivot_table(index=["variant", "scheme", "repeat", "fold"], columns="frac", values="top5")
    rows = []
    for (v, sc), g in piv.groupby(level=["variant", "scheme"]):
        gain = (g[1.0] - g[0.75]).dropna()
        r = {"pair": v, "scheme": sc}
        r.update({f"top5_at_{int(f * 100)}": round(g[f].mean(), 3) for f in sorted(g.columns)})
        r.update(gain_75_to_100=round(gain.mean(), 3), folds_up=f"{int((gain > 0).sum())}/{len(gain)}",
                 still_rising=bool(gain.mean() >= last_gain and (gain > 0).mean() >= share), saturated=bool(g[1.0].mean() >= saturated))
        rows.append(r)
    return pd.DataFrame(rows)


def wrong_match_site_rate(df, tag="confirm"):
    """From existing rows (no retraining): same-site rate among WRONG top-1 matches against its chance, per variant / split / config.
    A correct top-1 match is same-site by definition, so the plain same-site share rises with accuracy; among the errors, a rate near the
    chance rate means the model is not leaning on the hospital."""
    d = df[(df.tag == tag) & (df.method == "direct")]
    g = d.groupby(["variant", "scheme", "cfg_id"])[["top1", "same_group_top1", "same_group_chance"]].mean()
    g["same_site_rate_among_wrong"] = (g.same_group_top1 - g.top1) / (1 - g.top1)
    g["chance"] = g.same_group_chance
    g["wrong_vs_chance"] = g.same_site_rate_among_wrong / g.chance
    return g[["top1", "same_site_rate_among_wrong", "chance", "wrong_vs_chance"]].round(3)
