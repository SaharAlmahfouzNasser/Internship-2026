"""Slide-level pooling variants for notebook 12: is a richer summary of a slide's tile features better than the plain mean for
aligning slides with gene expression?

Notebook 01 pools each slide's tile features by their mean (the standard simple baseline). A mean erases how much the tiles vary within a
slide, and bulk gene expression is a mixture over the whole tumor, so the spread of tile features might carry information the mean lacks.
Variants computed here from the saved tile feature files (no GPU, no re-encoding):
  mean      the plain mean (recomputed here; it must match the saved slide embedding)
  meanstd   the mean and the per-feature standard deviation across tiles, concatenated (the pre-specified primary variant)
  max       the per-feature maximum over tiles (sensitive to outlier tiles such as pen marks or blur; descriptive only)
  q90       the per-feature 90th percentile over tiles (a more stable cousin of max; descriptive only)
The primary comparison, fixed before running, is meanstd against mean in the gene-to-slide alignment of notebook 04's protocol; the
others are reported but not used to choose.
"""
import time
from pathlib import Path

import numpy as np
import safe_io as SIO
import pandas as pd

import unpaired_utils as U

VARIANTS = ("mean", "meanstd", "max", "q90")


def pool_stats(X):
    """Per-feature summaries of one slide's tile features (n_tiles x d), as float32 arrays."""
    X = np.asarray(X, np.float32)
    return {"mean": X.mean(0), "std": X.std(0), "max": X.max(0), "q90": np.quantile(X, 0.9, axis=0).astype(np.float32)}


def compute_pooled(full_dir, enc, key, slide_ids, cache_dir, log=print, every=50):
    """Read each slide's tile features once and save its summaries to a per-slide cache file (resumable). Returns {stat: array in slide_ids order}."""
    import h5py
    cache = Path(cache_dir) / f"{enc}_{key}"
    cache.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    for i, sid in enumerate(slide_ids):
        f = cache / f"{sid}.npz"
        if f.exists():
            continue
        with h5py.File(Path(full_dir) / "features" / enc / f"{sid}.h5", "r") as h:
            X = h[key][:].astype(np.float32)
        np.savez(f, **pool_stats(X))
        if (i + 1) % every == 0:
            log(f"  {enc}/{key}: {i + 1}/{len(slide_ids)} slides, {(time.time() - t0) / 60:.1f} min")
    out = {s: [] for s in ("mean", "std", "max", "q90")}
    for sid in slide_ids:
        z = np.load(cache / f"{sid}.npz")
        for s in out:
            out[s].append(z[s])
    return {s: np.vstack(v) for s, v in out.items()}


def variant_matrix(stats, variant):
    """The slide x feature matrix of one variant from the summaries returned by compute_pooled."""
    if variant == "meanstd":
        return np.hstack([stats["mean"], stats["std"]])
    return stats[variant]


def to_patients(M, slide_ids, slides_meta):
    """Average slide vectors per patient (as every later notebook does): DataFrame patients x features."""
    patient = slides_meta.loc[list(slide_ids), "patient"].values
    return pd.DataFrame(M, index=list(slide_ids)).groupby(patient).mean()


def site_center(X, sites, min_n=5):
    """Subtract each site's mean (sites with at least min_n patients); unsupervised, as in notebooks 04 and 07."""
    X = np.asarray(X, np.float64).copy()
    sites = np.asarray(sites)
    for s in np.unique(sites):
        m = sites == s
        if m.sum() >= min_n:
            X[m] -= X[m].mean(0)
    return X


def alignment_test(gene, variants, schemes=("random", "site"), n_repeats=2, n_splits=5, seeds=(0, 1), n_pca=64, top_var_gene=2000,
                   cfg=None, out_path=None, shuffled_control=("mean",), log=print):
    """Direct gene-to-slide alignment (the contrastive heads of notebooks 02 to 04, fixed settings, no tuning) for several versions of
    the slide vector on IDENTICAL folds. gene: patients x genes DataFrame; variants: name -> patients x features DataFrame.
    Per fold: both modalities are site-centred, reduced by PCA (fitted on the training patients, whitened as in the earlier notebooks),
    two linear heads are trained with the symmetric contrastive loss, and the test patients are scored by top-1/5 retrieval (both
    directions averaged), lift and FOSCTTM. A shuffled-pairing control is run for the variants in `shuffled_control`.
    Rows are appended to `out_path` (CSV) after every fold and finished folds are skipped on a rerun."""
    import alignment_utils as A          # needs torch; imported here so the rest of the module works without it
    cfg = {**dict(dim=64, epochs=300, lr=1e-3, wd=1e-2, dropout=0.2), **(cfg or {})}
    out_path = Path(out_path) if out_path else None
    rows = pd.read_csv(out_path).to_dict("records") if out_path and out_path.exists() else []
    done = {r["key"] for r in rows}
    common = sorted(set(gene.index).intersection(*[set(v.index) for v in variants.values()]))
    sites = np.array([p[5:7] for p in common])
    xg = site_center(gene.loc[common].to_numpy(np.float64), sites)
    xs = {k: site_center(v.loc[common].to_numpy(np.float64), sites) for k, v in variants.items()}
    t0 = time.time()
    for scheme in schemes:
        for rep in range(n_repeats):
            for fold, (tr, te) in enumerate(U.make_splits(sites, scheme, n_splits, seed=rep)):
                base = f"{scheme}|{rep}|{fold}"
                if f"{base}|DONE" in done:
                    continue
                new = []
                for name, X in xs.items():
                    P = U.reduce_pair(xg, X, tr, te, n_pca, top_var_gene, None, True)
                    for seed in seeds:
                        for shuf in ([False, True] if name in shuffled_control else [False]):
                            b_tr = P["b_tr"][np.random.default_rng(seed).permutation(len(tr))] if shuf else P["b_tr"]
                            ha, hb = A.train_direct(P["a_tr"], b_tr, dim=cfg["dim"], epochs=cfg["epochs"], lr=cfg["lr"], wd=cfg["wd"],
                                                    hidden=None, dropout=cfg["dropout"], seed=seed)
                            S = A.embed(ha, P["a_te"]) @ A.embed(hb, P["b_te"]).T
                            new.append(dict(key=f"{base}|{name}|{seed}|{int(shuf)}", scheme=scheme, rep=rep, fold=fold, variant=name,
                                            seed=seed, shuffled=shuf, n_train=len(tr), n_test=len(te), **U.retrieval_scores(S)))
                rows.extend(new)
                rows.append(dict(key=f"{base}|DONE", variant="DONE"))
                done |= {r["key"] for r in new} | {f"{base}|DONE"}
                if out_path:
                    SIO.write_csv(pd.DataFrame(rows), out_path)
                log(f"  {base} done ({(time.time() - t0) / 60:.1f} min elapsed)")
    return pd.DataFrame(rows)


def contrasts(df, reference="mean", primary="meanstd", rule_gain=0.03, rule_fold_share=0.8):
    """Fold-paired comparison of every variant with the reference (top-5 and lift, mean over seeds within a fold): mean difference,
    folds in which the variant is better, fold spread; per split scheme. Also applies the pre-specified rule to the primary variant:
    adopt only if the mean held-out-site top-5 gain is at least `rule_gain` AND the variant is better in at least `rule_fold_share` of the folds."""
    d = df[(df.variant != "DONE") & (~df.shuffled.astype(bool))]
    pf = d.groupby(["scheme", "rep", "fold", "variant"])[["top5", "lift5", "top1", "foscttm"]].mean().reset_index()
    rows = []
    for scheme, g in pf.groupby("scheme"):
        piv = g.pivot_table(index=["rep", "fold"], columns="variant", values="top5")
        for v in piv.columns:
            if v == reference:
                continue
            diff = (piv[v] - piv[reference]).dropna()
            rows.append(dict(scheme=scheme, variant=v, reference_top5=round(piv[reference].mean(), 3), variant_top5=round(piv[v].mean(), 3),
                             mean_diff=round(diff.mean(), 3), folds_better=f"{int((diff > 0).sum())}/{len(diff)}", fold_sd=round(diff.std(), 3)))
    tab = pd.DataFrame(rows)
    verdict = None
    if not tab.empty and primary in set(tab.variant):
        piv = pf[pf.scheme == "site"].pivot_table(index=["rep", "fold"], columns="variant", values="top5")
        diff = (piv[primary] - piv[reference]).dropna()
        verdict = dict(primary=primary, site_mean_gain=float(diff.mean()), site_folds_better=int((diff > 0).sum()), n_folds=int(len(diff)),
                       adopt=bool(diff.mean() >= rule_gain and (diff > 0).mean() >= rule_fold_share))
    return tab, verdict
