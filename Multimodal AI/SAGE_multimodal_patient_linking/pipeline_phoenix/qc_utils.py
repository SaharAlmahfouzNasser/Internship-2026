"""Robustness checks for the slide embeddings of notebook 01 (its Part E). Pure numpy / scikit-learn / h5py, no GPU.

Why these checks exist. Part D of notebook 01 reports same-patient retrieval, site predictability, papillary AUC and a split-half
reliability for every encoder. Four of those numbers can look better than they are:
  - same-patient retrieval: two slides of one patient were stained and scanned together, so part of the retrieval is site and stain similarity;
  - split-half reliability: all slide vectors share a large common component, so two halves of a slide are similar to each other, and so
    is any pair of slides; without a between-slide baseline the number says little;
  - papillary AUC: the label is partly tied to the hospital, so an AUC at the site-only baseline cannot show that morphology is kept;
  - every number is a point estimate.
The functions below add the missing controls: cosine distributions by group (raw and with the shared mean removed), retrieval with the
shared mean removed, with site centering and with candidates limited to the same site, retrieval of a slide's other half among many
slides, a site-held-out and a within-site version of the papillary check, patient-level bootstrap intervals, the effect of the tile cap,
and a provenance record.
"""
import hashlib
import math
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, roc_auc_score
from sklearn.model_selection import GroupKFold, StratifiedKFold, cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


# ----------------------------------------------------------------------------- basics
def l2n(x):
    x = np.asarray(x, np.float64)
    return x / np.clip(np.linalg.norm(x, axis=1, keepdims=True), 1e-10, None)


def prepare(E, sites=None, how="raw", min_site_n=5):
    """Row-normalized embeddings after an optional correction: 'raw'; 'mean_removed' (subtract the mean vector over all slides);
    'site_centered' (subtract each site's own mean, for sites with at least `min_site_n` slides, else the overall mean)."""
    E = np.asarray(E, np.float64)
    if how == "raw":
        return l2n(E)
    if how == "mean_removed":
        return l2n(E - E.mean(0))
    if how == "site_centered":
        sites = np.asarray(sites)
        out = E - E.mean(0)
        for s in np.unique(sites):
            m = sites == s
            if m.sum() >= min_site_n:
                out[m] = E[m] - E[m].mean(0)
        return l2n(out)
    raise ValueError(how)


# ----------------------------------------------------------------------------- cosine by group
def cosine_by_group(E, patients, sites, halves=None, n_pairs=20000, seed=0):
    """Cosine similarity of pairs of slide vectors in four groups, raw and with the shared mean removed.
    Groups: two halves of one slide (if `halves=(A, B)` is given: matched rows), two different slides of one patient,
    different patients at the same site, different sites. The last two are random samples of `n_pairs` pairs."""
    E = np.asarray(E, np.float64)
    patients, sites = np.asarray(patients), np.asarray(sites)
    n = len(E)
    rng = np.random.default_rng(seed)
    mu = E.mean(0)
    raw, ctr = l2n(E), l2n(E - mu)
    groups = {}
    ii, jj = np.where(np.triu(patients[:, None] == patients[None, :], 1))
    groups["two slides of one patient"] = (ii, jj)
    a, b = rng.integers(0, n, 8 * n_pairs), rng.integers(0, n, 8 * n_pairs)
    same_site = (sites[a] == sites[b]) & (patients[a] != patients[b])
    diff_site = sites[a] != sites[b]
    groups["different patients, same site"] = (a[same_site][:n_pairs], b[same_site][:n_pairs])
    groups["different sites"] = (a[diff_site][:n_pairs], b[diff_site][:n_pairs])
    rows = []

    def summarize(name, c_raw, c_ctr):
        q = lambda x: np.percentile(x, [5, 50, 95])
        rows.append(dict(group=name, n_pairs=len(c_raw), raw_median=np.median(c_raw), raw_p5=q(c_raw)[0], raw_p95=q(c_raw)[2],
                         centered_median=np.median(c_ctr), centered_p5=q(c_ctr)[0], centered_p95=q(c_ctr)[2]))
    if halves is not None:
        A, B = (np.asarray(h, np.float64) for h in halves)
        summarize("two halves of one slide", (l2n(A) * l2n(B)).sum(1), (l2n(A - mu) * l2n(B - mu)).sum(1))
    for name, (i, j) in groups.items():
        summarize(name, (raw[i] * raw[j]).sum(1), (ctr[i] * ctr[j]).sum(1))
    order = ["two halves of one slide", "two slides of one patient", "different patients, same site", "different sites"]
    return pd.DataFrame(rows).set_index("group").reindex([g for g in order if g in {r["group"] for r in rows}])


# ----------------------------------------------------------------------------- same-patient retrieval with controls
def _chance_topk(n_cand, n_partner, k):
    if n_cand - n_partner < 1:
        return float("nan")
    return 1.0 - math.comb(n_cand - n_partner, k) / math.comb(n_cand, k) if n_cand >= k else 1.0


def partner_ranks(E, patients, sites, pool="all"):
    """For every slide whose patient has another slide: the rank of the best-ranked partner among the candidates.
    pool='all': every other slide; pool='same_site': only the other slides from the query's own site (so the site cannot help).
    Returns a DataFrame with one row per query: patient, rank, n_candidates, n_partners, chance_top1, chance_top5."""
    E = l2n(E)
    S = E @ E.T
    patients, sites = np.asarray(patients), np.asarray(sites)
    rows = []
    for i in range(len(E)):
        partners = (patients == patients[i]) & (np.arange(len(E)) != i)
        cand = (np.arange(len(E)) != i)
        if pool == "same_site":
            cand &= sites == sites[i]
        if partners.sum() == 0 or (cand & partners).sum() == 0:
            continue
        n_c, n_p = int(cand.sum()), int((cand & partners).sum())
        if n_c - n_p < 1:                                  # nothing but partners to rank
            continue
        best = S[i, cand & partners].max()
        rank = 1 + int((S[i, cand & ~partners] > best).sum())
        rows.append(dict(patient=patients[i], rank=rank, n_candidates=n_c, n_partners=n_p,
                         chance_top1=_chance_topk(n_c, n_p, 1), chance_top5=_chance_topk(n_c, n_p, 5)))
    return pd.DataFrame(rows)


def retrieval_controls(E, patients, sites, ks=(1, 5)):
    """Same-patient retrieval under the conditions that separate patient identity from site and shared-mean effects.
    Rows: embedding correction (raw, mean removed, site centered) x candidate pool (all slides, same site only)."""
    out = []
    for how in ("raw", "mean_removed", "site_centered"):
        P = prepare(E, sites, how)
        for pool in ("all", "same_site"):
            r = partner_ranks(P, patients, sites, pool)
            row = dict(correction=how, candidates=pool, n_queries=len(r))
            for k in ks:
                row[f"top{k}"] = float((r["rank"] <= k).mean())
                row[f"chance_top{k}"] = float(r[f"chance_top{k}"].mean())
            out.append(row)
    return pd.DataFrame(out)


# ----------------------------------------------------------------------------- half-slide retrieval
def half_means(feats, rng):
    """Mean of each of two random halves of one slide's tile features (n_tiles x d)."""
    feats = np.asarray(feats, np.float32)
    perm = rng.permutation(len(feats))
    h = len(feats) // 2
    return feats[perm[:h]].mean(0), feats[perm[h:]].mean(0)


def half_retrieval(A, B, ks=(1, 5)):
    """Rows of A and B are the two halves of the same slides. For each half in A, rank the other halves B: is the matching half first?
    Chance is k / n. Reported raw and with the shared mean (over all halves) removed."""
    A, B = np.asarray(A, np.float64), np.asarray(B, np.float64)
    mu = np.vstack([A, B]).mean(0)
    out = []
    for how, (a, b) in (("raw", (A, B)), ("mean_removed", (A - mu, B - mu))):
        S = l2n(a) @ l2n(b).T
        rank = 1 + (S > np.diag(S)[:, None]).sum(1)
        row = dict(correction=how, n_slides=len(A))
        for k in ks:
            row[f"top{k}"] = float((rank <= k).mean())
            row[f"chance_top{k}"] = k / len(A)
        out.append(row)
    return pd.DataFrame(out)


# ----------------------------------------------------------------------------- morphology check without the site shortcut
def _clf(C=0.1):
    return make_pipeline(StandardScaler(), LogisticRegression(C=C, max_iter=3000))


def morphology_checks(PE, labels, sites, n_splits=5, seed=0, min_site_pairs=1):
    """Three views of 'does the patient vector predict a binary label' (e.g. papillary vs not):
      auc_random_cv        stratified random cross-validation (what Part D reports; the site can help);
      auc_site_held_out    whole sites held out together (the site cannot help; sites differ in label rate, so this can be harder);
      auc_within_site      the random-CV predictions scored only among patients of the same site, then averaged over sites weighted by
                           the number of positive-negative pairs (the between-site label rate is removed).
    PE: patients x d; labels 0/1; sites per patient."""
    X, y, s = l2n(PE), np.asarray(labels).astype(int), np.asarray(sites)
    p_rand = cross_val_predict(_clf(), X, y, cv=StratifiedKFold(n_splits, shuffle=True, random_state=seed), method="predict_proba")[:, 1]
    rng = np.random.default_rng(seed)
    key = {u: rng.random() for u in np.unique(s)}
    groups = np.array([key[v] for v in s])
    p_site = np.zeros(len(y))
    fold_aucs = []
    for tr, te in GroupKFold(n_splits).split(X, y, groups):
        m = _clf().fit(X[tr], y[tr])
        p_site[te] = m.predict_proba(X[te])[:, 1]
        if len(np.unique(y[te])) == 2:
            fold_aucs.append(roc_auc_score(y[te], p_site[te]))
    num = den = 0.0
    used = 0
    for u in np.unique(s):
        m = s == u
        npos, nneg = int(y[m].sum()), int((1 - y[m]).sum())
        if npos >= 1 and nneg >= 1 and npos * nneg >= min_site_pairs:
            num += roc_auc_score(y[m], p_rand[m]) * npos * nneg
            den += npos * nneg
            used += 1
    return dict(auc_random_cv=float(roc_auc_score(y, p_rand)), auc_site_held_out=float(roc_auc_score(y, p_site)),
                auc_site_held_out_fold_mean=float(np.mean(fold_aucs)) if fold_aucs else float("nan"),
                auc_within_site=float(num / den) if den else float("nan"), n_sites_within=used, n=int(len(y)),
                _p_random=p_rand, _p_site_held_out=p_site)


# ----------------------------------------------------------------------------- bootstrap intervals (resampling patients)
def bootstrap(units, stat, B=1000, seed=0):
    """units: a list of per-patient items; stat(list_of_items) -> float. Returns (estimate, low, high) with a 95% percentile interval."""
    rng = np.random.default_rng(seed)
    n = len(units)
    est = stat(units)
    vals = []
    for _ in range(B):
        idx = rng.integers(0, n, n)
        try:
            vals.append(stat([units[i] for i in idx]))
        except Exception:
            continue
    lo, hi = np.nanpercentile(vals, [2.5, 97.5])
    return float(est), float(lo), float(hi)


def site_predictions(PE, sites, n_splits=5, seed=0):
    """Cross-validated predictions of the site from patient vectors (sites with at least n_splits patients), as in notebook 01 Part D."""
    X, s = l2n(PE), np.asarray(sites)
    vals, counts = np.unique(s, return_counts=True)
    keep = np.isin(s, vals[counts >= n_splits])
    pred = cross_val_predict(_clf(), X[keep], s[keep], cv=StratifiedKFold(n_splits, shuffle=True, random_state=seed))
    return np.where(keep)[0], s[keep], pred


def metrics_with_intervals(E, patients, sites, labels_by_patient, B=1000, seed=0):
    """All Part D metrics with 95% patient-level bootstrap intervals for one encoder.
    E: slide embeddings; patients/sites per slide; labels_by_patient: Series (patient -> 0/1/NaN)."""
    E = np.asarray(E)
    patients, sites = np.asarray(patients), np.asarray(sites)
    out = {}
    r = partner_ranks(E, patients, sites, "all")
    for k in (1, 5):
        units = [g["rank"].to_numpy() for _, g in r.groupby("patient")]
        out[f"same_patient_top{k}"] = bootstrap(units, lambda u, k=k: float(np.mean(np.concatenate(u) <= k)), B, seed)
    pids = np.array(sorted(set(patients)))
    PE = np.vstack([E[patients == p].mean(0) for p in pids])
    psite = np.array([sites[patients == p][0] for p in pids])
    idx, ytrue, ypred = site_predictions(PE, psite, seed=seed)
    units = list(zip(ytrue, ypred))
    out["site_balanced_accuracy"] = bootstrap(units, lambda u: balanced_accuracy_score([a for a, _ in u], [b for _, b in u]), B, seed)
    lab = labels_by_patient.reindex(pids)
    ok = lab.notna().to_numpy()
    mc = morphology_checks(PE[ok], lab[ok].to_numpy(), psite[ok], seed=seed)
    y = lab[ok].to_numpy().astype(int)
    for name, key in (("papillary_auc_random_cv", "_p_random"), ("papillary_auc_site_held_out", "_p_site_held_out")):
        units = list(zip(y, mc[key]))
        out[name] = bootstrap(units, lambda u: roc_auc_score([a for a, _ in u], [b for _, b in u]), B, seed)
    out["papillary_auc_within_site"] = (mc["auc_within_site"], float("nan"), float("nan"))
    return pd.DataFrame(out, index=["estimate", "ci_low", "ci_high"]).T


# ----------------------------------------------------------------------------- the 20,000-tile cap and tile counts
def saturation_curve(feats, sizes=(250, 500, 1000, 2000, 5000, 10000), n_rep=3, seed=0):
    """Cosine between the mean of n randomly chosen tiles and the mean of all tiles of the slide: does the slide vector stop changing
    well before the 20,000-tile cap? Returns {n: median cosine over repetitions} for the sizes that fit."""
    feats = np.asarray(feats, np.float32)
    full = feats.mean(0)
    rng = np.random.default_rng(seed)
    out = {}
    for n in sizes:
        if n >= len(feats):
            continue
        cs = []
        for _ in range(n_rep):
            m = feats[rng.choice(len(feats), n, replace=False)].mean(0)
            cs.append(float(m @ full / (np.linalg.norm(m) * np.linalg.norm(full))))
        out[n] = float(np.median(cs))
    return out


def tile_count_outliers(counts, low_quantile=0.05, absolute_low=2000):
    """Slides with few tiles (a small specimen, or a tissue mask that missed tissue). counts: Series slide_id -> tiles in the full tiling."""
    thr = max(absolute_low, float(counts.quantile(low_quantile)))
    return counts[counts < thr].sort_values()


# ----------------------------------------------------------------------------- provenance
def hf_snapshots(hf_home, repo_ids):
    """Snapshot (commit) folders of Hugging Face repos found in the local cache: exact model versions that were used."""
    out = {}
    for rid in repo_ids:
        d = Path(hf_home) / "hub" / f"models--{rid.replace('/', '--')}" / "snapshots"
        out[rid] = sorted(p.name for p in d.iterdir()) if d.exists() else []
    return out


def package_versions(names=("torch", "torchvision", "timm", "transformers", "h5py", "openslide-python", "numpy", "scikit-learn", "pandas", "scipy")):
    from importlib import metadata
    out = {}
    for n in names:
        try:
            out[n] = metadata.version(n)
        except Exception:
            out[n] = None
    return out


def provenance_record(full_dir, slides, settings, hf_home=None, extra=None):
    """A JSON-able record of how the embeddings in `full_dir` were made: settings, package versions, model versions, files and a hash of the slide list."""
    ids = sorted(slides["slide_id"].tolist())
    rec = {
        "created": time.strftime("%Y-%m-%d %H:%M:%S"),
        "slide_list_sha256": hashlib.sha256("\n".join(ids).encode()).hexdigest(),
        "n_slides": len(ids), "n_patients": int(slides["patient"].nunique()),
        "settings": settings,
        "packages": package_versions(),
        "models": {"uni": "MahmoodLab/UNI", "uni2h": "MahmoodLab/UNI2-h", "conch": "MahmoodLab/conch (conch_ViT-B-16)", "keep": "Astaxanthin/KEEP"},
    }
    if hf_home is not None:
        rec["hf_snapshots"] = hf_snapshots(hf_home, ["MahmoodLab/UNI", "MahmoodLab/UNI2-h", "MahmoodLab/conch", "Astaxanthin/KEEP"])
    files = {}
    for f in sorted(Path(full_dir).glob("slide_embeddings_*.npy")):
        files[f.name] = {"shape": list(np.load(f, mmap_mode="r").shape), "bytes": f.stat().st_size}
    rec["files"] = files
    if extra:
        rec.update(extra)
    return rec
