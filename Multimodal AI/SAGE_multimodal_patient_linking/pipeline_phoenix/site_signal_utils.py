"""Helpers for notebook 19: how much of the slide embedding is hospital (or scanner) signal, and what removes it.

Everything here works on patient-level or slide-level embedding matrices that already exist; nothing needs a GPU.
Arms compared (all fitted so that held-out patients never influence what is learned from labels):
  raw      the slide embedding as it is
  center   subtract each hospital's own mean (what the pipeline does today; needs the hospital and its other patients)
  combat   ComBat (location AND scale per hospital, empirical-Bayes shrinkage; same requirement as centering)
  filter   drop principal components that mostly encode the hospital and carry little within-hospital tissue signal
           (learned on training patients only; at inference it needs no hospital label)
"""
from pathlib import Path
import re

import numpy as np
import pandas as pd

# ----------------------------------------------------------------------------- slide header properties (scanner, protocol)
PROP_KEYS = {
    "vendor": "openslide.vendor",
    "scanscope_id": "aperio.ScanScope ID",
    "app_mag": "aperio.AppMag",
    "mpp": "aperio.MPP",
    "scan_date": "aperio.Date",
    "exposure_time": "aperio.Exposure Time",
    "gamma": "aperio.Gamma",
}


def read_slide_properties(paths, open_slide):
    """One row per slide with the header fields that identify the scanner and the scan protocol. A field the file does not
    store is left empty. `open_slide` is wsi_utils.open_slide (kept as an argument so this module imports without openslide)."""
    rows = []
    for p in paths:
        row = {"slide_id": Path(p).stem}
        try:
            s = open_slide(p)
            pr = s.properties
            for name, key in PROP_KEYS.items():
                row[name] = pr.get(key)
            desc = pr.get("aperio.ImageDescription") or pr.get("tiff.ImageDescription") or ""
            m = re.search(r"Aperio Image Library v([\w.]+)", desc)
            row["aperio_version"] = m.group(1) if m else None
            m = re.search(r"\bQ\s*=\s*(\d+)", desc)
            row["jpeg_q"] = m.group(1) if m else None
            row["n_levels"] = s.level_count
            row["level0_w"], row["level0_h"] = s.dimensions
            row["aperio_keys"] = ";".join(sorted(k for k in pr.keys() if k.startswith("aperio.")))
            s.close()
        except Exception as e:
            row["error"] = str(e)[:100]
        rows.append(row)
    return pd.DataFrame(rows)


def clean_labels(values, min_n):
    """String labels with every class that has fewer than min_n members (and every missing value) replaced by None."""
    s = pd.Series(values, dtype="object").where(lambda x: pd.notna(x) & (x.astype(str) != "") & (x.astype(str) != "None"))
    counts = s.value_counts()
    small = counts[counts < min_n].index
    s = s.where(~s.isin(small))
    return np.array([None if pd.isna(v) else str(v) for v in s], dtype=object)


# ----------------------------------------------------------------------------- basic corrections
def unit(X):
    X = np.asarray(X, np.float64)
    return X / np.clip(np.linalg.norm(X, axis=1, keepdims=True), 1e-10, None)


def site_center(X, groups, min_n=5):
    """Subtract each group's mean (groups with at least min_n rows); the same rule as tuning_utils.site_center."""
    X = np.asarray(X, np.float64).copy()
    groups = np.asarray(groups)
    for g in np.unique(groups):
        m = groups == g
        if m.sum() >= min_n:
            X[m] -= X[m].mean(0)
    return X


def combat(X, batch, covars=None):
    """Parametric empirical-Bayes ComBat (Johnson, Li and Rabinovic 2007), rows = samples, columns = features.

    Each feature is modelled as an overall level + optional protected covariates + a batch shift + a batch scale. The batch shift
    and scale are estimated per batch and feature, shrunk toward the average over features (the empirical-Bayes step, so a small
    batch does not get a wild estimate), then removed. `covars` (n x c numeric, no intercept) are kept, not removed.
    Every batch needs at least 2 samples."""
    X = np.asarray(X, np.float64)
    batch = np.asarray(batch)
    n, p = X.shape
    levels = np.unique(batch)
    nb = len(levels)
    bidx = [np.where(batch == b)[0] for b in levels]
    if min(len(i) for i in bidx) < 2:
        raise ValueError("every batch needs at least 2 samples")
    B = np.zeros((n, nb))
    for j, idx in enumerate(bidx):
        B[idx, j] = 1.0
    D = B if covars is None else np.hstack([B, np.asarray(covars, np.float64)])
    n_i = B.sum(0)

    beta = np.linalg.lstsq(D, X, rcond=None)[0]                           # (nb + c, p)
    grand = (n_i / n) @ beta[:nb]                                         # overall level per feature
    resid = X - D @ beta
    var_pooled = np.maximum((resid ** 2).mean(0), 1e-12)
    stand_mean = np.tile(grand, (n, 1))
    if covars is not None:
        stand_mean = stand_mean + np.asarray(covars, np.float64) @ beta[nb:]
    Z = (X - stand_mean) / np.sqrt(var_pooled)

    gamma_hat = np.vstack([Z[idx].mean(0) for idx in bidx])               # (nb, p) batch shifts
    delta_hat = np.vstack([Z[idx].var(0, ddof=1) for idx in bidx])        # (nb, p) batch variances
    gamma_bar, t2 = gamma_hat.mean(1), gamma_hat.var(1, ddof=1)
    m, s2 = delta_hat.mean(1), np.maximum(delta_hat.var(1, ddof=1), 1e-12)
    a_prior = (2 * s2 + m ** 2) / s2
    b_prior = (m * s2 + m ** 3) / s2

    out = np.empty_like(X)
    for j, idx in enumerate(bidx):
        g_hat, d_hat, ni = gamma_hat[j], np.maximum(delta_hat[j], 1e-12), len(idx)
        g_old, d_old = g_hat.copy(), d_hat.copy()
        for _ in range(500):
            g_new = (t2[j] * ni * g_hat + d_old * gamma_bar[j]) / (t2[j] * ni + d_old)
            sum2 = ((Z[idx] - g_new) ** 2).sum(0)
            d_new = (0.5 * sum2 + b_prior[j]) / (ni / 2.0 + a_prior[j] - 1.0)
            change = max(np.max(np.abs(g_new - g_old) / np.maximum(np.abs(g_old), 1e-8)),
                         np.max(np.abs(d_new - d_old) / np.maximum(np.abs(d_old), 1e-8)))
            g_old, d_old = g_new, d_new
            if change < 1e-4:
                break
        out[idx] = (Z[idx] - g_old) / np.sqrt(d_old) * np.sqrt(var_pooled) + stand_mean[idx]
    return out


# ----------------------------------------------------------------------------- the filter: drop hospital-heavy components
class HospitalShareFilter:
    """Learned on training patients; applied to slide embeddings that were already reduced to principal-component scores Z.

    For every component j, two shares of its TOTAL variance:
      hospital share  eta2_j = between-hospital variance / total variance
      tissue share    T_j = (1 - eta2_j) x R2_j, where R2_j is how well the same patient's gene-expression vector predicts component j
                      WITHIN hospitals (both sides centered by hospital, out-of-fold ridge, negative R2 set to 0). A scanner effect has no
                      counterpart in the patient's RNA; tissue structure usually does.
    A component is dropped when its hospital share beats the 95th percentile of what shuffled hospital labels give AND its hospital
    share is larger than its tissue share. No threshold is tuned afterwards. transform() needs no hospital label.
    (A first version compared R2 alone with its median over components; the check on synthetic data showed that this keeps hospital-heavy
    components, because R2 is measured against the within-hospital variance only, and the median is 0 when many components tie.)"""

    def __init__(self, n_perm=200, share_q=95.0, n_gene_pc=64, top_var=2000, min_n=5, inner_folds=5,
                 alphas=(1.0, 10.0, 100.0, 1000.0), seed=0):
        self.n_perm, self.share_q, self.n_gene_pc, self.top_var = n_perm, share_q, n_gene_pc, top_var
        self.min_n, self.inner_folds, self.alphas, self.seed = min_n, inner_folds, alphas, seed

    @staticmethod
    def _eta2(Z, groups):
        total = ((Z - Z.mean(0)) ** 2).sum(0)
        between = np.zeros(Z.shape[1])
        for g in np.unique(groups):
            m = groups == g
            between += m.sum() * (Z[m].mean(0) - Z.mean(0)) ** 2
        return between / np.maximum(total, 1e-12)

    def fit(self, Z, sites, G):
        from sklearn.decomposition import PCA
        from sklearn.linear_model import RidgeCV
        from sklearn.model_selection import KFold, cross_val_predict
        from sklearn.preprocessing import StandardScaler
        Z = np.asarray(Z, np.float64)
        sites = np.asarray(sites)
        rng = np.random.default_rng(self.seed)

        self.eta2_ = self._eta2(Z, sites)
        null = np.concatenate([self._eta2(Z, rng.permutation(sites)) for _ in range(self.n_perm)])
        self.threshold_ = float(np.percentile(null, self.share_q))

        Gc = site_center(np.asarray(G, np.float64), sites, self.min_n)
        cols = np.argsort(-Gc.var(0))[: self.top_var]
        Gs = StandardScaler().fit_transform(Gc[:, cols])
        P = PCA(n_components=min(self.n_gene_pc, Gs.shape[0] - 1, Gs.shape[1]), random_state=0).fit_transform(Gs)
        Zc = site_center(Z, sites, self.min_n)
        cv = KFold(self.inner_folds, shuffle=True, random_state=self.seed)
        pred = cross_val_predict(RidgeCV(alphas=self.alphas, alpha_per_target=True), P, Zc, cv=cv)
        ss_res = ((Zc - pred) ** 2).sum(0)
        ss_tot = ((Zc - Zc.mean(0)) ** 2).sum(0)
        self.r2_within_ = np.clip(1.0 - ss_res / np.maximum(ss_tot, 1e-12), 0.0, None)
        self.tissue_ = (1.0 - self.eta2_) * self.r2_within_

        drop = (self.eta2_ > self.threshold_) & (self.eta2_ > self.tissue_)
        if drop.all():
            drop[np.argmax(self.tissue_)] = False
        self.keep_ = ~drop
        return self

    def transform(self, Z):
        return np.asarray(Z)[:, self.keep_]


# ----------------------------------------------------------------------------- arms: one function per way of preparing the slide embedding
def _subtract_stored_means(Xtr, Xte, labels_tr, labels_te, min_n=5):
    """Scanner (or hospital) means learned on the TRAINING rows only and subtracted from both sets; a held-out row whose label was not
    seen in training (or has fewer than min_n training rows) gets the overall training mean subtracted instead."""
    gm = Xtr.mean(0)
    means = {}
    for g in np.unique(labels_tr):
        m = labels_tr == g
        if m.sum() >= min_n:
            means[g] = Xtr[m].mean(0)
    sub = lambda X, lab: X - np.stack([means.get(g, gm) for g in lab])
    return sub(Xtr, labels_tr), sub(Xte, labels_te)


def make_arm(arm, X, sites, gene=None, n_pca=64, filter_kw=None, scanner=None):
    """Return fn(train_idx, test_idx) -> (Z_train, Z_test) for the patient-by-embedding matrix X.
    center and combat are applied to all patients up front (they use each patient's hospital, as the pipeline's centering does);
    center_scanner and combat_scanner do the same with the scanner as the batch; center_scanner_stored learns each scanner's mean on the
    training patients only and applies it to held-out patients (needs only the held-out patient's scanner, no other patients of its hospital).
    The PCA reduction (n_pca whitened components, as in the pipeline) and the filter are always fitted on the training patients."""
    from sklearn.decomposition import PCA
    from sklearn.preprocessing import StandardScaler
    sites = np.asarray(sites)
    if scanner is not None:
        scanner = np.asarray(scanner, dtype=object).astype(str)
    if arm == "center":
        X = site_center(X, sites)
    elif arm == "combat":
        X = combat(X, sites)
    elif arm == "center_scanner":
        X = site_center(X, scanner)
    elif arm == "combat_scanner":
        X = combat(X, scanner)
    elif arm not in ("raw", "filter", "center_scanner_stored"):
        raise ValueError(arm)
    if arm.endswith("scanner") or arm == "center_scanner_stored":
        if scanner is None:
            raise ValueError("scanner labels are needed for " + arm)
    X = np.asarray(X, np.float64)

    def fn(tr, te):
        Xtr, Xte = X[tr], X[te]
        if arm == "center_scanner_stored":
            Xtr, Xte = _subtract_stored_means(Xtr, Xte, scanner[tr], scanner[te])
        sc = StandardScaler().fit(Xtr)
        pca = PCA(n_components=min(n_pca, len(tr) - 1, X.shape[1]), whiten=True, random_state=0).fit(sc.transform(Xtr))
        Ztr, Zte = pca.transform(sc.transform(Xtr)), pca.transform(sc.transform(Xte))
        if arm == "filter":
            flt = HospitalShareFilter(**(filter_kw or {})).fit(Ztr, sites[tr], gene[tr])
            fn.last_filter = flt
            return flt.transform(Ztr), flt.transform(Zte)
        return Ztr, Zte
    fn.last_filter = None
    return fn


def fold_representations(arm_fn, folds):
    return [(tr, te) + tuple(arm_fn(tr, te)) for tr, te in folds]


# ----------------------------------------------------------------------------- measurements
def _probe():
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    return make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=2000))


def probe_balanced_accuracy(reps, y):
    """Linear probe trained on the training patients' vectors of each fold, scored on the held-out patients of that fold, pooled.
    Rows whose label is missing (None) are ignored. Chance = 1 / number of classes."""
    from sklearn.metrics import balanced_accuracy_score
    y = np.asarray(y, dtype=object)
    pred, true = [], []
    for tr, te, Ztr, Zte in reps:
        ok_tr, ok_te = np.array([v is not None for v in y[tr]]), np.array([v is not None for v in y[te]])
        if ok_te.sum() == 0 or len(set(y[tr][ok_tr])) < 2:
            continue
        clf = _probe().fit(unit(Ztr[ok_tr]), y[tr][ok_tr].astype(str))
        pred.append(clf.predict(unit(Zte[ok_te])))
        true.append(y[te][ok_te].astype(str))
    pred, true = np.concatenate(pred), np.concatenate(true)
    n_cls = len({v for v in y if v is not None})
    return {"balanced_acc": float(balanced_accuracy_score(true, pred)), "chance": 1.0 / n_cls, "n_classes": n_cls, "n": int(len(true))}


def topk_same_label(reps, y, k=5):
    """Inside each held-out pool: the share of a patient's k nearest neighbours (cosine) that carry the same label, against the
    share chance gives for that pool. ratio = share / chance (the D1 bar of notebook 17 is 1.5)."""
    y = np.asarray(y, dtype=object)
    num = den = chance_sum = 0.0
    for tr, te, Ztr, Zte in reps:
        ok = np.array([v is not None for v in y[te]])
        if ok.sum() < k + 2:
            continue
        Z, lab = unit(Zte[ok]), y[te][ok].astype(str)
        S = Z @ Z.T
        np.fill_diagonal(S, -np.inf)
        nb = np.argsort(-S, axis=1)[:, :k]
        same = (lab[nb] == lab[:, None]).mean(1)
        n = len(lab)
        chance = np.array([((lab == lab[i]).sum() - 1) / (n - 1) for i in range(n)])
        num += same.sum(); chance_sum += chance.sum(); den += n
    return {"same_share": num / den, "chance": chance_sum / den, "ratio": (num / den) / (chance_sum / den), "n": int(den)}


def biology_auc(reps, Y, names):
    """Cross-site AUC of a linear probe for each explicit feature (trained on the training hospitals' vectors, scored on the held-out
    hospitals' vectors, pooled over folds). Y: (n_patients, n_features) with 1/0/NaN."""
    from sklearn.metrics import roc_auc_score
    Y = np.asarray(Y, float)
    out = {}
    for j, name in enumerate(names):
        p_all, y_all = [], []
        for tr, te, Ztr, Zte in reps:
            ok_tr, ok_te = ~np.isnan(Y[tr, j]), ~np.isnan(Y[te, j])
            if ok_te.sum() == 0 or len(set(Y[tr, j][ok_tr])) < 2:
                continue
            clf = _probe().fit(unit(Ztr[ok_tr]), Y[tr, j][ok_tr].astype(int))
            p_all.append(clf.predict_proba(unit(Zte[ok_te]))[:, 1]); y_all.append(Y[te, j][ok_te])
        y_all = np.concatenate(y_all)
        out[name] = float(roc_auc_score(y_all, np.concatenate(p_all))) if len(set(y_all)) == 2 else np.nan
    return pd.Series(out)


# ----------------------------------------------------------------------------- scanner versus hospital (slide level)
def conditional_probes(X, hospital, scanner, patient, min_n=6, n_splits=3, seed=0):
    """Is the signal the hospital or the scanner? Hospital probe inside each single scanner, and scanner probe inside each single
    hospital (slides of the same patient stay together in a fold). If a hospital can still be told apart among slides that came from
    one scanner, the signal is not only the scanner, and the other way round."""
    from sklearn.metrics import balanced_accuracy_score
    from sklearn.model_selection import StratifiedGroupKFold
    X = unit(np.asarray(X, np.float64))
    hospital, scanner, patient = (np.asarray(a, dtype=object) for a in (hospital, scanner, patient))
    rows = []

    def run(mask, labels, kind, stratum):
        idx = np.where(mask)[0]
        lab = labels[idx].astype(str)
        vals, cnt = np.unique(lab, return_counts=True)
        keep = np.isin(lab, vals[cnt >= min_n])
        idx, lab = idx[keep], lab[keep]
        if len(set(lab)) < 2:
            return
        grp = patient[idx].astype(str)
        pred = np.empty(len(idx), dtype=object)
        try:
            for tr, te in StratifiedGroupKFold(n_splits, shuffle=True, random_state=seed).split(X[idx], lab, grp):
                pred[te] = _probe().fit(X[idx][tr], lab[tr]).predict(X[idx][te])
        except ValueError:
            return
        ok = pred != None  # noqa: E711
        rows.append(dict(probe=kind, within=stratum, n_classes=len(set(lab)), n_slides=int(len(idx)),
                         balanced_acc=float(balanced_accuracy_score(lab[ok], pred[ok].astype(str))), chance=1.0 / len(set(lab))))

    has_s = np.array([v is not None for v in scanner])
    has_h = np.array([v is not None for v in hospital])
    for s in sorted({v for v in scanner if v is not None}):
        run((scanner == s) & has_h, hospital, "hospital", f"scanner {s}")
    for h in sorted({v for v in hospital if v is not None}):
        run((hospital == h) & has_s, scanner, "scanner", f"hospital {h}")
    return pd.DataFrame(rows)
