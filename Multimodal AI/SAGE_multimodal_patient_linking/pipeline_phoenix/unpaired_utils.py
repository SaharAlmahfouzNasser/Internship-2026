"""Helpers for notebook 11: does the unpaired aligner of Schnaus et al. ("Shared Geometry As A Rosetta Stone", arXiv 2610.09411)
work on TCGA-BLCA, and how does it compare with our paired alignment when the number of known pairs is small?

The aligner (Wasserstein Procrustes with a coarse geometric initialization) finds ONE orthogonal map W from modality X to modality Y
using only two unpaired sets of embeddings:
  1. Initialization: repeatedly (S times) draw a batch from each set, cluster each into C groups (k-means), match the clusters by the
     permutation that maximizes their centered linear kernel alignment (a quadratic assignment problem), and average the matched
     cluster cross-covariances into M. Pseudo-pairs come from a Hungarian assignment on the scores X M Y^T.
  2. W = polar(X^T T Y) from the pseudo-pairs, then R rounds of: assign (Hungarian on X_B W Y_B^T) and update W (Procrustes).
  Known pairs, when given, enter the matching objective as a linear term and the Procrustes steps as extra rows.
Both sides are centered (own mean) and scaled to unit length first; the smaller space maps into the larger.

This is our own numpy/scipy implementation of the paper's Algorithms 1 and 2 (the official code, MIT licence, is at
github.com/dominik-schnaus/unpaired-rosetta and needs a different environment). Differences from the paper: the quadratic assignment
over cluster centres is solved with scipy's FAQ solver from several random starts (plus a 2-swap local search when pairs are given)
instead of MPOpt, which gives the same optimum for the small cluster counts used here but is not identical. Everything else follows
the paper's algorithm and default hyperparameters (C=30, S=30, R=100; b is capped at the number of samples).

Scores: top-k retrieval among held-out patients (both directions averaged, lift = top-5 / chance) and FOSCTTM, the paper's metric
(average fraction of candidates closer to the query than its true partner; 0.5 is random, 0 is perfect).
"""
from pathlib import Path
import time

import numpy as np
import safe_io as SIO
import pandas as pd
from scipy.optimize import linear_sum_assignment, quadratic_assignment
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.model_selection import GroupKFold, KFold
from sklearn.preprocessing import StandardScaler


# ----------------------------------------------------------------------------- small helpers
def _unit(X):
    return X / np.clip(np.linalg.norm(X, axis=1, keepdims=True), 1e-10, None)


def polar(M):
    """Polar factor U V^T of M = U S V^T (the closest semi-orthogonal matrix)."""
    U, _, Vt = np.linalg.svd(M, full_matrices=False)
    return U @ Vt


def random_orthogonal(d_in, d_out, seed):
    Q, _ = np.linalg.qr(np.random.default_rng(seed).normal(size=(max(d_in, d_out), min(d_in, d_out))))
    Q = Q[:, : min(d_in, d_out)]
    return Q if d_in >= d_out else Q.T                 # (d_in x d_out), semi-orthogonal


def _hsic_unbiased(K, L):
    n = K.shape[0]
    K, L = K.copy(), L.copy()
    np.fill_diagonal(K, 0.0)
    np.fill_diagonal(L, 0.0)
    sK, sL = K.sum(1), L.sum(1)
    return (np.sum(K * L) + K.sum() * L.sum() / ((n - 1) * (n - 2)) - 2.0 / (n - 2) * sK @ sL) / (n * (n - 3))


def linear_cka(X, Y, unbiased=True):
    """Linear centered kernel alignment between two sets of embeddings of the SAME samples (1 = identical geometry).
    The paper uses it to predict whether unpaired alignment can work (it needs matched samples, so it is a diagnostic only)."""
    X, Y = X - X.mean(0), Y - Y.mean(0)
    K, L = X @ X.T, Y @ Y.T
    if unbiased:
        h = _hsic_unbiased
    else:
        n = len(K)
        H = np.eye(n) - np.ones((n, n)) / n
        h = lambda a, b: np.trace(a @ H @ b @ H) / (n - 1) ** 2
    return float(h(K, L) / np.sqrt(h(K, K) * h(L, L)))


def foscttm(S):
    """S[i, j] = similarity of query i (modality A) to candidate j (modality B); the true partner is j == i. Fraction of candidates
    that look closer to the query than its true partner (ties count half), averaged over both directions. 0.5 is random."""
    def one(M):
        d = np.diag(M)[:, None]
        n = len(M)
        closer = (M > d).sum(1) + 0.5 * ((M == d).sum(1) - 1)
        return float(np.mean(closer / (n - 1)))
    return 0.5 * (one(S) + one(S.T))


def retrieval_scores(S):
    """Top-1/5/10 (both directions averaged), mean reciprocal rank, FOSCTTM, chance and lift for a test-fold similarity matrix."""
    n = len(S)
    out = {"n": n}
    ranks = []
    for M in (S, S.T):
        d = np.diag(M)[:, None]
        ranks.append((M > d).sum(1) + 1)               # rank of the true partner (ties favour the partner, as in the other notebooks)
    for k in (1, 5, 10):
        out[f"top{k}"] = float(np.mean([np.mean(r <= k) for r in ranks]))
    out["mrr"] = float(np.mean([np.mean(1.0 / r) for r in ranks]))
    out["foscttm"] = foscttm(S)
    out["chance_top5"] = 5.0 / n
    out["lift5"] = out["top5"] / out["chance_top5"]
    return out


# ----------------------------------------------------------------------------- the aligner
def _sinkhorn(P, iters=30):
    for _ in range(iters):
        P = P / P.sum(1, keepdims=True)
        P = P / P.sum(0, keepdims=True)
    return P


def qap_solve(K, L, lin=None, restarts=10, rng=None, sweeps=5):
    """Permutation `perm` (centre i of A matched to centre perm[i] of B) maximizing sum(K * L[perm][:, perm]) + 2 * sum(lin[i, perm[i]]).
    FAQ (scipy) from random doubly-stochastic starts; with a linear term, the best FAQ solutions are polished by 2-swap local search."""
    rng = np.random.default_rng() if rng is None else rng
    C = K.shape[0]
    idx = np.arange(C)

    def obj(p):
        v = float(np.sum(K * L[np.ix_(p, p)]))
        return v + (2.0 * float(lin[idx, p].sum()) if lin is not None else 0.0)

    cands = []
    for _ in range(restarts):
        P0 = _sinkhorn(rng.random((C, C)) + 0.1)
        res = quadratic_assignment(K, L, method="faq", options={"maximize": True, "P0": P0})
        cands.append(np.asarray(res.col_ind, dtype=int))
    best = max(cands, key=obj)
    if lin is not None:
        cur, cur_v = best.copy(), obj(best)
        for _ in range(sweeps):
            improved = False
            for i in range(C - 1):
                for j in range(i + 1, C):
                    cur[i], cur[j] = cur[j], cur[i]
                    v = obj(cur)
                    if v > cur_v + 1e-12:
                        cur_v, improved = v, True
                    else:
                        cur[i], cur[j] = cur[j], cur[i]
            if not improved:
                break
        best = cur
    return best


class WassersteinProcrustes:
    """Unpaired (or few-pair) orthogonal alignment of modality X to modality Y. See the module docstring."""

    def __init__(self, C=30, S=30, b=10_000, R=100, restarts=10, seed=0):
        self.C, self.S, self.b, self.R, self.restarts, self.seed = C, S, b, R, restarts, seed

    def fit(self, X, Y, Xp=None, Yp=None):
        X, Y = np.asarray(X, np.float64), np.asarray(Y, np.float64)
        self.mx, self.my = X.mean(0), Y.mean(0)
        Xn, Yn = _unit(X - self.mx), _unit(Y - self.my)
        if Xp is not None and len(Xp):
            Xpn, Ypn = _unit(np.asarray(Xp, np.float64) - self.mx), _unit(np.asarray(Yp, np.float64) - self.my)
        else:
            Xpn = Ypn = None
        self.rng = np.random.default_rng(self.seed)
        if Xn.shape[1] <= Yn.shape[1]:
            self.W = self._fit(Xn, Yn, Xpn, Ypn)
        else:                                          # the paper requires d_X <= d_Y: fit the other direction and transpose
            self.W = self._fit(Yn, Xn, Ypn, Xpn).T
        return self

    def _fit(self, X, Y, Xp, Yp):
        n, m = len(X), len(Y)
        b = min(self.b, n, m)
        C = max(2, min(self.C, b // 2))
        rng = self.rng
        M = np.zeros((X.shape[1], Y.shape[1]))
        for s in range(self.S):
            Xb, Yb = X[rng.choice(n, b, replace=False)], Y[rng.choice(m, b, replace=False)]
            A = KMeans(C, n_init=1, random_state=int(rng.integers(1 << 31))).fit(Xb).cluster_centers_
            B = KMeans(C, n_init=1, random_state=int(rng.integers(1 << 31))).fit(Yb).cluster_centers_
            if Xp is not None:
                Ab, Bb = np.vstack([A, Xp]), np.vstack([B, Yp])
                H = np.eye(len(Ab)) - 1.0 / len(Ab)
                Kt, Lt = H @ Ab @ Ab.T @ H, H @ Bb @ Bb.T @ H
                K11, L11 = Kt[:C, :C], Lt[:C, :C]
                lin = Kt[:C, C:] @ Lt[:C, C:].T
            else:
                H = np.eye(C) - 1.0 / C
                K11, L11, lin = H @ A @ A.T @ H, H @ B @ B.T @ H, None
            perm = qap_solve(K11, L11, lin, self.restarts, rng)
            M += A.T @ B[perm]
        M /= self.S * C
        # read-out: block-wise Hungarian matching of random blocks on the scores X M Y^T
        px, py = rng.permutation(n), rng.permutation(m)
        ix, iy = [], []
        for blk in range(int(np.ceil(min(n, m) / b))):
            xs, ys = px[blk * b:(blk + 1) * b], py[blk * b:(blk + 1) * b]
            size = min(len(xs), len(ys))
            xs, ys = xs[:size], ys[:size]
            r, c = linear_sum_assignment(-(X[xs] @ M @ Y[ys].T))
            ix.append(xs[r])
            iy.append(ys[c])
        ix, iy = np.concatenate(ix), np.concatenate(iy)
        N = X[ix].T @ Y[iy]
        if Xp is not None:
            N = N + (min(n, m) / len(Xp)) * Xp.T @ Yp
        W = polar(N)
        for _ in range(self.R):
            Xb, Yb = X[rng.choice(n, b, replace=False)], Y[rng.choice(m, b, replace=False)]
            r, c = linear_sum_assignment(-(Xb @ W @ Yb.T))
            N = Xb[r].T @ Yb[c]
            if Xp is not None:
                N = N + (b / len(Xp)) * Xp.T @ Yp
            W = polar(N)
        return W

    def similarity(self, X, Y):
        """Cosine similarity of the mapped X rows with the Y rows (rows are matched samples when scoring)."""
        return _unit(_unit(np.asarray(X, np.float64) - self.mx) @ self.W) @ _unit(np.asarray(Y, np.float64) - self.my).T


class PairedProcrustes:
    """The paired reference: the orthogonal map from known pairs, W = polar(X_p^T Y_p) (the paper's 'orthogonal' baseline).
    Centering uses the unlabeled training rows of each modality, as in the unpaired aligner."""

    def fit(self, Xp, Yp, X_unl, Y_unl):
        self.mx, self.my = np.mean(X_unl, 0), np.mean(Y_unl, 0)
        self.W = polar(_unit(Xp - self.mx).T @ _unit(Yp - self.my))
        return self

    def similarity(self, X, Y):
        return _unit(_unit(X - self.mx) @ self.W) @ _unit(Y - self.my).T


def random_map_similarity(Xtr, Ytr, Xte, Yte, seed=0):
    """Control: a random orthogonal map (should score at chance)."""
    mx, my = Xtr.mean(0), Ytr.mean(0)
    W = random_orthogonal(Xtr.shape[1], Ytr.shape[1], seed)
    return _unit(_unit(Xte - mx) @ W) @ _unit(Yte - my).T


# ----------------------------------------------------------------------------- features and splits
class Reducer2:
    """Optional top-variance filter, standardize, PCA, with `whiten` as a switch (alignment_utils.Reducer always whitens). Whitening gives
    every component unit variance, which flattens the geometry the unpaired aligner relies on, so the unpaired runs use whiten=False and
    the paired contrastive baseline keeps whiten=True (its setting in earlier notebooks). Fitted on training patients only."""

    def __init__(self, n_comp=64, top_var=None, whiten=False):
        self.n_comp, self.top_var, self.whiten = n_comp, top_var, whiten

    def fit(self, X):
        X = np.asarray(X, np.float64)
        self.cols = None
        if self.top_var and X.shape[1] > self.top_var:
            self.cols = np.argsort(-X.var(axis=0))[: self.top_var]
            X = X[:, self.cols]
        self.sc = StandardScaler().fit(X)
        Z = self.sc.transform(X)
        self.pca = PCA(n_components=min(self.n_comp, Z.shape[0] - 1, Z.shape[1]), whiten=self.whiten, random_state=0).fit(Z)
        return self

    def transform(self, X):
        X = np.asarray(X, np.float64)
        if self.cols is not None:
            X = X[:, self.cols]
        return self.pca.transform(self.sc.transform(X))


def make_splits(sites, scheme="random", n_splits=5, seed=0):
    """Same two schemes as alignment_utils.make_splits: shuffled K-fold, or whole tissue source sites held out together."""
    idx = np.arange(len(sites))
    if scheme == "random":
        return list(KFold(n_splits, shuffle=True, random_state=seed).split(idx))
    rng = np.random.default_rng(seed)
    key = {s: rng.random() for s in np.unique(sites)}
    return list(GroupKFold(n_splits).split(idx, groups=np.array([key[s] for s in sites])))


def reduce_pair(xa, xb, tr, te, n_pca, top_a, top_b, whiten):
    ra, rb = Reducer2(n_pca, top_a, whiten).fit(xa[tr]), Reducer2(n_pca, top_b, whiten).fit(xb[tr])
    return dict(a_tr=ra.transform(xa[tr]), a_te=ra.transform(xa[te]), b_tr=rb.transform(xb[tr]), b_te=rb.transform(xb[te]))


def cka_table(arr, mask, top_var, pairs, n_pca=64):
    """Diagnostic: unbiased linear CKA between the PCA-reduced (not whitened) embeddings of every pair, over all patients that have both."""
    rows = []
    for a, b in pairs:
        common = np.where(mask[a] & mask[b])[0]
        if len(common) < 30:
            continue
        ra, rb = Reducer2(n_pca, top_var.get(a)).fit(arr[a][common]), Reducer2(n_pca, top_var.get(b)).fit(arr[b][common])
        rows.append(dict(pair=f"{a}|{b}", n=len(common), cka=linear_cka(ra.transform(arr[a][common]), rb.transform(arr[b][common]))))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- the experiment
def run_gate(arr, mask, sites, top_var, pairs, schemes, n_repeats, n_splits, seeds, out_path, n_pca=64, C=30, C_sens=(10, 20),
             ks=(5, 10, 20, 50, 100), use_direct=True, direct_cfg=None, log=print):
    """Per pair, split and fold: random-map control; unpaired aligner (disjoint halves as in the paper, and all training patients with
    shuffled rows; whitened and not; cluster counts C and C_sens); unpaired + k known pairs; paired references with k pairs (orthogonal
    Procrustes, and our contrastive direct alignment). Every score is on the fold's held-out patients. Rows are appended to a CSV
    after each fold and finished folds are skipped on a rerun."""
    out_path = Path(out_path)
    rows = pd.read_csv(out_path).to_dict("records") if out_path.exists() else []
    done = {r["key"] for r in rows}
    cfg = dict(dim=64, epochs=300, lr=1e-3, wd=1e-2, dropout=0.2)
    cfg.update(direct_cfg or {})
    t0 = time.time()
    for a, b in pairs:
        common = np.where(mask[a] & mask[b])[0]
        if len(common) < 60:
            log(f"skipping {a}|{b}: only {len(common)} patients with both")
            continue
        for scheme in schemes:
            for rep in range(n_repeats):
                for fold, (tri, tei) in enumerate(make_splits(sites[common], scheme, n_splits, seed=rep)):
                    base = f"{a}|{b}|{scheme}|{rep}|{fold}"
                    if f"{base}|DONE" in done:
                        continue
                    tr, te = common[tri], common[tei]
                    F = {w: reduce_pair(arr[a], arr[b], tr, te, n_pca, top_var.get(a), top_var.get(b), w) for w in (False, True)}
                    new = []

                    def add(method, S, k=0, Cc=-1, whiten=False, seed=0):
                        key = f"{base}|{method}|{k}|{Cc}|{int(whiten)}|{seed}"
                        new.append(dict(key=key, pair=f"{a}|{b}", scheme=scheme, rep=rep, fold=fold, method=method, k=k, C=Cc,
                                        whiten=whiten, seed=seed, n_train=len(tr), n_test=len(te), **retrieval_scores(S)))

                    f0 = F[False]
                    for seed in seeds:
                        add("random_map", random_map_similarity(f0["a_tr"], f0["b_tr"], f0["a_te"], f0["b_te"], seed), seed=seed)
                        rng = np.random.default_rng(1000 + seed)
                        h = len(tr) // 2
                        perm = rng.permutation(len(tr))
                        p1, p2 = rng.permutation(len(tr)), rng.permutation(len(tr))
                        for whiten in (False, True):
                            f = F[whiten]
                            wp = WassersteinProcrustes(C=C, seed=seed).fit(f["a_tr"][perm[:h]], f["b_tr"][perm[h:2 * h]])
                            add("unpaired_half", wp.similarity(f["a_te"], f["b_te"]), Cc=C, whiten=whiten, seed=seed)
                            wp = WassersteinProcrustes(C=C, seed=seed).fit(f["a_tr"][p1], f["b_tr"][p2])
                            add("unpaired_full", wp.similarity(f["a_te"], f["b_te"]), Cc=C, whiten=whiten, seed=seed)
                        for Cc in C_sens:
                            wp = WassersteinProcrustes(C=Cc, seed=seed).fit(f0["a_tr"][p1], f0["b_tr"][p2])
                            add("unpaired_full", wp.similarity(f0["a_te"], f0["b_te"]), Cc=Cc, whiten=False, seed=seed)
                        for k in ks:
                            if k >= len(tr):
                                continue
                            sel = np.random.default_rng(2000 + seed * 100 + k).choice(len(tr), k, replace=False)
                            wp = WassersteinProcrustes(C=C, seed=seed).fit(f0["a_tr"][p1], f0["b_tr"][p2], f0["a_tr"][sel], f0["b_tr"][sel])
                            add("unpaired_plus_pairs", wp.similarity(f0["a_te"], f0["b_te"]), k=k, Cc=C, whiten=False, seed=seed)
                    for k in list(ks) + [-1]:                                  # paired references (-1 = all training pairs)
                        if k != -1 and k >= len(tr):
                            continue
                        for seed in (seeds if k != -1 else seeds[:1]):
                            sel = np.arange(len(tr)) if k == -1 else np.random.default_rng(2000 + seed * 100 + k).choice(len(tr), k, replace=False)
                            for whiten in (False, True):
                                f = F[whiten]
                                pp = PairedProcrustes().fit(f["a_tr"][sel], f["b_tr"][sel], f["a_tr"], f["b_tr"])
                                add("procrustes_pairs", pp.similarity(f["a_te"], f["b_te"]), k=k, whiten=whiten, seed=seed)
                            if use_direct:
                                import alignment_utils as A
                                f = F[True]
                                ha, hb = A.train_direct(f["a_tr"][sel], f["b_tr"][sel], dim=cfg["dim"], epochs=cfg["epochs"], lr=cfg["lr"],
                                                        wd=cfg["wd"], hidden=None, dropout=cfg["dropout"], seed=seed)
                                add("direct_pairs", A.embed(ha, f["a_te"]) @ A.embed(hb, f["b_te"]).T, k=k, whiten=True, seed=seed)
                                if k == -1:
                                    sh = np.random.default_rng(seed).permutation(len(tr))
                                    ha, hb = A.train_direct(f["a_tr"], f["b_tr"][sh], dim=cfg["dim"], epochs=cfg["epochs"], lr=cfg["lr"],
                                                            wd=cfg["wd"], hidden=None, dropout=cfg["dropout"], seed=seed)
                                    add("direct_shuffled_control", A.embed(ha, f["a_te"]) @ A.embed(hb, f["b_te"]).T, k=-1, whiten=True, seed=seed)
                    rows.extend(new)
                    rows.append(dict(key=f"{base}|DONE", method="DONE"))
                    done |= {r["key"] for r in new} | {f"{base}|DONE"}
                    SIO.write_csv(pd.DataFrame(rows), out_path)
                    log(f"  {base} done ({(time.time() - t0) / 60:.1f} min elapsed)")
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- reading the results
def gate1_table(df, min_lift=3.0, max_fosc=0.40):
    """Gate 1: does the unpaired aligner work at all? Mean over folds and seeds, per pair and split scheme. Pass = the better of the
    two unpaired variants (C at its default, whiten as given) has lift >= min_lift AND FOSCTTM <= max_fosc AND beats the random-map
    control in every fold. Thresholds were fixed before the run."""
    d = df[df["method"] != "DONE"]
    out = []
    for (pair, scheme), g in d.groupby(["pair", "scheme"]):
        rnd = g[g.method == "random_map"].groupby("fold").lift5.mean()
        row = dict(pair=pair, scheme=scheme, random_lift=rnd.mean(), random_fosc=g[g.method == "random_map"].foscttm.mean())
        best = None
        for meth in ("unpaired_half", "unpaired_full"):
            for w in (False, True):
                s = g[(g.method == meth) & (g.whiten == w) & (g.C == g.C[g.method == meth].max())]
                if s.empty:
                    continue
                lift, fos = s.lift5.mean(), s.foscttm.mean()
                folds_ok = bool((s.groupby("fold").lift5.mean() > rnd.reindex(s.groupby("fold").lift5.mean().index)).all())
                row[f"{meth}{'_whiten' if w else ''}_lift"] = lift
                row[f"{meth}{'_whiten' if w else ''}_fosc"] = fos
                if best is None or lift > best[0]:
                    best = (lift, fos, folds_ok)
        for meth, label in (("procrustes_pairs", "procrustes_all"), ("direct_pairs", "direct_all")):
            s = g[(g.method == meth) & (g.k == -1)]
            if not s.empty:
                row[f"{label}_lift"], row[f"{label}_fosc"] = s.lift5.mean(), s.foscttm.mean()
        if best is not None:
            row["gate1_pass"] = bool(best[0] >= min_lift and best[1] <= max_fosc and best[2])
        out.append(row)
    return pd.DataFrame(out)


def fewpair_table(df, scheme):
    """Gate 2: top-5 lift at k known pairs (k = 0 is the unpaired aligner alone, -1 = all training pairs), mean over folds and seeds."""
    d = df[(df["method"] != "DONE") & (df.scheme == scheme)]
    rows = []
    for pair, g in d.groupby("pair"):
        for label, sel in (("unpaired + k pairs", (g.method == "unpaired_plus_pairs")),
                           ("orthogonal map, k pairs (no whiten)", (g.method == "procrustes_pairs") & (~g.whiten.astype(bool))),
                           ("orthogonal map, k pairs (whiten)", (g.method == "procrustes_pairs") & (g.whiten.astype(bool))),
                           ("our contrastive alignment, k pairs", (g.method == "direct_pairs"))):
            s = g[sel].groupby("k").lift5.mean()
            if label == "unpaired + k pairs":
                u = g[(g.method == "unpaired_full") & (~g.whiten.astype(bool)) & (g.C == g.C[g.method == "unpaired_full"].max())]
                if not u.empty:
                    s = pd.concat([pd.Series({0: u.lift5.mean()}), s])
            rows.append(pd.Series(s, name=(pair, label)))
    if not rows:
        return pd.DataFrame()
    T = pd.DataFrame(rows)
    T.index = pd.MultiIndex.from_tuples(T.index, names=["pair", "method"])
    T = T.reindex(sorted(T.columns, key=lambda c: (c == -1, c)), axis=1).round(2)
    T.columns = ["all" if c == -1 else int(c) for c in T.columns]
    return T


def paired_contrast(df, scheme, m1, m2, k1=0, k2=0, whiten1=None, whiten2=None):
    """Fold-paired difference in top-5 lift between two methods (per pair). Reports mean difference, folds where m1 wins, fold sd."""
    d = df[(df["method"] != "DONE") & (df.scheme == scheme)]
    rows = []
    for pair, g in d.groupby("pair"):
        def sel(m, k, w):
            s = g[(g.method == m) & (g.k == k)]
            if w is not None:
                s = s[s.whiten.astype(bool) == w]
            if m.startswith("unpaired"):
                s = s[s.C == s.C.max()]
            return s.groupby(["rep", "fold"]).lift5.mean()
        x, y = sel(m1, k1, whiten1), sel(m2, k2, whiten2)
        diff = (x - y).dropna()
        if len(diff):
            rows.append(dict(pair=pair, mean_diff=round(float(diff.mean()), 2), folds_m1_wins=f"{int((diff > 0).sum())}/{len(diff)}",
                             fold_sd=round(float(diff.std()), 2)))
    return pd.DataFrame(rows)
