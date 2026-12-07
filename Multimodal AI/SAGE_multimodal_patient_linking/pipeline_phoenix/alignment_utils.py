"""Shared code for notebook 02: direct modality-to-modality contrastive alignment vs. text-anchored
alignment, with one evaluation protocol for both (same patient splits, same retrieval metrics)."""
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F


# ----------------------------------------------------------------------------- models / losses
class Head(nn.Module):
    """Maps one modality's (already PCA-reduced) features into the shared space."""

    def __init__(self, d_in, d_out, hidden=None, dropout=0.2):
        super().__init__()
        if hidden:
            self.net = nn.Sequential(nn.Dropout(dropout), nn.Linear(d_in, hidden), nn.ReLU(),
                                     nn.Dropout(dropout), nn.Linear(hidden, d_out))
        else:
            self.net = nn.Sequential(nn.Dropout(dropout), nn.Linear(d_in, d_out))

    def forward(self, x):
        return F.normalize(self.net(x), dim=-1)


def info_nce(za, zb, logit_scale):
    """Symmetric InfoNCE over the full batch (each other patient is a negative)."""
    logits = logit_scale.exp().clamp(max=100) * za @ zb.T
    y = torch.arange(len(za), device=za.device)
    return 0.5 * (F.cross_entropy(logits, y) + F.cross_entropy(logits.T, y))


def _tensor(x):
    return torch.tensor(np.asarray(x), dtype=torch.float32)


def train_direct(Xa, Xb, dim=64, epochs=300, lr=1e-3, wd=1e-2, hidden=None, dropout=0.2, seed=0):
    """Approach 2: contrastive learning directly between two modalities, positives = same patient."""
    torch.manual_seed(seed)
    Xa, Xb = _tensor(Xa), _tensor(Xb)
    ha, hb = Head(Xa.shape[1], dim, hidden, dropout), Head(Xb.shape[1], dim, hidden, dropout)
    scale = nn.Parameter(torch.tensor(np.log(1 / 0.07), dtype=torch.float32))
    opt = torch.optim.AdamW(list(ha.parameters()) + list(hb.parameters()) + [scale], lr=lr, weight_decay=wd)
    for _ in range(epochs):
        ha.train(); hb.train()
        opt.zero_grad()
        loss = info_nce(ha(Xa), hb(Xb), scale)
        loss.backward(); opt.step()
    ha.eval(); hb.eval()
    return ha, hb


def train_anchored(Xa, Xb, T, epochs=300, lr=1e-3, wd=1e-2, hidden=None, dropout=0.2, seed=0, text_proj=False):
    """Approach 1: each modality is aligned ONLY to a frozen text embedding of the same patient; the two
    modalities never see each other in training. text_proj=True adds one small trainable linear map on the
    text side (the text encoder itself stays frozen either way)."""
    torch.manual_seed(seed)
    Xa, Xb, T = _tensor(Xa), _tensor(Xb), _tensor(T)
    d_t = T.shape[1]
    ha, hb = Head(Xa.shape[1], d_t, hidden, dropout), Head(Xb.shape[1], d_t, hidden, dropout)
    tp = nn.Linear(d_t, d_t) if text_proj else nn.Identity()
    sa = nn.Parameter(torch.tensor(np.log(1 / 0.07), dtype=torch.float32))
    sb = nn.Parameter(torch.tensor(np.log(1 / 0.07), dtype=torch.float32))
    params = list(ha.parameters()) + list(hb.parameters()) + [sa, sb] + list(tp.parameters())
    opt = torch.optim.AdamW(params, lr=lr, weight_decay=wd)
    for _ in range(epochs):
        ha.train(); hb.train()
        opt.zero_grad()
        zt = F.normalize(tp(T), dim=-1)
        loss = info_nce(ha(Xa), zt, sa) + info_nce(hb(Xb), zt, sb)
        loss.backward(); opt.step()
    ha.eval(); hb.eval()
    return ha, hb, tp


@torch.no_grad()
def embed(head, X, tp=None):
    z = head(_tensor(X))
    return z.numpy()


# ----------------------------------------------------------------------------- baselines
def cca_similarity(Xa_tr, Xb_tr, Xa_te, Xb_te, n_comp=16):
    """Classical linear alignment baseline: CCA fitted on training patients (inputs already PCA-reduced)."""
    from sklearn.cross_decomposition import CCA
    n_comp = min(n_comp, Xa_tr.shape[1], Xb_tr.shape[1], len(Xa_tr) - 1)
    cca = CCA(n_components=n_comp, max_iter=2000).fit(Xa_tr, Xb_tr)
    A, B = cca.transform(Xa_te, Xb_te)
    A = A / np.clip(np.linalg.norm(A, axis=1, keepdims=True), 1e-8, None)
    B = B / np.clip(np.linalg.norm(B, axis=1, keepdims=True), 1e-8, None)
    return A @ B.T


# ----------------------------------------------------------------------------- evaluation
def retrieval_metrics(S, groups=None, ks=(1, 5, 10)):
    """S[i, j] = similarity of query i (modality A) to candidate j (modality B); the correct match is j == i.
    Reports both directions, mean reciprocal rank, and chance. With `groups` (e.g. tissue source site) also:
    - same_group_top1: how often the top-1 retrieved candidate comes from the query's own group, next to the
      rate expected by chance -- a site shortcut shows up as same-group retrieval well above chance
    - within_group_top1: top-1 accuracy when candidates are restricted to the query's own group (groups with >= 2 members)."""
    n = len(S)
    out = {"n": n}

    def ranks(M):
        order = np.argsort(-M, axis=1)
        return np.array([int(np.where(order[i] == i)[0][0]) + 1 for i in range(len(M))])

    for name, M in (("a2b", S), ("b2a", S.T)):
        r = ranks(M)
        for k in ks:
            out[f"{name}_top{k}"] = float(np.mean(r <= k))
        out[f"{name}_mrr"] = float(np.mean(1.0 / r))
        out[f"{name}_median_rank"] = float(np.median(r))
    for k in ks:
        out[f"top{k}"] = 0.5 * (out[f"a2b_top{k}"] + out[f"b2a_top{k}"])
        out[f"chance_top{k}"] = k / n
    out["mrr"] = 0.5 * (out["a2b_mrr"] + out["b2a_mrr"])
    if groups is not None:
        g = np.asarray(groups)
        top1 = np.argmax(S, axis=1)
        out["same_group_top1"] = float(np.mean(g[top1] == g))
        out["same_group_chance"] = float(np.mean([(g == g[i]).mean() for i in range(n)]))
        accs = []
        for i in range(n):
            cand = np.where(g == g[i])[0]
            if len(cand) >= 2:
                accs.append(float(cand[np.argmax(S[i, cand])] == i))
        out["within_group_top1"] = float(np.mean(accs)) if accs else float("nan")
        out["within_group_chance"] = float(np.mean([1.0 / (g == g[i]).sum() for i in range(n) if (g == g[i]).sum() >= 2])) if accs else float("nan")
    return out


def make_splits(patients, sites, scheme="random", n_splits=5, seed=0):
    """Patient-level splits. 'random': shuffled K-fold. 'site': whole tissue source sites held out together
    (a stricter test of whether alignment generalizes to unseen sites)."""
    from sklearn.model_selection import GroupKFold, KFold
    idx = np.arange(len(patients))
    if scheme == "random":
        return list(KFold(n_splits, shuffle=True, random_state=seed).split(idx))
    if scheme == "site":
        rng = np.random.default_rng(seed)
        uniq = np.unique(sites)
        perm = {s: rng.random() for s in uniq}          # shuffle which sites land in which fold
        keyed = np.array([perm[s] for s in sites])
        return list(GroupKFold(n_splits).split(idx, groups=keyed))
    raise ValueError(scheme)


# ----------------------------------------------------------------------------- feature reduction (fit on TRAIN only)
class Reducer:
    """Optional top-variance feature filter -> standardize -> PCA (whitened). Always fitted on the training
    patients of a fold, then applied to the held-out patients, so no test information leaks in."""

    def __init__(self, n_comp=128, top_var=None):
        self.n_comp, self.top_var = n_comp, top_var

    def fit(self, X):
        from sklearn.decomposition import PCA
        from sklearn.preprocessing import StandardScaler
        X = np.asarray(X, dtype=np.float64)
        self.cols = None
        if self.top_var and X.shape[1] > self.top_var:
            self.cols = np.argsort(-X.var(axis=0))[: self.top_var]
            X = X[:, self.cols]
        self.sc = StandardScaler().fit(X)
        Z = self.sc.transform(X)
        self.pca = PCA(n_components=min(self.n_comp, Z.shape[0] - 1, Z.shape[1]), whiten=True, random_state=0).fit(Z)
        return self

    def transform(self, X):
        X = np.asarray(X, dtype=np.float64)
        if self.cols is not None:
            X = X[:, self.cols]
        return self.pca.transform(self.sc.transform(X)).astype(np.float32)
