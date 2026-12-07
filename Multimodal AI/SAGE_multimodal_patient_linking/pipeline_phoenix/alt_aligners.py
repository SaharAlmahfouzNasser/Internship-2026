"""Two alternative alignment objectives on our frozen, PCA-reduced features, for comparison with direct contrastive and CCA.

SOTAlign (Roschmann et al., ICML 2026; github.com/ExplainableML/SOTAlign, commit 64c89ee, read Nov 18), ported:
  1. teacher: regularised CCA fitted on the paired patients (their `similarity.CCA`: L2-normalise, centre, ridge 0.1 on both covariances,
     whiten, SVD); teacher affinity K* = cosine of the CCA projections.
  2. student: linear heads to a 64-d space trained with the SigLIP-style pair loss on paired patients (their `loss_supervised_sail`,
     logit scale 20, bias -10) plus alpha * KLOT on unpaired samples (their `klot.py`): KL between the entropic-OT plans of the teacher
     (eps 0.01) and of the student (eps 0.05) on a batch of unpaired modality-A and modality-B samples. Their default alpha is 0.001.
  Differences from the paper: AdamW lr 1e-3, full-batch, 300 epochs (theirs: Lion, lr 1e-4, batches of 32k on millions of samples).

TEMI-style inexact alignment (Wang et al., PLOS Comp Biol 2026; github.com/wangyuanhao/TEMI, commit 419d350, read Nov 18), ADAPTED:
  TEMI is a supervised subtype classifier on tile features; its alignment term (`lossfunc.AdaptiveResidual`, "AOD") lets the slide
  embedding x differ from the gene embedding y by a residual r = x - y of norm C that is orthogonal to x:
      L_AOD = (1/n) * (beta/2 * sum_i (||r_i|| - C)^2 + ||x r^T||_F),  beta 0.5, C 1, weight lam 0.1 (their defaults),
  and the gene side is a masked autoencoder (70% of inputs masked, reconstruction MSE). Their subtype cross-entropy needs labels and
  their tile-level attention needs tiles, so neither is ported. Here: our linear heads + symmetric InfoNCE (as in direct alignment)
  + lam * L_AOD + masked-reconstruction loss of the gene input from its embedding. Retrieval uses cosine of the two embeddings.
"""
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

import alignment_utils as A


def _t(x):
    return torch.as_tensor(np.asarray(x), dtype=torch.float32)


# ----------------------------------------------------------------------------- SOTAlign
def sinkhorn_log(scores_over_eps, n_iter=100):
    """Log-domain Sinkhorn with uniform marginals and their symmetric final update (klot.sinkhorn). Returns the log plan."""
    n, m = scores_over_eps.shape
    la, lb = torch.full((n,), -np.log(n)), torch.full((m,), -np.log(m))
    u, v = torch.zeros(n), torch.zeros(m)
    for _ in range(n_iter):
        u = la - torch.logsumexp(scores_over_eps + v[None, :], dim=1)
        v = lb - torch.logsumexp(scores_over_eps + u[:, None], dim=0)
    u2 = la - torch.logsumexp(scores_over_eps + v[None, :], dim=1)
    v2 = lb - torch.logsumexp(scores_over_eps + u[:, None], dim=0)
    u, v = 0.5 * (u + u2), 0.5 * (v + v2)
    return scores_over_eps + u[:, None] + v[None, :]


def klot(K_student, K_teacher, eps_s=0.05, eps_t=0.01, n_iter=100):
    """KL(P_teacher || P_student) with their gradient trick (loss_from_plans)."""
    with torch.no_grad():
        logP_s = sinkhorn_log(K_student / eps_s, n_iter)
        logP_t = sinkhorn_log(K_teacher / eps_t, n_iter)
        P_s, P_t = logP_s.exp(), logP_t.exp()
    grad_term = ((P_s - P_t).detach() * K_student).sum() / eps_s
    value = (P_t * (logP_t - logP_s)).sum()
    return (value - grad_term).detach() + grad_term


class CCATeacher:
    def __init__(self, n_components=32, lam=0.1, eps=1e-6):
        self.k, self.lam, self.eps = n_components, lam, eps

    def fit(self, X, Y):
        X, Y = F.normalize(_t(X), dim=1), F.normalize(_t(Y), dim=1)
        self.mx, self.my = X.mean(0, keepdim=True), Y.mean(0, keepdim=True)
        X, Y = X - self.mx, Y - self.my
        n = len(X)
        Sxx = X.T @ X / (n - 1) + self.lam * torch.eye(X.shape[1])
        Syy = Y.T @ Y / (n - 1) + self.lam * torch.eye(Y.shape[1])
        Sxy = X.T @ Y / (n - 1)

        def inv_sqrt(S):
            L, V = torch.linalg.eigh(S)
            return V @ torch.diag(1.0 / torch.sqrt(L.clamp(min=self.eps))) @ V.T
        ix, iy = inv_sqrt(Sxx), inv_sqrt(Syy)
        U, _, Vt = torch.linalg.svd(ix @ Sxy @ iy, full_matrices=False)
        self.Wx, self.Wy = ix @ U[:, :self.k], iy @ Vt[:self.k].T
        return self

    def affinity(self, X, Y):
        X = (F.normalize(_t(X), dim=1) - self.mx) @ self.Wx
        Y = (F.normalize(_t(Y), dim=1) - self.my) @ self.Wy
        return F.normalize(X, dim=1) @ F.normalize(Y, dim=1).T


def train_sotalign(a_tr, b_tr, a_unp=None, b_unp=None, dim=64, epochs=300, lr=1e-3, wd=1e-2, alpha=0.001, cca_k=32,
                   max_unp=256, seed=0):
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    ha, hb = nn.Linear(a_tr.shape[1], dim), nn.Linear(b_tr.shape[1], dim)
    scale, bias = nn.Parameter(torch.tensor(np.log(20.0), dtype=torch.float32)), nn.Parameter(torch.tensor(-10.0))
    opt = torch.optim.AdamW(list(ha.parameters()) + list(hb.parameters()) + [scale, bias], lr=lr, weight_decay=wd)
    A_tr, B_tr = _t(a_tr), _t(b_tr)
    use_unp = alpha > 0 and a_unp is not None and b_unp is not None and len(a_unp) > 1 and len(b_unp) > 1
    if use_unp:
        teacher = CCATeacher(min(cca_k, a_tr.shape[1], b_tr.shape[1])).fit(a_tr, b_tr)
        Au, Bu = np.asarray(a_unp), np.asarray(b_unp)
    target = 2 * torch.eye(len(A_tr)) - 1
    for _ in range(epochs):
        opt.zero_grad()
        za, zb = F.normalize(ha(A_tr), dim=1), F.normalize(hb(B_tr), dim=1)
        logits = (za @ zb.T) * scale.exp() + bias
        loss = -F.logsigmoid(target * logits).mean()
        if use_unp:
            ia = rng.choice(len(Au), min(max_unp, len(Au)), replace=False)
            ib = rng.choice(len(Bu), min(max_unp, len(Bu)), replace=False)
            Ks = F.normalize(ha(_t(Au[ia])), dim=1) @ F.normalize(hb(_t(Bu[ib])), dim=1).T
            loss = loss + alpha * klot(Ks, teacher.affinity(Au[ia], Bu[ib]))
        loss.backward()
        opt.step()
    ha.eval(); hb.eval()
    return ha, hb


# ----------------------------------------------------------------------------- TEMI-style (adapted)
def aod_loss(x, y, beta=0.5, C=1.0):
    r = x - y
    return (beta / 2 * ((r.norm(dim=1) - C) ** 2).sum() + torch.linalg.norm(x @ r.T)) / len(x)


def train_temi_style(a_tr, b_tr, dim=64, epochs=300, lr=1e-3, wd=1e-2, lam=0.1, beta=0.5, C=1.0, mask_ratio=0.7, dropout=0.2,
                     seed=0):
    """a = gene side (masked autoencoder input), b = slide side."""
    torch.manual_seed(seed)
    ha, hb, dec = nn.Linear(a_tr.shape[1], dim), nn.Linear(b_tr.shape[1], dim), nn.Linear(dim, a_tr.shape[1])
    scale = nn.Parameter(torch.tensor(np.log(1 / 0.07), dtype=torch.float32))
    opt = torch.optim.AdamW(list(ha.parameters()) + list(hb.parameters()) + list(dec.parameters()) + [scale], lr=lr, weight_decay=wd)
    A_tr, B_tr = _t(a_tr), _t(b_tr)
    drop = nn.Dropout(dropout)
    for _ in range(epochs):
        opt.zero_grad()
        M = (torch.rand_like(A_tr) > mask_ratio).float()
        ya, xb = ha(drop(A_tr * M)), hb(drop(B_tr))
        loss = A.info_nce(F.normalize(ya, dim=1), F.normalize(xb, dim=1), scale)   # info_nce exponentiates the log scale itself
        loss = loss + lam * aod_loss(xb, ya, beta, C)
        loss = loss + F.mse_loss(dec(ya) * (1 - M), A_tr * (1 - M))
        loss.backward()
        opt.step()
    ha.eval(); hb.eval()
    return ha, hb


def similarity(method, a_tr, b_tr, a_te, b_te, seed, a_unp=None, b_unp=None, **kw):
    if method.startswith("sotalign"):
        ha, hb = train_sotalign(a_tr, b_tr, a_unp, b_unp, seed=seed, **kw)
    elif method == "temi_style":
        ha, hb = train_temi_style(a_tr, b_tr, seed=seed, **kw)
    else:
        raise ValueError(method)
    with torch.no_grad():
        za, zb = F.normalize(ha(_t(a_te)), dim=1), F.normalize(hb(_t(b_te)), dim=1)
    return (za @ zb.T).numpy()
