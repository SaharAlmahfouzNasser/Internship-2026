"""CoMM (Dufumier & Castillo-Navarro et al., ICLR 2025; github.com/Duplums/CoMM, commit f1fc87f, read Nov 19), ported to our frozen,
PCA-reduced patient vectors. CoMM is a FUSION method: one multimodal encoder sees all modalities and learns a single patient vector, so
that it can keep information that only exists in the combination (synergy), not only what the modalities share (paper 1's argument).

Ported from the repo:
  - loss: `losses/comm_loss.py` CoMMLoss, unchanged (NT-Xent with in-view negatives, temperature 0.1). Two augmented views of every
    patient; the embeddings of each modality alone and of all modalities together (`gen_all_possible_masks`: [A], [B], [A,B]) are each
    contrasted with the all-modality "prototype" embedding of the other view.
  - augmentations for tabular / feature vectors (`dataset/multibench.py`, MIMIC config "noise" + "drop"): Gaussian noise (std 0.1) and
    zeroing a random 0-80% of each vector's features.
  - model shape (`models/mmfusion.py`, MIMIC config): per-modality MLP encoder -> feature tokens -> one fusion transformer layer with a
    CLS token over the tokens of the modalities present -> CLS output is the patient vector; 3-layer MLP projector (hidden 512 in the
    repo, 256 here) used only for the loss.
Differences: our inputs are PCA-64 vectors (not raw modalities); 8 tokens of width 64 per modality (the repo's FeaturesInputAdapter makes
one token per encoder output unit); torch's TransformerEncoderLayer instead of their residual block; BatchNorm instead of SyncBatchNorm;
full-batch AdamW lr 1e-3, weight decay 1e-2 (repo's optimiser settings), 300 epochs.
Outputs: fused vector (encoder CLS output, as in the repo's `extract_features`) for downstream models; single-modality projected
vectors for cross-modal retrieval.
"""
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F


class CoMMLoss(nn.Module):
    def __init__(self, temperature=0.1):
        super().__init__()
        self.t, self.INF = temperature, 1e8

    def infonce(self, z1, z2):
        n = len(z1)
        eye = torch.eye(n)
        s11, s22, s12 = z1 @ z1.T / self.t - self.INF * eye, z2 @ z2.T / self.t - self.INF * eye, z1 @ z2.T / self.t
        S = torch.cat([torch.cat([s12, s11], 1), torch.cat([s22, s12.T], 1)], 0)
        return -torch.diag(F.log_softmax(S, 1)).mean()

    def forward(self, z1, z2, prototype=-1):
        z1, z2 = [F.normalize(z, dim=-1) for z in z1], [F.normalize(z, dim=-1) for z in z2]
        return torch.stack([(self.infonce(z1[i], z2[prototype]) + self.infonce(z2[i], z1[prototype])) / 2 for i in range(len(z1))]).mean()


class CoMMNet(nn.Module):
    def __init__(self, dims, d=64, n_tok=8, hidden=256, out=64, heads=4):
        super().__init__()
        self.d, self.n_tok = d, n_tok
        self.enc = nn.ModuleList([nn.Sequential(nn.Linear(k, hidden), nn.GELU(), nn.Linear(hidden, n_tok * d)) for k in dims])
        self.mod_emb = nn.Parameter(torch.zeros(len(dims), 1, d))
        self.cls = nn.Parameter(torch.zeros(1, 1, d))
        self.fuse = nn.TransformerEncoderLayer(d, heads, dim_feedforward=2 * d, dropout=0.0, batch_first=True, norm_first=True)
        self.norm = nn.LayerNorm(d)
        self.head = nn.Sequential(nn.Linear(d, hidden), nn.BatchNorm1d(hidden), nn.ReLU(), nn.Linear(hidden, hidden),
                                  nn.BatchNorm1d(hidden), nn.ReLU(), nn.Linear(hidden, out))

    def encode(self, xs, mask):
        """xs: list of (n x k_m) tensors; mask: which modalities are given. Returns the fused CLS vector (n x d)."""
        n = len(xs[0])
        toks = [self.enc[m](xs[m]).view(n, self.n_tok, self.d) + self.mod_emb[m] for m in range(len(xs)) if mask[m]]
        x = self.fuse(torch.cat([self.cls.expand(n, -1, -1)] + toks, 1))
        return self.norm(x[:, 0])

    def forward(self, xs):
        masks = [[m == i for m in range(len(xs))] for i in range(len(xs))] + [[True] * len(xs)]
        return [self.head(self.encode(xs, mk)) for mk in masks]


def augment(x, rng, std=0.1, max_drop=0.8):
    keep = (torch.rand(x.shape, generator=rng) >= torch.rand(len(x), 1, generator=rng) * max_drop).float()
    return x * keep + std * torch.randn(x.shape, generator=rng)


def train_comm(xs, epochs=300, lr=1e-3, wd=1e-2, seed=0, **kw):
    """xs: list of numpy arrays (same patients, same order), e.g. PCA-reduced gene and slide vectors. Returns the trained model."""
    torch.manual_seed(seed)
    rng = torch.Generator().manual_seed(seed)
    X = [torch.as_tensor(np.asarray(x), dtype=torch.float32) for x in xs]
    net = CoMMNet([x.shape[1] for x in X], **kw)
    opt = torch.optim.AdamW(net.parameters(), lr=lr, weight_decay=wd)
    loss_fn = CoMMLoss()
    net.train()
    for _ in range(epochs):
        a1, a2 = [augment(x, rng) for x in X], [augment(x, rng) for x in X]
        loss = loss_fn(net(a1), net(a2))
        opt.zero_grad(); loss.backward(); opt.step()
    net.eval()
    return net


@torch.no_grad()
def fused(net, xs):
    X = [torch.as_tensor(np.asarray(x), dtype=torch.float32) for x in xs]
    return net.encode(X, [True] * len(X)).numpy()


@torch.no_grad()
def single_views(net, xs):
    """Projected embedding of each modality alone (normalised), for cross-modal retrieval."""
    X = [torch.as_tensor(np.asarray(x), dtype=torch.float32) for x in xs]
    return [F.normalize(net.head(net.encode(X, [m == i for m in range(len(X))])), dim=-1).numpy() for i in range(len(X))]
