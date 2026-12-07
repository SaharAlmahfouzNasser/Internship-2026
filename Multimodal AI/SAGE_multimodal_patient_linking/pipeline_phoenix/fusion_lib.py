"""Fusion operators for survival prediction, all built on the same pieces notebook 9 used:
the same deep omics encoder, the same per-modality projection, the same Cox loss and the same optimiser,
so that only the *fusion operator* changes between methods.

Branch inputs
  omics       : deep encoder (128-64-48) -> projection        (optional; None for sets without omics)
  frozen ones : GatorTron / CT / WSI embeddings -> projection (may have partial coverage: an observed flag
                is provided and the missing rows were filled with the train-fold mean beforehand)
"""
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
try:
    from lifelines.utils import concordance_index
except ImportError:                                           # same definition as lifelines (Harrell's C; ties count 1/2), no dependency
    def concordance_index(event_times, predicted_scores, event_observed=None):
        t = np.asarray(event_times, float)
        s = np.asarray(predicted_scores, float)
        e = np.ones(len(t), bool) if event_observed is None else np.asarray(event_observed).astype(bool)
        comparable = (t[:, None] < t[None, :]) & e[:, None]       # i had the event before j was lost or had it
        conc = (s[:, None] < s[None, :]) * 1.0 + (s[:, None] == s[None, :]) * 0.5   # shorter survival should have the lower score
        n = comparable.sum()
        return float((conc * comparable).sum() / n) if n else float("nan")
from sklearn.preprocessing import StandardScaler

OMICS_HIDDEN_DIMS = (128, 64, 48)
METHODS = ["single", "avg", "gate", "concat_linear", "concat_mlp", "product", "late", "mfb", "cross_attn", "kron"]


def cox_ph_loss(risk_scores, durations, events):
    """Negative log Cox partial likelihood (Breslow ties) -- identical to notebooks 8 and 9."""
    order = torch.argsort(durations, descending=True)
    risk_scores = risk_scores[order]
    events = events[order]
    log_cumsum_risk = torch.logcumsumexp(risk_scores, dim=0)
    return -((risk_scores - log_cumsum_risk) * events).sum() / events.sum()


class OmicsEncoder(nn.Module):
    def __init__(self, d_in, hidden=OMICS_HIDDEN_DIMS, dropout=0.3):
        super().__init__()
        layers, prev = [], d_in
        for i, h in enumerate(hidden):
            layers += [nn.Linear(prev, h), nn.ReLU(), nn.Dropout(dropout if i < len(hidden) - 1 else dropout / 2)]
            prev = h
        self.net = nn.Sequential(*layers)
        self.out_dim = hidden[-1]

    def forward(self, x):
        return self.net(x)


class FusionNet(nn.Module):
    """One class, ten fusion operators. `partial` names the branches with incomplete coverage."""

    def __init__(self, method, omics_dim, frozen_dims, partial=(), fusion_dim=64, dropout=0.3,
                 modality_dropout=0.0, kron_dim=8, mfb_out=32, mfb_k=4, n_heads=4):
        super().__init__()
        assert method in METHODS, method
        self.method, self.partial, self.p_mod = method, list(partial), modality_dropout
        self.names = (["omics"] if omics_dim else []) + list(frozen_dims)
        K = self.K = len(self.names)
        if method == "single":
            assert K == 1, "'single' needs exactly one branch"
        else:
            assert K >= 2, f"'{method}' needs at least two branches"
        D = self.D = kron_dim if method == "kron" else fusion_dim
        self.act = nn.Tanh() if method in ("product", "kron") else nn.ReLU()

        self.omics_enc = OmicsEncoder(omics_dim, dropout=dropout) if omics_dim else None
        self.proj = nn.ModuleDict()
        for n in self.names:
            d_in = self.omics_enc.out_dim if n == "omics" else frozen_dims[n]
            self.proj[n] = nn.Linear(d_in, D)
        n_obs = len(self.partial)
        self.drop = nn.Dropout(dropout)

        if method in ("single", "avg", "product"):
            self.head = nn.Linear(D, 1)
        elif method == "gate":
            self.gate = nn.Sequential(nn.Linear(D * K + n_obs, 32), nn.ReLU(), nn.Linear(32, K))
            self.head = nn.Linear(D, 1)
        elif method == "concat_linear":
            self.head = nn.Linear(D * K + n_obs, 1)
        elif method == "concat_mlp":
            self.head = nn.Sequential(nn.Linear(D * K + n_obs, 64), nn.ReLU(), nn.Dropout(dropout), nn.Linear(64, 1))
        elif method == "late":
            self.heads = nn.ModuleList([nn.Linear(D, 1) for _ in range(K)])
        elif method == "mfb":
            self.mfb_out, self.mfb_k = mfb_out, mfb_k
            self.u = nn.ModuleList([nn.Linear(D, mfb_out * mfb_k) for _ in range(K)])
            self.head = nn.Linear(mfb_out, 1)
        elif method == "cross_attn":
            self.mod_emb = nn.Parameter(torch.zeros(K, D))
            nn.init.normal_(self.mod_emb, std=0.02)
            layer = nn.TransformerEncoderLayer(d_model=D, nhead=n_heads, dim_feedforward=2 * D, dropout=dropout, batch_first=True)
            self.attn = nn.TransformerEncoder(layer, num_layers=1)
            self.head = nn.Linear(D, 1)
        elif method == "kron":
            self.head = nn.Linear((D + 1) ** K, 1)

    def forward(self, x_omics, frozen, obs):
        hs = []
        for n in self.names:
            x = self.omics_enc(x_omics) if n == "omics" else frozen[n]
            hs.append(self.act(self.proj[n](x)))
        if self.training and self.p_mod > 0 and self.K > 1:
            keep = (torch.rand(hs[0].shape[0], self.K, device=hs[0].device) > self.p_mod).float()
            keep[keep.sum(1) == 0, 0] = 1.0
            neutral = 1.0 if self.method == "product" else 0.0
            hs = [h * keep[:, i:i + 1] + neutral * (1 - keep[:, i:i + 1]) for i, h in enumerate(hs)]
        obs_vec = [obs[n].unsqueeze(-1) for n in self.partial]
        aux = {}
        m = self.method
        if m in ("single", "avg"):
            z = torch.stack(hs, 0).mean(0)
            hz = self.head(z).squeeze(-1)
        elif m == "gate":
            w = torch.softmax(self.gate(torch.cat(hs + obs_vec, -1)), -1)
            aux["gate"] = w
            z = sum(w[:, i:i + 1] * h for i, h in enumerate(hs))
            hz = self.head(z).squeeze(-1)
        elif m in ("concat_linear", "concat_mlp"):
            hz = self.head(self.drop(torch.cat(hs + obs_vec, -1))).squeeze(-1)
        elif m == "product":
            z = hs[0]
            for h in hs[1:]:
                z = z * h
            hz = self.head(z).squeeze(-1)
        elif m == "late":
            per = [head(h).squeeze(-1) for head, h in zip(self.heads, hs)]
            aux["branch_hazards"] = per
            hz = torch.stack(per, 0).mean(0)
        elif m == "mfb":
            p = self.u[0](hs[0])
            for u, h in zip(self.u[1:], hs[1:]):
                p = p * u(h)
            p = self.drop(p)
            z = p.view(p.shape[0], self.mfb_out, self.mfb_k).sum(2)
            z = F.normalize(torch.sign(z) * torch.sqrt(z.abs() + 1e-8), dim=-1)
            hz = self.head(z).squeeze(-1)
        elif m == "cross_attn":
            tok = torch.stack(hs, 1) + self.mod_emb.unsqueeze(0)
            pad = None
            if self.partial:
                pad = torch.zeros(tok.shape[0], self.K, dtype=torch.bool, device=tok.device)
                for n in self.partial:
                    pad[:, self.names.index(n)] = obs[n] < 0.5
            out = self.attn(tok, src_key_padding_mask=pad)
            if pad is not None:
                keepm = (~pad).float().unsqueeze(-1)
                z = (out * keepm).sum(1) / keepm.sum(1).clamp(min=1)
            else:
                z = out.mean(1)
            hz = self.head(z).squeeze(-1)
        elif m == "kron":
            one = torch.ones(hs[0].shape[0], 1, device=hs[0].device)
            z = torch.cat([hs[0], one], -1)
            for h in hs[1:]:
                z = (z.unsqueeze(-1) * torch.cat([h, one], -1).unsqueeze(1)).flatten(1)
            hz = self.head(self.drop(z)).squeeze(-1)
        return hz, aux


def assemble_frozen(df, train_ids, test_ids):
    """Mask-and-impute a (possibly partial-coverage) embedding table for one fold: reindex to the fold's patients,
    fill missing rows with the TRAIN-fold mean (real patients only), and return an 'observed' flag."""
    full = list(train_ids) + list(test_ids)
    block = df.reindex(full)
    block = block.fillna(df.reindex(train_ids).mean(axis=0))
    obs = pd_isin(full, df.index)
    X = block.to_numpy(dtype=np.float32)
    n_tr = len(train_ids)
    return X[:n_tr], X[n_tr:], obs[:n_tr], obs[n_tr:]


def pd_isin(ids, index):
    s = set(index)
    return np.array([1.0 if i in s else 0.0 for i in ids], dtype=np.float32)


def train_and_score(method, Xo_tr, Xo_te, fr_tr, fr_te, obs_tr, obs_te, t_tr, e_tr, t_te, e_te, seed=42,
                    n_epochs=200, lr=1e-3, weight_decay=1e-4, fusion_dim=64, dropout=0.3, modality_dropout=0.0,
                    device="cpu", return_risk=False):
    """Train one fusion model on the training fold and return (test C-index, aux info).
    fr_*: dict name -> array; obs_*: dict name -> 0/1 array (only for partial-coverage branches).
    return_risk=True adds the test patients' predicted risk scores (log hazards, higher = higher risk) to the aux info as info["risk"]."""
    torch.manual_seed(seed)
    np.random.seed(seed)
    tt = lambda a: torch.tensor(np.asarray(a), dtype=torch.float32, device=device)

    omics_dim = None
    xo_tr = xo_te = None
    if Xo_tr is not None:
        sc = StandardScaler().fit(Xo_tr)
        xo_tr, xo_te = tt(sc.transform(Xo_tr)), tt(sc.transform(Xo_te))
        omics_dim = Xo_tr.shape[1]
    f_tr, f_te, dims, partial = {}, {}, {}, []
    for n in fr_tr:
        o = obs_tr.get(n)
        sc = StandardScaler()
        if o is not None and 2 <= o.sum() < len(o):     # partial coverage: scale on the REAL training rows only
            partial.append(n)
            sc.fit(fr_tr[n][o.astype(bool)])
        else:
            sc.fit(fr_tr[n])
        f_tr[n], f_te[n] = tt(sc.transform(fr_tr[n])), tt(sc.transform(fr_te[n]))
        dims[n] = fr_tr[n].shape[1]
    o_tr = {n: tt(obs_tr[n]) for n in partial}
    o_te = {n: tt(obs_te[n]) for n in partial}

    model = FusionNet(method, omics_dim, dims, partial, fusion_dim, dropout, modality_dropout).to(device)
    opt = torch.optim.Adam(model.parameters(), lr=lr, weight_decay=weight_decay)
    t_t, e_t = tt(t_tr), tt(e_tr)
    for _ in range(n_epochs):
        model.train()
        opt.zero_grad()
        hz, aux = model(xo_tr, f_tr, o_tr)
        if method == "late":
            loss = sum(cox_ph_loss(h, t_t, e_t) for h in aux["branch_hazards"])
        else:
            loss = cox_ph_loss(hz, t_t, e_t)
        loss.backward()
        opt.step()
    model.eval()
    with torch.no_grad():
        hz_te, aux_te = model(xo_te, f_te, o_te)
    c = concordance_index(t_te, -hz_te.cpu().numpy(), e_te)
    info = {"final_train_loss": float(loss.item())}
    if return_risk:
        info["risk"] = hz_te.detach().cpu().numpy().reshape(-1).tolist()
    if "gate" in aux_te:
        info["gate"] = aux_te["gate"].mean(0).cpu().numpy().tolist()
    return float(c), info
