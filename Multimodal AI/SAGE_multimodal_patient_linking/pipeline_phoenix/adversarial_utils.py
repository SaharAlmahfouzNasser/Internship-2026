"""Notebook 18: stage 1 of the shared space (notebook 07) with an adversarial site head.

The shared embedding of every modality is passed through a gradient-reversal layer into a small classifier that predicts the tissue source
site (hospital). The classifier is trained to predict the site; the reversed gradient trains the modality heads to make that impossible,
so the embedding keeps what is needed to match a patient's modalities and loses what identifies the hospital. The reversal strength
`lam_max` ramps up from 0 during training (Ganin and Lempitsky, 2015). lam_max = 0 is the control: same code, no reversed gradient.
"""
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

import alignment_utils as A


class _GradReverse(torch.autograd.Function):
    @staticmethod
    def forward(ctx, x, lam):
        ctx.lam = float(lam)
        return x.view_as(x)

    @staticmethod
    def backward(ctx, g):
        return -ctx.lam * g, None


def _scale():
    return nn.Parameter(torch.tensor(np.log(1 / 0.07), dtype=torch.float32))


def train_star_adv(R, hub, spokes, cfg, site_labels, lam_max, seed=0, adv_hidden=64):
    """Same model and loss as joint_space_utils.train_star (one head per modality, spokes aligned to the hub with InfoNCE), plus the
    adversarial site head. site_labels: array over ALL patient positions (strings or ints). Returns (heads, info); info['adv_train_acc'] is the
    site classifier's accuracy on the training patients at the end (it should fall toward the guess level when the reversal works)."""
    torch.manual_seed(seed)
    spokes = [s for s in spokes if s in R and s != hub]
    heads = {m: A.Head(R[m]["Xtr"].shape[1], cfg["dim"], None, cfg["dropout"]) for m in [hub] + spokes}
    X = {m: A._tensor(R[m]["Xtr"]) for m in heads}
    hpos = {p: i for i, p in enumerate(R[hub]["itr"])}
    pos, scales = {}, {}
    for s in list(spokes):
        spos = {p: i for i, p in enumerate(R[s]["itr"])}
        common = [p for p in R[hub]["itr"] if p in spos]
        if len(common) < 20:
            spokes.remove(s)
            continue
        pos[s] = (torch.tensor(np.array([hpos[p] for p in common])), torch.tensor(np.array([spos[p] for p in common])))
        scales[s] = _scale()
    all_train = np.unique(np.concatenate([R[m]["itr"] for m in heads]))
    classes = {c: i for i, c in enumerate(np.unique(site_labels[all_train]))}
    ysite = {m: torch.tensor([classes[c] for c in site_labels[R[m]["itr"]]]) for m in heads}
    adv = nn.Sequential(nn.Linear(cfg["dim"], adv_hidden), nn.ReLU(), nn.Linear(adv_hidden, len(classes)))
    params = [p for m in heads for p in heads[m].parameters()] + list(scales.values()) + list(adv.parameters())
    opt = torch.optim.AdamW(params, lr=cfg["lr"], weight_decay=cfg["wd"])
    E = cfg["epochs"]
    for ep in range(E):
        lam = lam_max * (2.0 / (1.0 + np.exp(-10.0 * ep / E)) - 1.0)
        for m in heads:
            heads[m].train()
        adv.train()
        opt.zero_grad()
        zs = {m: heads[m](X[m]) for m in heads}
        nce = sum(A.info_nce(zs[hub][pos[s][0]], zs[s][pos[s][1]], scales[s]) for s in spokes)
        adv_loss = sum(F.cross_entropy(adv(_GradReverse.apply(zs[m], lam)), ysite[m]) for m in heads) / len(heads)
        (nce + adv_loss).backward()
        opt.step()
    for m in heads:
        heads[m].eval()
    adv.eval()
    with torch.no_grad():
        acc = float(np.mean([(adv(heads[m](X[m])).argmax(1) == ysite[m]).float().mean().item() for m in heads]))
    return heads, dict(adv_train_acc=acc, n_sites=len(classes))
