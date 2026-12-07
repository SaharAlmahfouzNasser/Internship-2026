"""Helpers for notebook 07: one shared embedding space for all modalities that is also a BGE text space (what the knowledge graph needs).

Four ways of getting every modality into the same space are compared on identical folds:

  pairwise_direct  one direct contrastive model per pair of modalities (no shared space; the reference for the best a pair can do)
  star_joint       stage 1 only: gene expression is the hub; every other modality is aligned to the hub's embedding (one shared
                   64-d space; text is not in it)
  two_stage_all    stage 1, then ONE linear projection from the joint space into BGE, trained on every modality's patients
  two_stage_hub    stage 1, then the same projection trained on gene-to-text pairs ONLY. Slides, methylation and the rest are never
                   paired with text: whatever text retrieval they get comes through the hub
  anchored_bge     each modality aligned only to the BGE embedding of the patient's clinical sentence (modalities never see each
                   other; the 'text-anchored' idea)

Text targets are the BGE embeddings with the training patients' mean subtracted and re-normalized (BGE vectors share a large common
component that otherwise swamps the contrastive loss). Entities from the knowledge graph must be given the same shift to be comparable.
Everything is fitted on the training patients of a fold and scored on its held-out patients.
"""
import itertools
import time
from pathlib import Path

import numpy as np
import safe_io as SIO
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F

import alignment_utils as A
import tuning_utils as TU

CFG = dict(dim=64, epochs=300, lr=1e-3, wd=1e-2, dropout=0.2, n_pca=64, center=True)


# ----------------------------------------------------------------------------- data
def stack_modalities(mods, patients):
    """mods: name -> DataFrame (patients x features). Returns name -> (N x d array, zeros where missing) and name -> bool mask."""
    arr, mask = {}, {}
    for m, df in mods.items():
        sub = df.reindex(patients)
        mask[m] = sub.notna().all(axis=1).to_numpy()
        arr[m] = sub.fillna(0).to_numpy(np.float64)
    return arr, mask


def center_by_site(arr, mask, sites):
    """Subtract each tissue source site's mean, per modality, using only the patients that have the modality (unsupervised)."""
    out = {}
    for m, X in arr.items():
        Y = X.copy()
        Y[mask[m]] = TU.site_center(X[mask[m]], sites[mask[m]])
        out[m] = Y
    return out


def prep_fold(arr, mask, top_var, tr, te, n_pca, min_train=30, min_test=5):
    """Per modality: fit the PCA reducer on the training patients that have the modality, transform train and test."""
    R = {}
    for m in arr:
        itr, ite = tr[mask[m][tr]], te[mask[m][te]]
        if len(itr) < min_train or len(ite) < min_test:
            continue
        red = A.Reducer(n_pca, top_var.get(m)).fit(arr[m][itr])
        R[m] = dict(itr=itr, ite=ite, Xtr=red.transform(arr[m][itr]), Xte=red.transform(arr[m][ite]))
    return R


def text_targets(Traw, mask_t, tr):
    """Centered, re-normalized text embeddings (training-patient mean removed). Returns (N x d array, mean)."""
    mu = Traw[tr[mask_t[tr]]].mean(0)
    Tc = Traw - mu
    Tc = Tc / np.clip(np.linalg.norm(Tc, axis=1, keepdims=True), 1e-8, None)
    return Tc, mu


def center_text(P, mu):
    P = P - mu
    return P / np.clip(np.linalg.norm(P, axis=-1, keepdims=True), 1e-8, None)


# ----------------------------------------------------------------------------- models
def _scale():
    return nn.Parameter(torch.tensor(np.log(1 / 0.07), dtype=torch.float32))


def train_star(R, hub, spokes, cfg, seed=0, shuffle=False):
    """Stage 1. One head per modality into a shared dim-d space; each spoke is aligned to the hub head with InfoNCE on the
    training patients that have both. shuffle=True breaks the spoke-to-hub pairing (control)."""
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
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
        ph = np.array([hpos[p] for p in common])
        ps = np.array([spos[p] for p in common])
        if shuffle:
            ps = ps[rng.permutation(len(ps))]
        pos[s] = (torch.tensor(ph), torch.tensor(ps))
        scales[s] = _scale()
    params = [p for m in [hub] + spokes for p in heads[m].parameters()] + list(scales.values())
    opt = torch.optim.AdamW(params, lr=cfg["lr"], weight_decay=cfg["wd"])
    for _ in range(cfg["epochs"]):
        for m in [hub] + spokes:
            heads[m].train()
        opt.zero_grad()
        zh = heads[hub](X[hub])
        loss = sum(A.info_nce(zh[pos[s][0]], heads[s](X[s])[pos[s][1]], scales[s]) for s in spokes)
        loss.backward()
        opt.step()
    return {m: heads[m].eval() for m in [hub] + spokes}


@torch.no_grad()
def embed_all(heads, R, split):
    return {m: heads[m](A._tensor(R[m]["X" + split])).numpy() for m in heads if m in R}


def train_projection(pairs, d_in, d_out, cfg, seed=0, shuffle=False):
    """Stage 2. One linear map from the joint space into the text space. pairs: modality -> (Z, T) for the training patients that
    have that modality and a sentence (rows aligned). shuffle=True breaks the pairing with text (control)."""
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    proj, scale = nn.Linear(d_in, d_out), _scale()
    data = {}
    for m, (Z, T) in pairs.items():
        if len(Z) < 20:
            continue
        T = T[rng.permutation(len(T))] if shuffle else T
        data[m] = (A._tensor(Z), A._tensor(T))
    opt = torch.optim.AdamW(list(proj.parameters()) + [scale], lr=cfg["lr"], weight_decay=cfg["wd"])
    for _ in range(cfg["epochs"]):
        opt.zero_grad()
        loss = sum(A.info_nce(F.normalize(proj(Z), dim=-1), T, scale) for Z, T in data.values())
        loss.backward()
        opt.step()
    return proj.eval()


@torch.no_grad()
def apply_projection(proj, Z):
    return F.normalize(proj(A._tensor(Z)), dim=-1).numpy()


def train_anchored(R, mods, Tc, cfg, seed=0, shuffle=False):
    """Every modality aligned only to the text embedding of the same patient (never to each other)."""
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    d_t = Tc.shape[1]
    heads, data, scales = {}, {}, {}
    for m in mods:
        if m not in R:
            continue
        T = Tc[R[m]["itr"]]
        T = T[rng.permutation(len(T))] if shuffle else T
        heads[m] = A.Head(R[m]["Xtr"].shape[1], d_t, None, cfg["dropout"])
        data[m] = (A._tensor(R[m]["Xtr"]), A._tensor(T))
        scales[m] = _scale()
    params = [p for h in heads.values() for p in h.parameters()] + list(scales.values())
    opt = torch.optim.AdamW(params, lr=cfg["lr"], weight_decay=cfg["wd"])
    for _ in range(cfg["epochs"]):
        for h in heads.values():
            h.train()
        opt.zero_grad()
        loss = sum(A.info_nce(heads[m](X), T, scales[m]) for m, (X, T) in data.items())
        loss.backward()
        opt.step()
    return {m: h.eval() for m, h in heads.items()}


# ----------------------------------------------------------------------------- metrics
def hubness(S, k=10):
    """Skewness of how often each candidate appears in the queries' top-k lists (0 = even use; large positive = a few 'hub' candidates
    are retrieved for many queries) and the share of all top-k slots taken by the single most-retrieved candidate."""
    from scipy.stats import skew
    if S.shape[1] <= k:
        return float("nan"), float("nan")
    top = np.argsort(-S, axis=1)[:, :k]
    cnt = np.bincount(top.ravel(), minlength=S.shape[1])
    return float(skew(cnt)), float(cnt.max() / cnt.sum())


def eval_pairs(E, sites, pairs, method, meta, min_common=20):
    """E: modality -> (patient indices, unit-norm embeddings) in ONE shared space. Retrieval between every listed pair on the
    held-out patients that have both."""
    rows = []
    for a, b in pairs:
        if a not in E or b not in E:
            continue
        ia, Za = E[a]
        ib, Zb = E[b]
        common = np.intersect1d(ia, ib)
        if len(common) < min_common:
            continue
        S = Za[pd.Index(ia).get_indexer(common)] @ Zb[pd.Index(ib).get_indexer(common)].T
        r = A.retrieval_metrics(S, sites[common])
        sk_ab, mx_ab = hubness(S)
        sk_ba, mx_ba = hubness(S.T)
        rows.append(dict(meta, method=method, pair_a=a, pair_b=b, n_test=len(common), top1=r["top1"], top5=r["top5"],
                         chance_top5=r["chance_top5"], mrr=r["mrr"], same_site_top1=r["same_group_top1"],
                         same_site_chance=r["same_group_chance"], hub_skew=0.5 * (sk_ab + sk_ba), hub_max_share=0.5 * (mx_ab + mx_ba)))
    return rows


def modality_gap(E):
    """Distance between the centroids of different modalities' unit-norm embeddings (mean over modality pairs), and the mean
    length of a centroid (1 = all points of a modality identical, 0 = spread over the sphere)."""
    C = {m: Z.mean(0) for m, (_, Z) in E.items()}
    d = [np.linalg.norm(C[a] - C[b]) for a, b in itertools.combinations(C, 2)]
    return dict(gap=float(np.mean(d)) if d else float("nan"), centroid_norm=float(np.mean([np.linalg.norm(c) for c in C.values()])))


def grounding_rows(E, labels, prompts_c, meta, method):
    """Zero-shot label from words: score = mean cosine to the 'positive' prompts minus mean cosine to the 'negative' prompts,
    scored by AUC against the true label. prompts_c: label -> (pos prompt embeddings, neg prompt embeddings), already centered."""
    from sklearn.metrics import roc_auc_score
    rows = []
    for m, (idx, Z) in E.items():
        for name, (y, (pos, neg)) in labels.items():
            yy = y[idx]
            ok = yy >= 0
            if ok.sum() < 20 or len(set(yy[ok])) < 2 or min((yy[ok] == 0).sum(), (yy[ok] == 1).sum()) < 5:
                continue
            score = (Z @ pos.T).mean(1) - (Z @ neg.T).mean(1)
            rows.append(dict(meta, method=method, modality=m, label=name, auc=float(roc_auc_score(yy[ok], score[ok])), n=int(ok.sum())))
    return rows


def ceiling_rows(Ztr, Zte, R, labels, meta, min_train=8, min_test=5):
    """Supervised reference for grounding: logistic regression from the 64-d joint-space embedding to each label, trained on the
    training patients and scored (AUC) on the held-out ones. Shows how much label information the joint space holds at all, so
    the loss caused by going through text can be read off."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import roc_auc_score
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    rows = []
    for m in Ztr:
        for name, y in labels.items():
            ytr, yte = y[R[m]["itr"]], y[R[m]["ite"]]
            ktr, kte = ytr >= 0, yte >= 0
            if min((ytr[ktr] == 1).sum(), (ytr[ktr] == 0).sum()) < min_train or min((yte[kte] == 1).sum(), (yte[kte] == 0).sum()) < min_test:
                continue
            clf = make_pipeline(StandardScaler(), LogisticRegression(C=0.05, max_iter=300)).fit(Ztr[m][ktr], ytr[ktr])
            rows.append(dict(meta, method="supervised_ceiling", modality=m, label=name,
                             auc=float(roc_auc_score(yte[kte], clf.predict_proba(Zte[m][kte])[:, 1])), n=int(kte.sum())))
    return rows


# ----------------------------------------------------------------------------- the experiment
def run_joint(arr, mask, sites, top_var, Traw, labels, prompts_raw, schemes, n_repeats, cfg=CFG, hub="gene",
              spokes=("slide", "meth", "mirna", "rppa"), out_dir=None, n_splits=5, controls=True, reference=True, ceiling_labels=None):
    """Runs every method on the same folds. arr/mask: from stack_modalities (must include 'text': the reduced-input text features
    for the pairwise reference) -- Traw (N x d) is the raw BGE embedding used as target. Returns three DataFrames:
    pairs (retrieval), gap, grounding. With out_dir, finished folds are saved and skipped on a rerun.
    reference=False skips the one-model-per-pair reference (faster). ceiling_labels (name -> label vector) adds a supervised
    logistic-regression ceiling for those labels to the grounding table."""
    out_dir = Path(out_dir) if out_dir else None
    names = {k: pd.DataFrame() for k in ("pairs", "gap", "ground")}
    done = set()
    if out_dir:
        out_dir.mkdir(parents=True, exist_ok=True)
        for k in names:
            f = out_dir / f"joint_{k}.csv"
            if f.exists():
                names[k] = pd.read_csv(f)
        if len(names["pairs"]):
            done = set(map(tuple, names["pairs"][["scheme", "repeat", "fold"]].drop_duplicates().to_numpy().tolist()))
    mod_names = [m for m in arr if m != "text"]
    mask_t = mask["text"]
    all_mods = mod_names + ["text"]
    t0 = time.time()
    for scheme in schemes:
        for rep in range(n_repeats):
            splits = A.make_splits(np.arange(len(sites)), sites, scheme, n_splits, seed=rep)
            for fold, (tr, te) in enumerate(splits):
                if (scheme, rep, fold) in done:
                    continue
                meta = dict(scheme=scheme, repeat=rep, fold=fold)
                pr, gp, gd = [], [], []
                R = prep_fold(arr, mask, top_var, tr, te, cfg["n_pca"])
                Tc, mu = text_targets(Traw, mask_t, tr)
                prompts_c = {k: (center_text(p, mu), center_text(n, mu)) for k, (p, n) in prompts_raw.items()}
                glabels = {k: (labels[k], prompts_c[k]) for k in labels}
                have = [m for m in all_mods if m in R]
                text_te = (te[mask_t[te]], Tc[te[mask_t[te]]])

                # --- reference: one direct model per pair
                for a, b in (itertools.combinations(have, 2) if reference else []):
                    tr_c = np.intersect1d(R[a]["itr"], R[b]["itr"])
                    if len(tr_c) < 30:
                        continue
                    pa = pd.Index(R[a]["itr"]).get_indexer(tr_c)
                    pb = pd.Index(R[b]["itr"]).get_indexer(tr_c)
                    ha, hb = A.train_direct(R[a]["Xtr"][pa], R[b]["Xtr"][pb], dim=cfg["dim"], epochs=cfg["epochs"], lr=cfg["lr"],
                                            wd=cfg["wd"], hidden=None, dropout=cfg["dropout"], seed=rep)
                    E = {a: (R[a]["ite"], A.embed(ha, R[a]["Xte"])), b: (R[b]["ite"], A.embed(hb, R[b]["Xte"]))}
                    pr += eval_pairs(E, sites, [(a, b)], "pairwise_direct", meta)

                # --- stage 1: shared joint space around the hub
                pairs_mm = list(itertools.combinations([m for m in mod_names if m in R], 2))
                pairs_all = pairs_mm + [(m, "text") for m in mod_names if m in R]
                runs = [("", False)] + ([("_control", True)] if controls else [])
                for sfx, shuf in runs:
                    heads = train_star(R, hub, list(spokes), cfg, seed=rep, shuffle=shuf)
                    Ztr, Zte = embed_all(heads, R, "tr"), embed_all(heads, R, "te")
                    E_joint = {m: (R[m]["ite"], Zte[m]) for m in Zte}
                    pr += eval_pairs(E_joint, sites, pairs_mm, "star_joint" + sfx, meta)
                    if not sfx:
                        gp.append(dict(meta, method="star_joint", **modality_gap(E_joint)))
                        if ceiling_labels:
                            gd += ceiling_rows(Ztr, Zte, R, ceiling_labels, meta)

                    # --- stage 2: projection into BGE (all modalities / hub only)
                    for name, use in (("two_stage_all", list(Ztr)), ("two_stage_hub", [hub])):
                        if sfx and name == "two_stage_hub":
                            continue
                        pairs_tr = {}
                        for m in use:
                            ok = mask_t[R[m]["itr"]]
                            pairs_tr[m] = (Ztr[m][ok], Tc[R[m]["itr"][ok]])
                        proj = train_projection(pairs_tr, cfg["dim"], Tc.shape[1], cfg, seed=rep, shuffle=shuf)
                        E = {m: (R[m]["ite"], apply_projection(proj, Zte[m])) for m in Zte}
                        E["text"] = text_te
                        pr += eval_pairs(E, sites, pairs_all, name + sfx, meta)
                        if not sfx:
                            gp.append(dict(meta, method=name, **modality_gap(E)))
                        gd += grounding_rows(E, glabels, prompts_c, meta, name + sfx)

                # --- anchored to text only
                for sfx, shuf in runs:
                    heads = train_anchored(R, mod_names, Tc, cfg, seed=rep, shuffle=shuf)
                    E = {m: (R[m]["ite"], A.embed(h, R[m]["Xte"])) for m, h in heads.items()}
                    E["text"] = text_te
                    pr += eval_pairs(E, sites, pairs_all, "anchored_bge" + sfx, meta)
                    if not sfx:
                        gp.append(dict(meta, method="anchored_bge", **modality_gap(E)))
                    gd += grounding_rows(E, glabels, prompts_c, meta, "anchored_bge" + sfx)
                gd += grounding_rows({"text": text_te}, glabels, prompts_c, meta, "text_itself")

                for k, new in (("pairs", pr), ("gap", gp), ("ground", gd)):
                    names[k] = pd.concat([names[k], pd.DataFrame(new)], ignore_index=True)
                if out_dir:
                    for k in names:
                        SIO.write_csv(names[k], out_dir / f"joint_{k}.csv")
                print(f"  {scheme} repeat {rep} fold {fold} done ({(time.time() - t0) / 60:.1f} min elapsed)", flush=True)
    return names["pairs"], names["gap"], names["ground"]
