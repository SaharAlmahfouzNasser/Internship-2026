"""Helpers for notebook 07c: does the projection into BGE need centered text targets, or can it be trained on the raw BGE vectors?

Notebook 07 trains the stage 2 projection W against BGE sentence embeddings with the training patients' mean removed and re-normalized
('centered'). Patient vectors then live in centered coordinates, and a knowledge-graph entity has to be shifted the same way before it
is compared with them. If W is trained against the raw BGE vectors instead, patient vectors land in the original BGE coordinates and
entities can be compared as they are. This module runs both on identical folds and identical stage 1 spaces, and adds a third
evaluation that shows what happens when centered patient vectors are compared with unshifted prompts (the mistake the shift avoids).

  centered                 W trained on centered sentence embeddings; prompts centered with the same mean
  raw                      W trained on raw (unit-length) sentence embeddings; prompts raw
  centered_W_raw_prompts   the centered W, but the word prompts are NOT shifted (grounding only)
"""
import itertools
import time

import numpy as np
import pandas as pd

import alignment_utils as A
import joint_space_utils as J


def _unit(X):
    return X / np.clip(np.linalg.norm(X, axis=-1, keepdims=True), 1e-8, None)


def run_raw_vs_centered(arr, mask, mask_t, sites, top_var, Traw, labels, prompts_raw, schemes, n_repeats, cfg=J.CFG, hub="gene",
                        spokes=("slide", "meth", "mirna", "rppa"), n_splits=5, log=print):
    """arr/mask: from joint_space_utils.stack_modalities (modalities only; a 'text' entry is ignored). mask_t: bool, which patients have a
    sentence. Traw: N x d raw BGE sentence embeddings. labels: name -> vector (1/0, -1 unknown); prompts_raw: name -> (positive prompt
    embeddings, negative prompt embeddings), raw BGE. Returns (pairs table, grounding table)."""
    pr_all, gd_all = [], []
    mods = [m for m in arr if m != "text"]
    t0 = time.time()
    for scheme in schemes:
        for rep in range(n_repeats):
            for fold, (tr, te) in enumerate(A.make_splits(np.arange(len(sites)), sites, scheme, n_splits, seed=rep)):
                meta = dict(scheme=scheme, repeat=rep, fold=fold)
                R = J.prep_fold({m: arr[m] for m in mods}, {m: mask[m] for m in mods}, top_var, tr, te, cfg["n_pca"])
                have = [m for m in mods if m in R]
                heads = J.train_star(R, hub, [s for s in spokes if s in R], cfg, seed=rep)
                Ztr, Zte = J.embed_all(heads, R, "tr"), J.embed_all(heads, R, "te")
                Tc, mu = J.text_targets(Traw, mask_t, tr)
                Tr_ = _unit(Traw)
                prompts_c = {k: (J.center_text(p, mu), J.center_text(n, mu)) for k, (p, n) in prompts_raw.items()}
                prompts_r = {k: (_unit(p), _unit(n)) for k, (p, n) in prompts_raw.items()}
                pairs_all = list(itertools.combinations([m for m in have if m in Zte], 2)) + [(m, "text") for m in have if m in Zte]
                te_t = te[mask_t[te]]
                projections = {}
                for name, T in (("centered", Tc), ("raw", Tr_)):
                    pairs_tr = {}
                    for m in Ztr:
                        ok = mask_t[R[m]["itr"]]
                        pairs_tr[m] = (Ztr[m][ok], T[R[m]["itr"][ok]])
                    projections[name] = (J.train_projection(pairs_tr, cfg["dim"], T.shape[1], cfg, seed=rep), T)
                for name, prompts in (("centered", prompts_c), ("raw", prompts_r), ("centered_W_raw_prompts", prompts_r)):
                    proj, T = projections["raw" if name == "raw" else "centered"]
                    E = {m: (R[m]["ite"], J.apply_projection(proj, Zte[m])) for m in Zte}
                    if name != "centered_W_raw_prompts":
                        E["text"] = (te_t, T[te_t])
                        pr_all += J.eval_pairs(E, sites, pairs_all, name, meta)
                    glabels = {k: (labels[k], prompts[k]) for k in labels}
                    E_g = {m: v for m, v in E.items() if m != "text"}
                    gd_all += J.grounding_rows(E_g, glabels, prompts, meta, name)
                log(f"  {scheme} repeat {rep} fold {fold} done ({(time.time() - t0) / 60:.1f} min elapsed)")
    return pd.DataFrame(pr_all), pd.DataFrame(gd_all)


def group_of(pair_a, pair_b, hub="gene"):
    if "text" in (pair_a, pair_b):
        return "gene-text" if hub in (pair_a, pair_b) else "other modality-text"
    return "hub pairs (gene-x)" if hub in (pair_a, pair_b) else "non-hub pairs (x-y)"
