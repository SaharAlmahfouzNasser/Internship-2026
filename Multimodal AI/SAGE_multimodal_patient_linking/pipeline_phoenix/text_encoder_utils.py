"""Helpers for notebook 13: does a text space that is native to the slide encoder (CONCH's or KEEP's own text encoder) give a better text
anchor than the GatorTron and BGE embeddings used so far?

Background. CONCH and KEEP are vision-language models: an image encoder whose projected output lives in the same space as the output of their own
text encoder. Notebook 01 saved those projected slide vectors (CONCH 512-d, KEEP 768-d). Text anchoring so far used GatorTron or BGE sentence
embeddings, which have nothing to do with the slide encoders' space. If text anchoring lost to direct alignment only because the text could not
be matched to the slides, the slide encoders' own text towers might do better. This module provides:
  - the sentence embeddings from CONCH's and KEEP's text towers (needs their weights and packages; not testable without them);
  - training-free retrieval between the projected slide vectors and the sentence embeddings of the same patients ("zero-shot");
  - the same retrieval after centering, and a shuffled control;
  - a grid of trained text-to-slide alignments (fixed settings) for every slide vector x text source;
  - a grid of text-anchored gene-to-slide alignments for every text source.
Both text towers have short limits (CONCH about 127 tokens, KEEP 256): longer sentences are truncated, and the number truncated is reported.
"""
import time
from pathlib import Path

import numpy as np
import safe_io as SIO
import pandas as pd

import unpaired_utils as U


def l2n(x):
    x = np.asarray(x, np.float64)
    return x / np.clip(np.linalg.norm(x, axis=1, keepdims=True), 1e-10, None)


def site_center(X, sites, min_n=5):
    """Subtract each site's mean (sites with at least min_n patients); unsupervised, as in notebooks 04 and 07."""
    X = np.asarray(X, np.float64).copy()
    sites = np.asarray(sites)
    for s_ in np.unique(sites):
        m = sites == s_
        if m.sum() >= min_n:
            X[m] -= X[m].mean(0)
    return X


# ----------------------------------------------------------------------------- sentences
def molecular_sentences(mut, cna, patients, mut_candidates, amp_candidates, del_candidates, mut_min_frac=0.04, cna_min_frac=0.04, cna_max_frac=0.70):
    """The molecular sentence of notebooks 08 and 09: non-silent mutations, amplifications and deep deletions among known bladder-cancer genes.
    mut: patients x genes (>0 = mutated); cna: patients x genes (GISTIC; >=2 amplification, <=-2 deletion). Returns a Series (NaN without data)."""
    amp = [g for g in amp_candidates if g in cna.columns and cna_min_frac <= float((cna[g] >= 2).mean()) <= cna_max_frac]
    dele = [g for g in del_candidates if g in cna.columns and cna_min_frac <= float((cna[g] <= -2).mean()) <= cna_max_frac]
    mg = sorted(g for g in mut_candidates if g in mut.columns and float(mut[g].mean()) >= mut_min_frac)

    def one(p):
        if p not in mut.index or p not in cna.index:
            return np.nan
        m = [g for g in mg if mut.at[p, g] > 0]
        a = [g for g in amp if cna.at[p, g] >= 2]
        d = [g for g in dele if cna.at[p, g] <= -2]
        return (f"Somatic non-silent mutations: {', '.join(m) if m else 'none'}. Copy-number amplification: {', '.join(a) if a else 'none'}. "
                f"Copy-number deletion: {', '.join(d) if d else 'none'}.")
    return pd.Series({p: one(p) for p in patients})


# ----------------------------------------------------------------------------- the two text towers (need the model weights)
def embed_conch(texts, device="cuda", batch_size=32):
    """Sentence embeddings from CONCH's own text encoder (same space as CONCH's projected image vectors). Returns (embeddings, n_truncated)."""
    import torch
    from conch.open_clip_custom import create_model_from_pretrained, get_tokenizer, tokenize
    model, _ = create_model_from_pretrained("conch_ViT-B-16", checkpoint_path="hf_hub:MahmoodLab/conch")
    model = model.eval().to(device)
    tok = get_tokenizer()
    try:
        n_trunc = int(sum(len(tok(t)["input_ids"]) > 127 for t in texts))
    except Exception:
        n_trunc = -1                                   # could not count; the tokenizer truncates anyway
    out = []
    with torch.no_grad():
        for i in range(0, len(texts), batch_size):
            tokens = tokenize(texts=list(texts[i:i + batch_size]), tokenizer=tok).to(device)
            out.append(model.encode_text(tokens).float().cpu().numpy())
    del model
    return l2n(np.vstack(out)).astype(np.float32), n_trunc


def embed_keep(texts, device="cuda", batch_size=32, max_length=256):
    """Sentence embeddings from KEEP's own text encoder (same space as KEEP's projected image vectors). Returns (embeddings, n_truncated).
    Loading goes through wsi_utils.load_encoder so that the timm LayerScale patch used for the image side is applied."""
    import torch
    from transformers import AutoTokenizer
    import wsi_utils as W
    enc = W.load_encoder("keep", device)
    model = enc.model
    tok = AutoTokenizer.from_pretrained("Astaxanthin/KEEP", trust_remote_code=True)
    n_trunc = int(sum(len(tok(t)["input_ids"]) > max_length for t in texts))
    out = []
    with torch.no_grad():
        for i in range(0, len(texts), batch_size):
            ti = tok(list(texts[i:i + batch_size]), max_length=max_length, padding="max_length", truncation=True, return_tensors="pt").to(device)
            out.append(model.encode_text(ti).float().cpu().numpy())
    del model, enc
    return l2n(np.vstack(out)).astype(np.float32), n_trunc


# ----------------------------------------------------------------------------- training-free retrieval in the native space
def zero_shot(slide_vecs, text_vecs, sites, schemes=("random", "site"), n_repeats=2, n_splits=5, center=True, shuffle_seed=0):
    """Retrieval between slide vectors and the sentence embeddings of the same patients with NO training, on the held-out pools of the same
    folds the trained methods use (so chance and numbers are comparable: about 5 / 76 for top-5). Rows: raw cosine, cosine after subtracting the
    training patients' mean of each side (removes the shared offset between image and text vectors), and a shuffled control (the test
    patients' sentences permuted). slide_vecs, text_vecs: patients x d, same patient order; d may differ."""
    S_, T_ = np.asarray(slide_vecs, np.float64), np.asarray(text_vecs, np.float64)
    sites = np.asarray(sites)
    rows = []
    for scheme in schemes:
        for rep in range(n_repeats):
            for fold, (tr, te) in enumerate(U.make_splits(sites, scheme, n_splits, seed=rep)):
                variants = {"raw": (l2n(S_[te]), l2n(T_[te]))}
                if center:
                    variants["centered"] = (l2n(S_[te] - S_[tr].mean(0)), l2n(T_[te] - T_[tr].mean(0)))
                for name, (a, b) in variants.items():
                    if a.shape[1] != b.shape[1]:
                        raise ValueError(f"slide and text vectors must share a space (got {a.shape[1]} and {b.shape[1]})")
                    rows.append(dict(scheme=scheme, rep=rep, fold=fold, mode=name, **U.retrieval_scores(a @ b.T)))
                    if name == "raw":
                        perm = np.random.default_rng(shuffle_seed + 100 * rep + fold).permutation(len(te))
                        rows.append(dict(scheme=scheme, rep=rep, fold=fold, mode="shuffled_control", **U.retrieval_scores(a @ b[perm].T)))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- trained alignments, fixed settings
def trained_grid(slide_sets, text_sets, sites, schemes=("random", "site"), n_repeats=2, n_splits=5, seeds=(0, 1), n_pca=64, cfg=None,
                 out_path=None, log=print):
    """Direct contrastive text-to-slide alignment (the heads of notebooks 02 to 04, no tuning) for every slide vector x text source.
    slide_sets, text_sets: name -> patients x d arrays (all rows are the same patients, in the same order)."""
    import alignment_utils as A
    cfg = {**dict(dim=64, epochs=300, lr=1e-3, wd=1e-2, dropout=0.2), **(cfg or {})}
    out_path = Path(out_path) if out_path else None
    rows = pd.read_csv(out_path).to_dict("records") if out_path and out_path.exists() else []
    done = {r["key"] for r in rows}
    sites = np.asarray(sites)
    slide_sets = {k: site_center(v, sites) for k, v in slide_sets.items()}      # as in notebook 04: slide features site-centred, text as is
    t0 = time.time()
    for scheme in schemes:
        for rep in range(n_repeats):
            for fold, (tr, te) in enumerate(U.make_splits(sites, scheme, n_splits, seed=rep)):
                base = f"{scheme}|{rep}|{fold}"
                if f"{base}|DONE" in done:
                    continue
                new = []
                for sn, S_ in slide_sets.items():
                    for tn, T_ in text_sets.items():
                        P = U.reduce_pair(S_, T_, tr, te, n_pca, None, None, True)
                        for seed in seeds:
                            for shuf in (False, True) if seed == seeds[0] else (False,):
                                b_tr = P["b_tr"][np.random.default_rng(seed).permutation(len(tr))] if shuf else P["b_tr"]
                                ha, hb = A.train_direct(P["a_tr"], b_tr, dim=cfg["dim"], epochs=cfg["epochs"], lr=cfg["lr"], wd=cfg["wd"],
                                                        hidden=None, dropout=cfg["dropout"], seed=seed)
                                S = A.embed(ha, P["a_te"]) @ A.embed(hb, P["b_te"]).T
                                new.append(dict(key=f"{base}|{sn}|{tn}|{seed}|{int(shuf)}", scheme=scheme, rep=rep, fold=fold, slide=sn, text=tn,
                                                seed=seed, shuffled=shuf, **U.retrieval_scores(S)))
                rows.extend(new)
                rows.append(dict(key=f"{base}|DONE", slide="DONE"))
                done |= {r["key"] for r in new} | {f"{base}|DONE"}
                if out_path:
                    SIO.write_csv(pd.DataFrame(rows), out_path)
                log(f"  {base} done ({(time.time() - t0) / 60:.1f} min elapsed)")
    return pd.DataFrame(rows)


def anchored_grid(gene, slide, text_sets, sites, schemes=("random", "site"), n_repeats=2, n_splits=5, seeds=(0, 1), n_pca=64, top_var_gene=2000,
                  cfg=None, out_path=None, log=print):
    """Gene-to-slide retrieval through a text anchor: gene and slide are each aligned ONLY to the text embedding (they never see each other),
    for every text source; plus the direct gene-to-slide reference. Same folds and settings as notebook 02. gene, slide: patients x d arrays;
    text_sets: name -> patients x d arrays."""
    import alignment_utils as A
    cfg = {**dict(dim=64, epochs=300, lr=1e-3, wd=1e-2, dropout=0.2), **(cfg or {})}
    out_path = Path(out_path) if out_path else None
    rows = pd.read_csv(out_path).to_dict("records") if out_path and out_path.exists() else []
    done = {r["key"] for r in rows}
    sites = np.asarray(sites)
    gene, slide = site_center(gene, sites), site_center(slide, sites)               # as in notebook 04: gene and slide site-centred, text as is
    t0 = time.time()
    for scheme in schemes:
        for rep in range(n_repeats):
            for fold, (tr, te) in enumerate(U.make_splits(sites, scheme, n_splits, seed=rep)):
                base = f"{scheme}|{rep}|{fold}"
                if f"{base}|DONE" in done:
                    continue
                new = []
                P = U.reduce_pair(gene, slide, tr, te, n_pca, top_var_gene, None, True)
                for seed in seeds:
                    ha, hb = A.train_direct(P["a_tr"], P["b_tr"], dim=cfg["dim"], epochs=cfg["epochs"], lr=cfg["lr"], wd=cfg["wd"],
                                            hidden=None, dropout=cfg["dropout"], seed=seed)
                    S = A.embed(ha, P["a_te"]) @ A.embed(hb, P["b_te"]).T
                    new.append(dict(key=f"{base}|direct|{seed}", scheme=scheme, rep=rep, fold=fold, anchor="direct (no text)", seed=seed, **U.retrieval_scores(S)))
                    for tn, T_ in text_sets.items():
                        tr_red = U.Reducer2(n_pca, None, True).fit(T_[tr])
                        t_tr = tr_red.transform(T_[tr])
                        ga, gb, _ = A.train_anchored(P["a_tr"], P["b_tr"], t_tr, epochs=cfg["epochs"], lr=cfg["lr"], wd=cfg["wd"], hidden=None,
                                                     dropout=cfg["dropout"], seed=seed)
                        S = A.embed(ga, P["a_te"]) @ A.embed(gb, P["b_te"]).T
                        new.append(dict(key=f"{base}|{tn}|{seed}", scheme=scheme, rep=rep, fold=fold, anchor=tn, seed=seed, **U.retrieval_scores(S)))
                rows.extend(new)
                rows.append(dict(key=f"{base}|DONE", anchor="DONE"))
                done |= {r["key"] for r in new} | {f"{base}|DONE"}
                if out_path:
                    SIO.write_csv(pd.DataFrame(rows), out_path)
                log(f"  {base} done ({(time.time() - t0) / 60:.1f} min elapsed)")
    return pd.DataFrame(rows)


def summarize(df, group_cols, metric="top5"):
    """Mean over folds, repeats and seeds, with the fold spread, per group (rows marked DONE and shuffled controls excluded)."""
    d = df[df[group_cols[0]] != "DONE"]
    if "shuffled" in d:
        d = d[~d["shuffled"].astype(bool)]
    fold_mean = d.groupby(group_cols + ["scheme", "rep", "fold"])[[metric, "lift5", "foscttm"]].mean().reset_index()
    return fold_mean.groupby(group_cols + ["scheme"])[[metric, "lift5", "foscttm"]].agg(["mean", "std"]).round(3)
