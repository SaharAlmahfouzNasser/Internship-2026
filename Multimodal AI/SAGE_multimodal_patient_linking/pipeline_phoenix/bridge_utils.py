"""Notebook 14: can a text anchor link two modalities that were never recorded on the same patients?

Setting simulated inside TCGA-BLCA (every patient really has gene expression, a slide and clinical text):
  - the TRAINING patients are split into two disjoint cohorts: cohort A keeps only (slide, text), cohort B keeps only (gene, text);
    nobody in the training data has both gene and slide
  - TEST patients are held out and have both; they are used only to score gene <-> slide retrieval
Methods (all trained on the same folds):
  bridge                text-anchored: slide head trained to match text on cohort A, gene head trained to match text on cohort B;
                        gene and slide are then compared in text space (they never meet in training)
  bridge_shuffled_text  the same with the text shuffled inside each cohort (the text-slide and text-gene links are broken; must be chance)
  direct_k              direct contrastive alignment trained on k patients who do have both modalities (k = 10, 25, 50, 100)
  procrustes_k          the orthogonal map from the same k pairs (the few-pair method of notebook 11)
  hybrid_k              the bridge plus a direct contrastive term on the same k pairs
  direct_all            reference: direct alignment on all training patients' pairs (what we would do if everybody had both)
  anchored_all          reference: the old text-anchored setting (all training patients have all three; notebooks 02 and 04)
"""
import time
from pathlib import Path

import numpy as np
import safe_io as SIO
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F

import alignment_utils as A          # Head, info_nce, train_direct, embed, Reducer, retrieval_metrics (needs torch)
import unpaired_utils as U           # PairedProcrustes, Reducer2

K_GRID = (10, 25, 50, 100)


def site_center(X, sites, min_n=5):
    """Subtract each site's mean (sites with at least min_n patients); unsupervised, as in notebooks 04, 07 and 12."""
    X = np.asarray(X, np.float64).copy()
    sites = np.asarray(sites)
    for s_ in np.unique(sites):
        m = sites == s_
        if m.sum() >= min_n:
            X[m] -= X[m].mean(0)
    return X


def split_groups(tr, sites, mode, seed):
    """Split the training patients (indices) into two disjoint cohorts A (slide + text only) and B (gene + text only).
    random: shuffled halves. by_site: whole tissue source sites go to one cohort or the other (each site to the currently smaller cohort),
    so the two cohorts are different hospitals, as two separate datasets would be."""
    tr = np.asarray(tr)
    rng = np.random.default_rng(seed)
    if mode == "random":
        p = rng.permutation(tr)
        h = len(p) // 2
        return np.sort(p[:h]), np.sort(p[h:])
    if mode == "by_site":
        s_tr = np.asarray(sites)[tr]
        uniq = np.unique(s_tr)
        rng.shuffle(uniq)
        a, b = [], []
        for s_ in uniq:
            (a if len(a) <= len(b) else b).extend(tr[s_tr == s_].tolist())
        return np.sort(np.array(a)), np.sort(np.array(b))
    raise ValueError(mode)


def train_bridge(XsA, TA, XgB, TB, XsK=None, XgK=None, epochs=300, lr=1e-3, wd=1e-2, dropout=0.2, seed=0, k_weight=1.0):
    """Text-anchored training on two DISJOINT cohorts. The slide head is pulled towards the text vectors of cohort A, the gene head towards
    the text vectors of cohort B (symmetric InfoNCE each). With XsK / XgK (k patients who have both) a direct contrastive term between the
    two heads' outputs is added (the hybrid). Returns (slide head, gene head); both output unit vectors in the text space."""
    torch.manual_seed(seed)
    XsA, TA, XgB, TB = A._tensor(XsA), A._tensor(TA), A._tensor(XgB), A._tensor(TB)
    d_t = TA.shape[1]
    hs, hg = A.Head(XsA.shape[1], d_t, None, dropout), A.Head(XgB.shape[1], d_t, None, dropout)
    ss, sg, sk = [nn.Parameter(torch.tensor(np.log(1 / 0.07), dtype=torch.float32)) for _ in range(3)]
    params = list(hs.parameters()) + list(hg.parameters()) + [ss, sg, sk]
    opt = torch.optim.AdamW(params, lr=lr, weight_decay=wd)
    zA, zB = F.normalize(TA, dim=-1), F.normalize(TB, dim=-1)
    use_k = XsK is not None and len(XsK) > 1
    if use_k:
        XsK, XgK = A._tensor(XsK), A._tensor(XgK)
    for _ in range(epochs):
        hs.train(); hg.train()
        opt.zero_grad()
        loss = A.info_nce(hs(XsA), zA, ss) + A.info_nce(hg(XgB), zB, sg)
        if use_k:
            loss = loss + k_weight * A.info_nce(hg(XgK), hs(XsK), sk)
        loss.backward(); opt.step()
    hs.eval(); hg.eval()
    return hs, hg


def _unit(x):
    x = np.asarray(x, np.float64)
    return x / np.clip(np.linalg.norm(x, axis=1, keepdims=True), 1e-10, None)


def run_fold(xg, xs, T_by_name, sites, tr, te, A_idx, B_idx, K_order, cfg, k_grid, top_var_gene, seed, with_reference):
    """All methods for one outer fold. xg, xs: site-centred gene and slide matrices (patients x features); T_by_name: text name -> patients x dim.
    Reducers use only unlabeled rows of their own modality: gene on cohort B, slide on cohort A, text on A and B (text exists for both)."""
    n_pca = cfg["n_pca"]
    kw = dict(epochs=cfg["epochs"], lr=cfg["lr"], wd=cfg["wd"], dropout=cfg["dropout"], seed=seed)
    rows = []
    rg = A.Reducer(n_pca, top_var_gene).fit(xg[B_idx])
    rs = A.Reducer(n_pca).fit(xs[A_idx])
    Gte, Ste = rg.transform(xg[te]), rs.transform(xs[te])
    ste = sites[te]

    def add(method, text, k, S, halves):
        rows.append(dict(method=method, text=text, k=k, halves=halves, **A.retrieval_metrics(S, ste)))

    # --- methods that need no text: direct and Procrustes on k patients who have both
    pg = U.Reducer2(n_pca, top_var_gene, False).fit(xg[B_idx])         # Procrustes works on non-whitened components (notebook 11)
    ps = U.Reducer2(n_pca, None, False).fit(xs[A_idx])
    for k in k_grid:
        K = K_order[:k]
        hg, hs = A.train_direct(rg.transform(xg[K]), rs.transform(xs[K]), dim=n_pca, hidden=None, **kw)
        add("direct_k", "none", k, A.embed(hg, Gte) @ A.embed(hs, Ste).T, "cohorts")
        pp = U.PairedProcrustes().fit(pg.transform(xg[K]), ps.transform(xs[K]), pg.transform(xg[B_idx]), ps.transform(xs[A_idx]))
        add("procrustes_k", "none", k, pp.similarity(pg.transform(xg[te]), ps.transform(xs[te])), "cohorts")
    if with_reference:
        rg2 = A.Reducer(n_pca, top_var_gene).fit(xg[tr])
        rs2 = A.Reducer(n_pca).fit(xs[tr])
        hg, hs = A.train_direct(rg2.transform(xg[tr]), rs2.transform(xs[tr]), dim=n_pca, hidden=None, **kw)
        add("direct_all", "none", 0, A.embed(hg, rg2.transform(xg[te])) @ A.embed(hs, rs2.transform(xs[te])).T, "ref")

    # --- methods that use text
    AB = np.union1d(A_idx, B_idx)
    rng = np.random.default_rng(seed + 1000)
    for tname, T in T_by_name.items():
        rt = A.Reducer(n_pca).fit(T[AB])
        tA, tB = rt.transform(T[A_idx]), rt.transform(T[B_idx])
        XsA, XgB = rs.transform(xs[A_idx]), rg.transform(xg[B_idx])
        hs, hg = train_bridge(XsA, tA, XgB, tB, **kw)
        add("bridge", tname, 0, A.embed(hg, Gte) @ A.embed(hs, Ste).T, "cohorts")
        hs0, hg0 = train_bridge(XsA, tA[rng.permutation(len(tA))], XgB, tB[rng.permutation(len(tB))], **kw)
        add("bridge_shuffled_text", tname, 0, A.embed(hg0, Gte) @ A.embed(hs0, Ste).T, "cohorts")
        for k in k_grid:
            K = K_order[:k]
            hsk, hgk = train_bridge(XsA, tA, XgB, tB, XsK=rs.transform(xs[K]), XgK=rg.transform(xg[K]), **kw)
            add("hybrid_k", tname, k, A.embed(hgk, Gte) @ A.embed(hsk, Ste).T, "cohorts")
        if with_reference:
            rt2 = A.Reducer(n_pca).fit(T[tr])
            t_all = rt2.transform(T[tr])
            hs2, hg2 = train_bridge(rs2.transform(xs[tr]), t_all, rg2.transform(xg[tr]), t_all, **kw)
            add("anchored_all", tname, 0, A.embed(hg2, rg2.transform(xg[te])) @ A.embed(hs2, rs2.transform(xs[te])).T, "ref")
    return rows


def run_grid(gene, slides_by_enc, texts, sites, schemes=("random", "site"), halves_modes=("random", "by_site"), n_repeats=1, n_splits=5,
             n_pca_list=(32, 64), k_grid=K_GRID, top_var_gene=2000, cfg=None, out_path=None, log=print):
    """gene: patients x genes array; slides_by_enc: encoder -> patients x dim array; texts: name -> patients x dim array (all in the same patient
    order as `sites`). Results are appended to out_path (CSV) after every fold and finished folds are skipped on a rerun."""
    cfg0 = {**dict(epochs=300, lr=1e-3, wd=1e-2, dropout=0.2), **(cfg or {})}
    out_path = Path(out_path) if out_path else None
    rows = pd.read_csv(out_path).to_dict("records") if out_path and out_path.exists() else []
    done = {r["key"] for r in rows if str(r.get("method")) == "DONE"}
    sites = np.asarray(sites)
    xg = site_center(gene, sites)
    t0 = time.time()
    for enc, xs_raw in slides_by_enc.items():
        xs = site_center(xs_raw, sites)
        for n_pca in n_pca_list:
            c = dict(cfg0, n_pca=n_pca)
            for scheme in schemes:
                for rep in range(n_repeats):
                    for fold, (tr, te) in enumerate(U.make_splits(sites, scheme, n_splits, seed=rep)):
                        K_order = np.random.default_rng(rep * 100 + fold).permutation(tr)
                        for hi, halves in enumerate(halves_modes):
                            key = f"{enc}|{n_pca}|{scheme}|{halves}|{rep}|{fold}|DONE"
                            if key in done:
                                continue
                            A_idx, B_idx = split_groups(tr, sites, halves, seed=rep * 100 + fold)
                            if min(len(A_idx), len(B_idx)) <= n_pca + 1:
                                log(f"  skipped {key}: a cohort has {min(len(A_idx), len(B_idx))} patients, too few for {n_pca} components")
                                continue
                            new = run_fold(xg, xs, texts, sites, tr, te, A_idx, B_idx, K_order, c, k_grid, top_var_gene, rep, with_reference=(hi == 0))
                            meta = dict(enc=enc, n_pca=n_pca, scheme=scheme, rep=rep, fold=fold, n_A=len(A_idx), n_B=len(B_idx), n_test=len(te))
                            for r in new:
                                r.update(meta)
                                if r["halves"] == "cohorts":
                                    r["halves"] = halves
                                r["key"] = f"{enc}|{n_pca}|{scheme}|{r['halves']}|{rep}|{fold}|{r['method']}|{r['text']}|{r['k']}"
                            rows.extend(new)
                            rows.append(dict(key=key, method="DONE"))
                            done.add(key)
                            if out_path:
                                SIO.write_csv(pd.DataFrame(rows), out_path)
                            log(f"  {enc} npca={n_pca} {scheme} rep{rep} fold{fold} halves={halves} done ({(time.time() - t0) / 60:.1f} min elapsed)")
    return pd.DataFrame(rows)


def long_table(df):
    d = df[df.method != "DONE"].copy()
    d["label"] = d.method + np.where(d.k.fillna(0).astype(int) > 0, "_" + d.k.fillna(0).astype(int).astype(str), "")
    return d


def contrasts(df, primary_text, primary_npca=32, primary_enc=None, rule_gain=0.05, rule_share=0.8, metric="top5"):
    """Fold-paired comparisons (mean over folds; folds are the paired unit). Returns a dict of tables and the pre-specified verdict:
    the bridge 'works' if, for the primary text and settings, its mean top-5 beats the shuffled-text control by at least `rule_gain` and is
    better in at least `rule_share` of the folds, in both split schemes and both cohort-split modes."""
    d = long_table(df)
    d = d[(d.text == primary_text) | (d.text == "none")]
    if primary_enc is not None:
        d = d[d.enc == primary_enc]
    d = d[d.n_pca == primary_npca]
    idx = ["enc", "scheme", "halves", "rep", "fold"]
    ref = d[d.halves == "ref"]
    d = d[d.halves != "ref"]
    wide = d.pivot_table(index=idx, columns="label", values=metric)
    out = {}

    rows, verdict = [], {}
    for (enc, scheme, halves), g in wide.groupby(level=["enc", "scheme", "halves"]):
        w = g
        diff = (w["bridge"] - w["bridge_shuffled_text"]).dropna()
        ok = bool(diff.mean() >= rule_gain and (diff > 0).mean() >= rule_share)
        rows.append(dict(enc=enc, scheme=scheme, halves=halves, bridge=round(w["bridge"].mean(), 3),
                         shuffled_text=round(w["bridge_shuffled_text"].mean(), 3), mean_gain=round(diff.mean(), 3),
                         folds_better=f"{int((diff > 0).sum())}/{len(diff)}", fold_sd=round(diff.std(), 3), meets_rule=ok))
        verdict[(enc, scheme, halves)] = ok
    out["bridge_vs_control"] = pd.DataFrame(rows)

    rows = []
    ks = sorted({int(c.split("_")[-1]) for c in wide.columns if c.startswith("direct_k_")})
    for (enc, scheme, halves), w in wide.groupby(level=["enc", "scheme", "halves"]):
        for k in ks:
            r = dict(enc=enc, scheme=scheme, halves=halves, k=k, bridge=round(w["bridge"].mean(), 3), direct_k=round(w[f"direct_k_{k}"].mean(), 3),
                     procrustes_k=round(w[f"procrustes_k_{k}"].mean(), 3), hybrid_k=round(w[f"hybrid_k_{k}"].mean(), 3))
            for a, b, name in (("bridge", f"direct_k_{k}", "bridge_minus_direct"), ("bridge", f"procrustes_k_{k}", "bridge_minus_procrustes"),
                               (f"hybrid_k_{k}", f"direct_k_{k}", "hybrid_minus_direct")):
                diff = (w[a] - w[b]).dropna()
                r[name] = round(diff.mean(), 3); r[name + "_folds"] = f"{int((diff > 0).sum())}/{len(diff)}"
            rows.append(r)
    out["by_k"] = pd.DataFrame(rows)
    out["reference"] = ref.groupby(["enc", "scheme", "label"])[metric].mean().round(3).unstack("label") if len(ref) else pd.DataFrame()
    out["verdict"] = verdict
    return out


def self_test(n=300, seed=0, log=print):
    """Does the code do what it should? Synthetic data in which gene, slide and text all carry the same latent patient factors: the bridge must
    clearly beat its shuffled-text control, and a text made of pure noise must not. Runs in well under a minute."""
    import tempfile
    rng = np.random.default_rng(seed)
    z = rng.normal(size=(n, 8))
    sites = np.array([f"{i:02d}" for i in rng.integers(0, 10, n)])
    gene = z @ rng.normal(size=(8, 400)) + rng.normal(size=(n, 400)) * 1.0
    slide = z @ rng.normal(size=(8, 200)) + rng.normal(size=(n, 200)) * 1.0
    texts = {"informative": z @ rng.normal(size=(8, 60)) + rng.normal(size=(n, 60)) * 0.7, "noise": rng.normal(size=(n, 60))}
    out = Path(tempfile.mkdtemp()) / "selftest.csv"
    df = run_grid(gene, {"slide": slide}, texts, sites, schemes=("random",), halves_modes=("random",), n_repeats=1, n_splits=3, n_pca_list=(16,),
                  k_grid=(10, 25), top_var_gene=300, cfg=dict(epochs=300), out_path=out, log=lambda m: None)
    d = long_table(df)
    res = d[d.method.isin(["bridge", "bridge_shuffled_text"])].groupby(["text", "method"])["top5"].mean().unstack().round(3)
    log(res.to_string())
    ok = res.loc["informative", "bridge"] > res.loc["informative", "bridge_shuffled_text"] + 0.3 and res.loc["noise", "bridge"] < res.loc["informative", "bridge"] - 0.3
    return ok, res
