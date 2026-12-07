"""Run 12 (Nov 27): missing-modality Case 2, a dataset with NO omics. Plan and rules: run12_no_omics_plan.md (fixed before running,
reviewed by three judges). Same patients, folds, queries, key features and retained-signal metric as run 10; the POOL is also
represented without omics.

Arms (query and pool in the same representation):
  R          raw slide features (hospital-centered, PCA 64 fitted on training patients), cosine
  BORROW     slide head of the gene-hub space trained on the training patients WITH omics (within-TCGA best case of borrowing)
  ST         slide head of a space trained on slide <-> clinical text only (clean sentence: no histologic subtype, no TMB)
  controls   BORROW_shuf (gene-slide head trained on shuffled pairs), ST_shuf (slide-text head on shuffled pairs),
             ST_full (as ST with the full sentence), T (clean text only; reference, outside the rule)
  full       all five modalities in the gene-hub space, pool with what it has (the run 10 reference; denominator)

Usage: python run12_no_omics.py <out dir> [--smoke]
"""
import os
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alignment_utils as A
import clinical_text as CT
import joint_space_utils as J
import run1_frozen_shared as R1
import run10_missing_modality as R10
import safe_io
import tcga_preproc_check as TP

TEXT = Path(os.environ.get("SAGE_TEXT", os.path.expanduser("~/scratch/text_emb")))
MODS, K = R1.MODS5, 5
ARMS = ["R", "BORROW", "ST", "BORROW_shuf", "ST_shuf", "ST_full", "T"]
SENS_DROP = ["clin: papillary", "mut: FGFR3"]   # features the full sentence touches (subtype; FGFR3 tracks papillary/luminal tumours)
unit = R10.unit


def clean_text_embeddings(ids):
    """BGE-large CLS embeddings of the base sentence with histologic subtype and TMB removed (cached)."""
    f = TEXT / "emb_clean_bge.npy"
    clin = CT.load_clinical(TP.CBIO_DIR)
    c2 = clin.copy()
    c2["HISTOLOGICAL_SUBTYPE"], c2["TMB_NONSYNONYMOUS"] = np.nan, np.nan
    txt = CT.build_texts(c2, "base")
    if not f.exists():
        import torch
        import torch.nn.functional as F
        from transformers import AutoModel, AutoTokenizer
        tok = AutoTokenizer.from_pretrained("BAAI/bge-large-en-v1.5")
        mdl = AutoModel.from_pretrained("BAAI/bge-large-en-v1.5").eval()
        out = []
        with torch.no_grad():
            for i in range(0, len(txt), 16):
                enc = tok(list(txt.values[i:i + 16]), padding=True, truncation=True, max_length=512, return_tensors="pt")
                out.append(F.normalize(mdl(**enc).last_hidden_state[:, 0], dim=-1).numpy())
        safe_io.save_npy(np.concatenate(out), f) if hasattr(safe_io, "save_npy") else np.save(f, np.concatenate(out))
        txt.rename("text").to_csv(TEXT / "clinical_text_clean.csv", index_label="PATIENT_ID")
    E = pd.DataFrame(np.load(f), index=txt.index)
    print("clean sentence example:", txt.iloc[0], flush=True)
    assert not any("apillary" in t or "mutations/Mb" in t for t in txt.values), "subtype or TMB still in the clean sentence"
    full = pd.DataFrame(np.load(TEXT / "emb_base_bge.npy"), index=pd.read_csv(TEXT / "clinical_text_base.csv").PATIENT_ID)
    return E.reindex(ids).to_numpy(float), full.reindex(ids).to_numpy(float)


def text_anchor(T, tr):
    from sklearn.decomposition import PCA
    Tc = T - np.nanmean(T[tr], 0)
    ok = np.isfinite(Tc).all(1)
    P = np.full((len(T), 64), np.nan)
    P[ok] = PCA(n_components=64, random_state=0).fit(Tc[tr][ok[tr]]).transform(Tc[ok])
    return P / np.clip(np.linalg.norm(P, axis=1, keepdims=True), 1e-8, None)


def fold(arr, mask, tr, te, Tclean, Tfull, seed):
    R = J.prep_fold(arr, mask, R1.TOP_VAR, tr, te, J.CFG["n_pca"])
    heads = J.train_star(R, R1.HUB, R1.SPOKES, J.CFG, seed=seed)
    Ze = J.embed_all(heads, R, "te")
    full = {m: dict(zip(R[m]["ite"], unit(Ze[m]))) for m in MODS}
    s = R["slide"]
    pos_tr, pos_te = s["itr"], s["ite"]
    V = {"R": unit(s["Xte"]), "BORROW": unit(Ze["slide"])}
    g = R["gene"]
    common = np.intersect1d(g["itr"], pos_tr)
    gi, si = np.searchsorted(g["itr"], common), np.searchsorted(pos_tr, common)
    perm = np.random.default_rng(seed + 7).permutation(len(common))
    _, hb = A.train_direct(g["Xtr"][gi], s["Xtr"][si][perm], dim=64, seed=seed)
    V["BORROW_shuf"] = unit(A.embed(hb, s["Xte"]))
    for name, T in (("ST", Tclean), ("ST_full", Tfull)):
        P = text_anchor(T, tr)
        ok = np.isfinite(P[pos_tr]).all(1)
        _, hs = A.train_direct(P[pos_tr][ok], s["Xtr"][ok], dim=64, seed=seed)
        V[name] = unit(A.embed(hs, s["Xte"]))
        if name == "ST":
            p2 = np.random.default_rng(seed + 11).permutation(int(ok.sum()))
            _, hsh = A.train_direct(P[pos_tr][ok][p2], s["Xtr"][ok], dim=64, seed=seed)
            V["ST_shuf"] = unit(A.embed(hsh, s["Xte"]))
            V["T"] = np.nan_to_num(P[pos_te])
    return full, pos_te, V


def neighbours(full, pos_te, V, sites):
    pool_full = np.array(sorted(set().union(*[set(full[m]) for m in MODS])))
    Vf = unit(np.stack([np.mean([full[m][p] for m in MODS if p in full[m]], axis=0) for p in pool_full]))
    queries = [p for p in pos_te if all(p in full[m] for m in MODS)]
    rows = []
    at_f = {p: i for i, p in enumerate(pool_full)}
    at_s = {p: i for i, p in enumerate(pos_te)}
    for q in queries:
        reps = {"full": (Vf, at_f, pool_full, Vf[at_f[q]])}
        for a in ARMS:
            reps[a] = (V[a], at_s, pos_te, V[a][at_s[q]])
        for a, (M, at, pool, v) in reps.items():
            s = M @ v
            s[at[q]] = -np.inf
            nb = pool[np.argsort(-s)[:K]]
            rows.append(dict(q=q, arm=a, nb=nb, same=np.mean(sites[nb] == sites[q]), chance=(np.sum(sites[pool] == sites[q]) - 1) / (len(pool) - 1)))
    return rows


def main():
    out, smoke = Path(sys.argv[1]), "--smoke" in sys.argv
    out.mkdir(parents=True, exist_ok=True)
    ids, sites, (carr, mask), _, _, clin, gene = R10.raw_frozen()
    F = R1.features(ids, clin, gene)
    key = [k for k in R1.KEY if k in F.columns]
    extra = [c for c in ("clin: stage III-IV",) if c in F.columns]
    Y = F[key + extra].to_numpy(float)
    nk = len(key)
    Tclean, Tfull = clean_text_embeddings(ids)
    print(f"{len(ids)} patients; key features {key}; text missing {int(np.isnan(Tclean).any(1).sum())}", flush=True)
    seeds = (0,) if smoke else range(5)
    cache = out / ("cache_smoke.pkl" if smoke else "cache.pkl")
    done = pickle.load(open(cache, "rb")) if cache.exists() else {}
    for scheme in ("site", "random"):
        for s in seeds:
            if (scheme, s) in done:
                continue
            rows = []
            for f, (tr, te) in enumerate(A.make_splits(np.arange(len(ids)), sites, scheme, 5, seed=s)):
                if smoke and f:
                    break
                rows += neighbours(*fold(carr, mask, tr, te, Tclean, Tfull, 0), sites)
            done[scheme, s] = rows
            safe_io.dump_pickle(done, cache)
            print(f"  {scheme} seed {s} done ({len(rows)} rows)", flush=True)
    rng = np.random.default_rng(0)
    res = []
    for scheme in ("site", "random"):
        T = {}
        for s in seeds:
            d = pd.DataFrame(done[scheme, s])
            for a, gdf in d.groupby("arm"):
                with np.errstate(all="ignore"):
                    S = np.stack([np.nanmean(Y[n], axis=0) for n in gdf.nb])
                T.setdefault(a, {})[s] = (gdf.q.to_numpy(), S, gdf)
        qs = np.unique(np.concatenate([x[0] for x in T["full"].values()]))
        W = [rng.choice(qs, len(qs)) for _ in range(1000)]
        cols = {"six": list(range(nk)), "four": [i for i, k in enumerate(key) if k not in SENS_DROP]}
        for setname, cidx in cols.items():
            sub = lambda tab: {s: (q, S[:, cidx]) for s, (q, S, _) in tab.items()}
            Ys = Y[:, cidx]
            full = sub(T["full"])
            f0, bf = R10.signal(full, Ys), np.array([R10.signal(full, Ys, w) for w in W])
            boots = {}
            for a in ARMS:
                tab = sub(T[a])
                b = (np.array([R10.signal(tab, Ys, w) for w in W]) - 0.5) / (bf - 0.5)
                boots[a] = b
                g = pd.concat([x[2] for x in T[a].values()])
                res.append(dict(scheme=scheme, features=setname, arm=a, retained=(R10.signal(tab, Ys) - 0.5) / (f0 - 0.5), lo=np.percentile(b, 2.5),
                                hi=np.percentile(b, 97.5), auc_minus_half=R10.signal(tab, Ys) - 0.5, full_auc_minus_half=f0 - 0.5,
                                same_hospital=g.same.mean() / g.chance.mean()))
            if setname == "six":
                for a in ARMS + ["full"]:
                    for j, name in enumerate(key + extra):
                        tab = {s: (q, S[:, [j]]) for s, (q, S, _) in T[a].items()}
                        res.append(dict(scheme=scheme, features=f"single: {name}", arm=a, auc_minus_half=R10.signal(tab, Y[:, [j]]) - 0.5))
                if scheme == "site":
                    comp = []
                    for x, y in (("BORROW", "R"), ("ST", "R"), ("BORROW", "ST")):
                        dlt = boots[x] - boots[y]
                        pv = (1 + np.sum(dlt <= 0)) / (len(dlt) + 1)
                        r = pd.DataFrame(res)
                        rt = lambda a: float(r[(r.scheme == "site") & (r.features == "six") & (r.arm == a)].retained.iloc[0])
                        comp.append(dict(contrast=f"{x} minus {y}", diff=rt(x) - rt(y), lo=np.percentile(dlt, 2.5), hi=np.percentile(dlt, 97.5), p=pv))
                    comp = pd.DataFrame(comp).sort_values("p").reset_index(drop=True)
                    comp["holm_p"] = np.minimum(1, comp.p * (3 - comp.index)).cummax()
                    comp["better"] = (comp["diff"] >= 0.05) & (comp.lo > 0) & (comp.holm_p < 0.05)
                    safe_io.write_csv(comp, out / "comparisons.csv")
                    print(comp.round(3).to_string(index=False))
    R = pd.DataFrame(res)
    safe_io.write_csv(R, out / "no_omics_results.csv")
    m = R[R.features.isin(["six", "four"])]
    print(m.pivot_table(index="arm", columns=["scheme", "features"], values="retained").reindex(ARMS).round(2).to_string())
    u = m[(m.scheme == "site") & (m.features == "six")].assign(usable=lambda x: (x.retained >= 0.70) & (x.lo > 0.60) & (x.same_hospital <= 1.5))
    print("\nUSABLE (held-out hospitals, six features):\n", u[["arm", "retained", "lo", "hi", "same_hospital", "usable"]].round(2).to_string(index=False))
    p = R[R.features.str.startswith("single") & (R.scheme == "site")].pivot_table(index="features", columns="arm", values="auc_minus_half")
    print("\nper-feature AUC - 0.5 (held-out hospitals):\n", p.round(3).to_string())
    print("RUN 12 COMPLETE" + (" (SMOKE)" if smoke else ""))


if __name__ == "__main__":
    main()
