"""Run 11 (Nov 27): text-anchored alignment and fusion on the run 9 reference folds. Plan and rules: run11_text_fusion_plan.md
(fixed before running, reviewed by three judges).

Part A (retrieval): reference (direct) vs text-anchored BGE (primary) vs shuffled-text and structured-clinical anchors (controls) and a
text-only ceiling; pairs gene with frozen slide, diagnostic slide, methylation, miRNA; plus stage-matched pools.
Part B (survival): clinical only, gene, frozen slide, aligned mean (fitted inside each fold), concatenation, late fusion, random control,
aligned mean fitted on all patients.

Usage: python run11_text_fusion.py <out dir> <part: A_slide_frozen|A_slide_DX|A_meth|A_mirna|B|summary> [--smoke]
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alignment_utils as A
import clinical_text as CT
import crosscohort_utils as CC
import omics_loaders as OL
import region_match_tcga as RM
import safe_io
import survival_crosscohort as SV
import tcga_preproc_check as TP
import tuning_utils as TU
from run9_reference import MIRNA, slide as r9_slide

TEXT = Path(os.environ.get("SAGE_TEXT", os.path.expanduser("~/scratch/text_emb")))
CFG = CC.CFG
STRUCT_CAT = ["SEX", "RACE", "HISTOLOGICAL_SUBTYPE", "AJCC_PATHOLOGIC_TUMOR_STAGE", "GRADE", "AJCC_TUMOR_PATHOLOGIC_PT",
              "AJCC_NODES_PATHOLOGIC_PN", "AJCC_METASTASIS_PATHOLOGIC_PM", "SAMPLE_TYPE", "TOBACCO_SMOKING_HISTORY_INDICATOR"]


# ----------------------------------------------------------------------------- inputs
def text_and_clinical():
    """BGE base-sentence embeddings (rows in the order of clinical_text_base.csv) and the clinical table, both indexed by patient."""
    order = pd.read_csv(TEXT / "clinical_text_base.csv")
    T = pd.DataFrame(np.load(TEXT / "emb_base_bge.npy"), index=order.PATIENT_ID)
    clin = CT.load_clinical(TP.CBIO_DIR).set_index("PATIENT_ID")
    rebuilt = CT.build_texts(clin.reset_index(), "base")
    same = (rebuilt.reindex(order.PATIENT_ID).values == order.text.values).mean()
    print(f"text: {T.shape}, sentences rebuilt identical for {same:.1%}; distinct sentences {order.text.nunique()} of {len(order)}", flush=True)
    assert same > 0.99, "sentence order or content does not match the saved embeddings"
    return T, clin, order.set_index("PATIENT_ID").text


def structured(clin, ids, tr):
    """Clinical fields as numbers, statistics from training rows only."""
    c = clin.reindex(ids)
    cols = []
    for col in ("AGE", "TMB_NONSYNONYMOUS"):
        v = pd.to_numeric(c[col], errors="coerce").to_numpy(float)
        v = np.log1p(v) if col.startswith("TMB") else v
        miss = np.isnan(v)
        med = np.nanmedian(v[tr])
        v = np.where(miss, med, v)
        cols += [(v - v[tr].mean()) / max(v[tr].std(), 1e-8), miss.astype(float)]
    for col in STRUCT_CAT:
        v = c[col].astype(str).str.strip().where(lambda s: ~s.isin(CT.PLACEHOLDERS), "unknown").to_numpy()
        for lvl in sorted(set(v[tr])):
            cols.append((v == lvl).astype(float))
    X = np.column_stack(cols)
    keep = X[tr].std(0) > 0
    X = X[:, keep]
    return (X - X[tr].mean(0)) / X[tr].std(0)


def anchor(Tfull, tr, n_pca=64):
    """Center with the training mean, PCA fitted on training rows, re-normalize."""
    from sklearn.decomposition import PCA
    Tc = Tfull - Tfull[tr].mean(0)
    k = min(n_pca, len(tr) - 1, Tc.shape[1])
    P = PCA(n_components=k, random_state=0).fit(Tc[tr]).transform(Tc)
    return P / np.clip(np.linalg.norm(P, axis=1, keepdims=True), 1e-8, None)


def eff_rank(X):
    s = np.linalg.svd(X - X.mean(0), compute_uv=False)
    p = s / s.sum()
    return float(np.exp(-(p * np.log(p + 1e-12)).sum()))


def matched_lift(S, labels, pool=20, min_group=10, seed=0):
    """Top-5 lift with distractors from the query's own group only (pairs within a group), weighted by group size."""
    out, w = [], []
    for g in np.unique(labels):
        i = np.where(labels == g)[0]
        if len(i) < min_group:
            continue
        r = CC.pooled_top5(S[np.ix_(i, i)], min(pool, len(i)), seed=seed)
        out.append(r["lift"]); w.append(len(i))
    return float(np.average(out, weights=w)) if out else np.nan


# ----------------------------------------------------------------------------- part A
def part_a(pair, out, smoke):
    T, clin, _ = text_and_clinical()
    gene, fz, dx = TP.load_gene(True), r9_slide("slide_frozen", "keep_backbone"), r9_slide("slide_DX", "keep_backbone")
    meth = OL.load_methylation(TP.CBIO_DIR)
    mirna = pd.read_csv(MIRNA, index_col=0).rename(index=lambda s: s[:12])
    mirna = mirna[~mirna.index.duplicated()]
    ids = sorted(set(gene.index) & set(fz.index) & set(dx.index) & set(meth.index) & set(mirna.index) & set(T.index))
    sites = np.array([p[5:7] for p in ids])
    stage = clin.reindex(ids)["AJCC_PATHOLOGIC_TUMOR_STAGE"].astype(str).str.strip().to_numpy()
    Tf = T.loc[ids].to_numpy(np.float64)
    print(f"{pair}: {len(ids)} patients, {len(set(sites))} hospitals; text effective rank {eff_rank(Tf):.1f}; "
          f"stage groups {pd.Series(stage).value_counts().to_dict()}", flush=True)
    P = {"slide_frozen": fz, "slide_DX": dx, "meth": meth, "mirna": mirna}[pair]
    xa, xb = TU.site_center(gene.loc[ids].to_numpy(np.float64), sites), TU.site_center(P.loc[ids].to_numpy(np.float64), sites)
    path = out / f"A_{pair}_folds.csv"
    old = pd.read_csv(path) if path.exists() else pd.DataFrame()
    parts, done = ([old] if len(old) else []), (set(zip(old.scheme, old.seed)) if len(old) else set())
    rng0 = np.random.default_rng(0)
    for scheme in ("random", "site"):
        for seed in ((0,) if smoke else range(5)):
            if (scheme, seed) in done:
                continue
            rows = []
            for fold, (tr, te) in enumerate(A.make_splits(np.arange(len(ids)), sites, scheme, 5, seed=seed)):
                if smoke and fold:
                    break
                ra, rb = A.Reducer(64, 2000).fit(xa[tr]), A.Reducer(64, 2000 if pair in ("meth", "mirna") else None).fit(xb[tr])
                a_tr, b_tr, a_te, b_te = ra.transform(xa[tr]), rb.transform(xb[tr]), ra.transform(xa[te]), rb.transform(xb[te])
                bge = anchor(Tf, tr)
                anchors = {"anchored_bge": bge[tr], "anchored_shuffled_text": bge[tr][np.random.default_rng(seed + 100 * fold).permutation(len(tr))],
                           "anchored_structured": anchor(structured(clin, ids, tr), tr)[tr]}
                S = {"reference": CC.similarity(a_tr, b_tr, a_te, b_te, "direct", seed)}
                for name, Ttr in anchors.items():
                    ha, hb, _ = A.train_anchored(a_tr, b_tr, Ttr, epochs=CFG["epochs"], lr=CFG["lr"], wd=CFG["wd"], dropout=CFG["dropout"], seed=seed)
                    S[name] = A.embed(ha, a_te) @ A.embed(hb, b_te).T
                Tte = bge[te]
                S["text_ceiling"] = Tte @ Tte.T + rng0.normal(0, 1e-6, (len(te), len(te)))
                for name, M in S.items():
                    for pool in (20, 76):
                        r = CC.pooled_top5(M, pool, seed=seed)
                        rows.append(dict(pair=pair, variant=name, scheme=scheme, seed=seed, fold=fold, pool=pool, n_patients=len(ids),
                                         top5=r["top5"], chance=r["chance"], lift=r["lift"],
                                         lift_stage_matched=matched_lift(M, stage[te], pool, seed=seed)))
            parts.append(pd.DataFrame(rows))
            safe_io.write_csv(pd.concat(parts, ignore_index=True), path)
            print(f"  {scheme} seed {seed} done", flush=True)
    print("RUN 11 A", pair, "COMPLETE", "(SMOKE)" if smoke else "")


# ----------------------------------------------------------------------------- part B
def cox_c(Xtr, ytr, Xte, yte):
    from lifelines import CoxPHFitter
    from lifelines.utils import concordance_index
    cols = [f"x{i}" for i in range(Xtr.shape[1])]
    df = pd.DataFrame(Xtr, columns=cols); df["T"], df["E"] = ytr
    m = CoxPHFitter(penalizer=1.0).fit(df, duration_col="T", event_col="E")
    risk_te = m.predict_partial_hazard(pd.DataFrame(Xte, columns=cols)).to_numpy()
    return concordance_index(yte[0], -risk_te, yte[1]), m


def pcs(E, tr, te, k=10):
    from sklearn.decomposition import PCA
    p = PCA(n_components=min(k, len(tr) - 2), random_state=0).fit(E[tr])
    a, b = p.transform(E[tr]), p.transform(E[te])
    s = np.clip(a.std(0), 1e-8, None)
    return a / s, b / s


def risk_oof(Etr, ytr, k=10, seed=0):
    """Out-of-fold (inner 5-fold) log partial hazards for the training patients, from Cox on 10 components of one modality."""
    from lifelines import CoxPHFitter
    from sklearn.model_selection import KFold
    r = np.zeros(len(Etr))
    for itr, ite in KFold(5, shuffle=True, random_state=seed).split(Etr):
        a, b = pcs(Etr, itr, ite, k)
        cols = [f"x{i}" for i in range(a.shape[1])]
        df = pd.DataFrame(a, columns=cols); df["T"], df["E"] = ytr[0][itr], ytr[1][itr]
        m = CoxPHFitter(penalizer=1.0).fit(df, duration_col="T", event_col="E")
        r[ite] = np.log(m.predict_partial_hazard(pd.DataFrame(b, columns=cols)).to_numpy())
    return r


def risk_fit(Etr, ytr, Ete, k=10):
    from lifelines import CoxPHFitter
    a, b = pcs(np.vstack([Etr, Ete]), np.arange(len(Etr)), np.arange(len(Etr), len(Etr) + len(Ete)), k)
    cols = [f"x{i}" for i in range(a.shape[1])]
    df = pd.DataFrame(a, columns=cols); df["T"], df["E"] = ytr
    m = CoxPHFitter(penalizer=1.0).fit(df, duration_col="T", event_col="E")
    return np.log(m.predict_partial_hazard(pd.DataFrame(b, columns=cols)).to_numpy())


def part_b(out, smoke):
    from sklearn.model_selection import KFold
    c = pd.read_csv(TP.CBIO_DIR / "data_clinical_patient.txt", sep="\t", comment="#").set_index("PATIENT_ID")
    clin = pd.DataFrame({
        "age": pd.to_numeric(c["AGE"], errors="coerce"),
        "stage": c["AJCC_PATHOLOGIC_TUMOR_STAGE"].astype(str).str.strip().map({"Stage I": 1, "Stage II": 2, "Stage III": 3, "Stage IV": 4}),
        "high_grade": (c["GRADE"] == "High Grade").astype(float),
        "male": (c["SEX"].astype(str).str.lower() == "male").astype(float),
        "time": pd.to_numeric(c["OS_MONTHS"], errors="coerce"),
        "event": c["OS_STATUS"].astype(str).str.startswith("1").astype(float)})
    gene, dx = TP.load_gene(True), TP.load_slide("keep_backbone")
    fz, _, _ = RM.frozen_table(SV.FROZEN, "keep_backbone")
    ids = sorted(set(gene.index) & set(dx.index) & set(fz.index) & set(clin.dropna(subset=["time"]).index))
    clin = clin.loc[ids]
    clin[["age", "stage"]] = clin[["age", "stage"]].fillna(clin[["age", "stage"]].median())
    sites = np.array([p[5:7] for p in ids])
    G = TU.site_center(gene.loc[ids].to_numpy(np.float64), sites)
    F = TU.site_center(fz.loc[ids].to_numpy(np.float64), sites)
    neg = (clin.time <= 0).sum()
    print(f"B: {len(ids)} patients, {int(clin.event.sum())} deaths; times <= 0: {neg} ({list(clin.index[clin.time <= 0])})", flush=True)
    cov = ["age", "stage", "high_grade", "male"]
    X = clin[cov].to_numpy(float)
    y = (clin.time.to_numpy(float), clin.event.to_numpy(float))
    allfit = SV.aligned_mean(G, F)                                    # the old way: alignment fitted on all patients (no outcomes)
    rnd = np.random.default_rng(0).normal(size=(len(ids), 64))
    path = out / "B_folds.csv"
    old = pd.read_csv(path) if path.exists() else pd.DataFrame()
    rows, done = (old.to_dict("records") if len(old) else []), (set(old.rep) if len(old) else set())
    for rep in ((0,) if smoke else range(5)):
        if rep in done:
            continue
        for fold, (tr, te) in enumerate(KFold(5, shuffle=True, random_state=rep).split(np.arange(len(ids)))):
            if smoke and fold > 1:
                break
            mu, sd = X[tr].mean(0), np.clip(X[tr].std(0), 1e-8, None)
            Xtr, Xte = (X[tr] - mu) / sd, (X[te] - mu) / sd
            ytr, yte = (y[0][tr], y[1][tr]), (y[0][te], y[1][te])
            rg, rf = A.Reducer(64, 2000).fit(G[tr]), A.Reducer(64, None).fit(F[tr])
            gtr, gte, ftr, fte = rg.transform(G[tr]), rg.transform(G[te]), rf.transform(F[tr]), rf.transform(F[te])
            hg, hf = A.train_direct(gtr, ftr, dim=64, seed=rep)
            al = np.zeros((len(ids), 64))
            al[tr] = 0.5 * (A.embed(hg, gtr) + A.embed(hf, ftr)); al[te] = 0.5 * (A.embed(hg, gte) + A.embed(hf, fte))
            cat = np.zeros((len(ids), 128))
            z = lambda a, ref: (a - ref.mean(0)) / np.clip(ref.std(0), 1e-8, None)
            cat[tr] = np.hstack([z(gtr, gtr), z(ftr, ftr)]); cat[te] = np.hstack([z(gte, gtr), z(fte, ftr)])
            embs = {"gene": G, "slide_frozen": F, "aligned_mean_in_fold": al, "concatenation": cat, "random_control": rnd,
                    "aligned_mean_all_patients": allfit}
            res = {"clinical": cox_c(Xtr, ytr, Xte, yte)[0]}
            for name, E in embs.items():
                a, b = pcs(E, tr, te)
                res[name] = cox_c(np.hstack([Xtr, a]), ytr, np.hstack([Xte, b]), yte)[0]
            # late fusion: per-modality risk (no clinical), training risks out of fold, clinical + mean standardized risk
            lr_tr, lr_te = [], []
            for E in (G, F):
                o = risk_oof(E[tr], ytr, seed=rep)
                t = risk_fit(E[tr], ytr, E[te])
                lr_tr.append((o - o.mean()) / max(o.std(), 1e-8)); lr_te.append((t - o.mean()) / max(o.std(), 1e-8))
            res["late_fusion"] = cox_c(np.column_stack([Xtr, np.mean(lr_tr, 0)]), ytr, np.column_stack([Xte, np.mean(lr_te, 0)]), yte)[0]
            rows.append(dict(rep=rep, fold=fold, **res))
            print(f"  rep {rep} fold {fold}: " + ", ".join(f"{k} {v:.3f}" for k, v in res.items()), flush=True)
        safe_io.write_csv(pd.DataFrame(rows), path)
    print("RUN 11 B COMPLETE", "(SMOKE)" if smoke else "")


# ----------------------------------------------------------------------------- summary
def boot_ci(v, n=2000, seed=0):
    v = np.asarray(v); rng = np.random.default_rng(seed)
    m = [v[rng.integers(0, len(v), len(v))].mean() for _ in range(n)]
    return np.percentile(m, [2.5, 97.5])


def summary(out):
    A_ = pd.concat([pd.read_csv(p) for p in sorted(out.glob("A_*_folds.csv"))], ignore_index=True)
    t = A_.groupby(["pair", "variant", "scheme", "pool"])[["lift", "lift_stage_matched"]].mean().reset_index()
    safe_io.write_csv(t, out / "A_table.csv")
    print(t[t.pool == 20].pivot_table(index="variant", columns=["pair", "scheme"], values="lift").round(2).to_string())
    print("stage-matched, pool 20:\n", t[t.pool == 20].pivot_table(index="variant", columns=["pair", "scheme"], values="lift_stage_matched").round(2).to_string())
    print(t[t.pool == 76].pivot_table(index="variant", columns=["pair", "scheme"], values="lift").round(1).to_string())
    v = []
    for p, r in A_.groupby("pair"):
        r = r.assign(method="direct")
        for x in ("anchored_bge", "anchored_shuffled_text", "anchored_structured", "text_ceiling"):
            g = CC.paired_gain(r, "variant", x, "reference")
            ci = g.groupby(["scheme", "pool"]).gain.apply(lambda s: boot_ci(s)[0]).rename("ci_low").reset_index()
            v.append(CC.verdict(g).merge(ci, on=["scheme", "pool"]).assign(pair=p))
    v = pd.concat(v, ignore_index=True)
    safe_io.write_csv(v, out / "A_verdicts.csv")
    print(v[v.pool == 20][["pair", "arm", "scheme", "mean", "share_pos", "passes"]].round(3).to_string(index=False))
    k = v[(v.pool == 20) & (v.arm == "anchored_bge")].set_index(["pair", "scheme"])
    win = all(k.loc[("slide_frozen", s)].passes for s in ("random", "site"))
    guard = k.loc["meth"]["mean"].min() > -0.03 if "meth" in k.index.get_level_values(0) else True
    print("A: text-anchored BGE replaces the reference:", bool(win and guard))

    B = pd.read_csv(out / "B_folds.csv")
    rows = []
    for x in [c for c in B.columns if c not in ("rep", "fold")]:
        for ref in ("clinical", "random_control", "aligned_mean_in_fold"):
            if x == ref:
                continue
            d = B[x] - B[ref]
            lo, hi = boot_ci(d)
            rows.append(dict(row=x, versus=ref, c_index=B[x].mean(), mean_diff=d.mean(), share_pos=(d > 0).mean(), ci_low=lo, ci_high=hi,
                             passes=bool(d.mean() >= 0.02 and (d > 0).mean() >= 0.8)))
    r = pd.DataFrame(rows)
    safe_io.write_csv(r, out / "B_verdicts.csv")
    print(B.drop(columns=["rep", "fold"]).mean().round(3).to_string())
    print(r.round(3).to_string(index=False))
    for x in ("concatenation", "late_fusion"):
        d = r[(r.row == x) & (r.versus == "aligned_mean_in_fold")].mean_diff.iloc[0]
        print(f"B simplicity rule, {x} vs aligned mean: diff {d:+.3f} ->", "prefer simpler" if d > -0.01 else "keep aligned mean")


if __name__ == "__main__":
    o = Path(sys.argv[1]); o.mkdir(parents=True, exist_ok=True)
    part, smoke = sys.argv[2], "--smoke" in sys.argv
    summary(o) if part == "summary" else part_b(o, smoke) if part == "B" else part_a(part[2:], o, smoke)
