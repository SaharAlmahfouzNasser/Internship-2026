"""Run 17 (Nov 27): one shared gene<->slide space across cohorts, harmonization, leave-one-cohort-out transfer. Plan and rules:
run17_crosscohort_plan.md (three judges; fixed before running).

Primary: cross-cohort agreement. Leave one cohort out; train the space on the others; each held-out patient's SLIDE vector queries the
training patients' SLIDE vectors (k = 10); AUC of the neighbours' mean high/low label against the query's own, averaged over three
marker sets (immune/stromal, proliferation, EMT). Labels = mean within-sample rank of the set's genes, top vs bottom tertile WITHIN each
cohort; the marker genes are removed from the RNA input. Primary contrast H1 minus H0 (patient bootstrap; > 2 x seed SD of H0).
Usage: python run17_crosscohort.py <out dir> [--smoke]
"""
import os
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alignment_utils as A
import crosscohort_data as CD
import crosscohort_utils as CC
import safe_io
import tuning_utils as TU
from run10_missing_modality import auc_fast

MARKERS = {
    "immune_stromal": ["PTPRC", "CD3E", "CD8A", "CD4", "CD68", "CD2", "CD247", "LCK", "MS4A1", "CD79A", "COL1A1", "COL1A2", "COL3A1",
                       "DCN", "LUM", "ACTA2", "PDGFRB", "FAP", "THY1", "SPARC"],
    "proliferation": ["MKI67", "TOP2A", "CCNB1", "BUB1", "CDK1", "CCNA2", "AURKA", "AURKB", "PLK1", "CENPF", "TPX2", "MCM2", "PCNA",
                      "BIRC5", "KIF2C", "CDC20", "UBE2C", "RRM2", "TYMS", "FOXM1"],
    "emt": ["VIM", "ZEB1", "ZEB2", "SNAI2", "TWIST1", "FN1", "CDH2", "MMP2", "SPOCK1", "TGFBI", "SERPINE1", "POSTN", "COL5A1", "COL5A2",
            "FBN1", "TAGLN", "CALD1", "LOX", "VCAN", "SPARC"],
}
COND = ("H0", "H1", "H2", "H1h")
K_NB = 10


def labels(g):
    """Per marker set: 1 = top tertile, 0 = bottom tertile, NaN = middle, within this cohort. Score = mean within-sample rank."""
    r = g.rank(axis=1, pct=True)
    out = {}
    for name, genes in MARKERS.items():
        gs = [x for x in genes if x in g.columns]
        s = r[gs].mean(axis=1)
        lo, hi = s.quantile([1 / 3, 2 / 3])
        out[name] = np.where(s >= hi, 1.0, np.where(s <= lo, 0.0, np.nan))
    return pd.DataFrame(out, index=g.index)


def scores(g):
    """Continuous marker scores (mean within-sample rank), re-ranked within the cohort (0-1)."""
    r = g.rank(axis=1, pct=True)
    return pd.DataFrame({n: r[[x for x in gs if x in g.columns]].mean(axis=1).rank(pct=True) for n, gs in MARKERS.items()}, index=g.index)


def zcols(x):
    return (x - x.mean(0)) / np.clip(x.std(0), 1e-8, None)


def slide_harmonize(cond, X, cohort, hosp):
    """H0 none; H1 and H2 per-cohort centering; H1h hospital centering inside each cohort."""
    if cond == "H0":
        return X.copy()
    if cond == "H1h":
        return TU.site_center(X, hosp)
    X = X.copy()
    for c in np.unique(cohort):
        i = cohort == c
        X[i] = X[i] - X[i].mean(0)
    return X


def rna_harmonize(cond, G, cohort, hosp, ref_rows):
    if cond == "H0":
        return G.copy()
    if cond == "H1":
        out = G.copy()
        for c in np.unique(cohort):
            i = cohort == c
            out[i] = zcols(G[i])
        return out
    if cond == "H1h":
        out = G.copy()
        for h in np.unique(hosp):
            i = hosp == h
            out[i] = zcols(G[i]) if i.sum() > 2 else G[i] - G[i].mean(0)
        return out
    if cond == "H2":   # quantile normalization of each patient's profile to the mean sorted profile of the training patients
        ref = np.sort(G[ref_rows], axis=1).mean(0)
        ranks = np.argsort(np.argsort(G, axis=1), axis=1)
        return ref[ranks]


def main():
    out, smoke = Path(sys.argv[1]), "--smoke" in sys.argv
    out.mkdir(parents=True, exist_ok=True)
    data, dx = CD.load_all()
    cohorts = list(data)
    genes = sorted(set.intersection(*[set(g.columns) for g, _ in data.values()]))
    held = sorted({x for v in MARKERS.values() for x in v})
    lab = pd.concat([labels(data[c][0][genes]) for c in cohorts])
    cont = pd.concat([scores(data[c][0][genes]) for c in cohorts])
    inp = [x for x in genes if x not in held]
    ids = [p for c in cohorts for p in data[c][0].index]
    coh = np.array([c for c in cohorts for _ in data[c][0].index])
    hosp = np.array([p[5:7] if c.startswith("TCGA") else c for c in cohorts for p in data[c][0].index])
    hosp = np.array([f"{c}:{h}" for c, h in zip(coh, hosp)])
    G = np.vstack([data[c][0][inp].to_numpy(np.float64) for c in cohorts])
    Sl = np.vstack([data[c][1].to_numpy(np.float64) for c in cohorts])
    Y = lab.loc[ids].to_numpy(float)
    Yc = cont.loc[ids].to_numpy(float)
    print(f"{len(ids)} patients, {len(genes)} shared genes ({len(inp)} used as input; {len(held)} marker genes held out); "
          f"label coverage {np.isfinite(Y).mean(0).round(2).tolist()}", flush=True)
    seeds = (0,) if smoke else range(5)
    cache = out / ("cache_smoke.pkl" if smoke else "cache.pkl")
    done = pickle.load(open(cache, "rb")) if cache.exists() else {}
    rng = np.random.default_rng(0)
    for cond in COND:
        for held_c in cohorts:
            te = np.where(coh == held_c)[0]; tr = np.where(coh != held_c)[0]
            Gh = rna_harmonize(cond, G, coh, hosp, tr)
            Sh = slide_harmonize(cond, Sl, coh, hosp)
            for s in seeds:
                for shuffle in (False, True):
                    key = (cond, held_c, s, shuffle)
                    if key in done or (shuffle and cond not in ("H0", "H1")):
                        continue
                    rg, rs = A.Reducer(64, 2000).fit(Gh[tr]), A.Reducer(64, None).fit(Sh[tr])
                    gtr, str_ = rg.transform(Gh[tr]), rs.transform(Sh[tr])
                    if shuffle:
                        str_ = str_[rng.permutation(len(str_))]
                    hg, hs = A.train_direct(gtr, str_, dim=64, seed=s)
                    Zg_tr, Zs_tr = A.embed(hg, rg.transform(Gh[tr])), A.embed(hs, rs.transform(Sh[tr]))
                    Zg_te, Zs_te = A.embed(hg, rg.transform(Gh[te])), A.embed(hs, rs.transform(Sh[te]))
                    rec = {}
                    # primary: slide query -> training slides; also gene query and mean-vector query (dropout column)
                    for qname, Q, P in (("slide", Zs_te, Zs_tr), ("gene", Zg_te, Zs_tr), ("mean", (Zg_te + Zs_te) / 2, (Zg_tr + Zs_tr) / 2)):
                        Sim = Q @ P.T
                        nb = np.argsort(-Sim, axis=1)[:, :K_NB]
                        with np.errstate(all="ignore"):
                            M = np.nanmean(Y[tr][nb], axis=1)
                        rec[f"agree_{qname}"] = M
                    # mixing (pooled space would be needed for own-cohort share; here: training-cohort composition of neighbours)
                    nb = np.argsort(-(Zs_te @ Zs_tr.T), axis=1)[:, :K_NB]
                    rec["nb_cohorts"] = coh[tr][nb]
                    # leave-one-cohort-out retrieval gene<->slide within the held-out cohort
                    rec["loco_lift"] = CC.pooled_top5(Zg_te @ Zs_te.T, 20, seed=s)["lift"]
                    rec["te"] = te
                    done[key] = rec
            safe_io.dump_pickle(done, cache)
            print(f"  {cond} held out {held_c} done", flush=True)
    # within-cohort reference retrieval (5-fold inside each cohort, hospital-centered as before)
    within = {}
    for c in cohorts:
        i = np.where(coh == c)[0]
        r = CC.run_pair_cv(G[i], Sl[i], center_groups=hosp[i], scheme="random", seeds=tuple(seeds), n_pca=64, top_a=2000, methods=("direct",), pools=(20,))
        within[c] = r.lift.mean()
    # summaries
    rows = []
    for (cond, held_c, s, sh), rec in done.items():
        for q in ("slide", "gene", "mean"):
            M = rec[f"agree_{q}"]
            yq = Y[rec["te"]]
            aucs = [auc_fast(M[:, j], yq[:, j]) for j in range(Y.shape[1])]
            rows.append(dict(cond=cond, held_out=held_c, seed=s, shuffled=sh, query=q, auc=np.nanmean(aucs),
                             **{f"auc_{k}": a for k, a in zip(MARKERS, aucs)}))
    R = pd.DataFrame(rows)
    safe_io.write_csv(R, out / "agreement.csv")
    print(R.groupby(["cond", "shuffled", "query", "held_out"]).auc.mean().unstack("held_out").round(3).to_string())
    L = pd.DataFrame([dict(cond=k[0], held_out=k[1], seed=k[2], shuffled=k[3], loco_lift=v["loco_lift"]) for k, v in done.items()])
    L["within_lift"] = L.held_out.map(within)
    safe_io.write_csv(L, out / "loco_retrieval.csv")
    print(L[~L.shuffled].groupby(["cond", "held_out"])[["loco_lift", "within_lift"]].mean().round(2).to_string())
    # primary contrast: H1 minus H0, slide query, patient bootstrap over held-out patients pooled across cohorts (seed-averaged)
    def per_patient(cond):
        vals = []
        for held_c in cohorts:
            recs = [done[(cond, held_c, s, False)] for s in seeds]
            M = np.mean([r["agree_slide"] for r in recs], axis=0); te = recs[0]["te"]
            vals.append(pd.DataFrame(M, index=np.array(ids)[te], columns=list(MARKERS)).assign(cohort=held_c))
        return pd.concat(vals)
    P0, P1 = per_patient("H0"), per_patient("H1")
    Yd = pd.DataFrame(Y, index=ids, columns=list(MARKERS))
    def auc_of(P, idx):
        return np.nanmean([auc_fast(P[m].to_numpy()[idx], Yd.loc[P.index, m].to_numpy()[idx]) for m in MARKERS])
    n = len(P0); base = np.arange(n)
    diff = auc_of(P1, base) - auc_of(P0, base)
    bs = [auc_of(P1, b) - auc_of(P0, b) for b in (rng.integers(0, n, n) for _ in range(1000))]
    seed_sd = R[(R.cond == "H0") & (~R.shuffled) & (R["query"] == "slide")].groupby("seed").auc.mean().std()
    lo, hi = np.percentile(bs, [2.5, 97.5])
    prim = dict(contrast="H1 minus H0 (slide query, agreement AUC)", diff=diff, lo=lo, hi=hi, seed_sd_H0=seed_sd,
                helps=bool(lo > 0 and diff > 2 * (seed_sd if np.isfinite(seed_sd) else 0)))
    safe_io.write_csv(pd.DataFrame([prim]), out / "primary.csv")
    print("PRIMARY:", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in prim.items()}, flush=True)
    # mixing: share of neighbours from each training cohort vs the training composition
    mix = []
    for (cond, held_c, s, sh), rec in done.items():
        if sh:
            continue
        nbc = pd.Series(rec["nb_cohorts"].ravel()).value_counts(normalize=True)
        comp = pd.Series(coh[coh != held_c]).value_counts(normalize=True)
        mix.append(dict(cond=cond, held_out=held_c, seed=s, max_ratio=float((nbc / comp).max()), top=nbc.idxmax()))
    safe_io.write_csv(pd.DataFrame(mix), out / "mixing.csv")
    print(pd.DataFrame(mix).groupby(["cond", "held_out"]).agg(max_ratio=("max_ratio", "mean"), top=("top", "first")).round(2).to_string())
    # preservation: can cohort (= tissue of origin) still be read from the joint space? (5-fold over all patients, logistic probe)
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import StratifiedKFold
    pres = []
    for cond in COND:
        Gh, Sh = rna_harmonize(cond, G, coh, hosp, np.arange(len(ids))), slide_harmonize(cond, Sl, coh, hosp)
        for s in seeds:
            acc_s, acc_m, own, lt, sil_c, sil_b, dc = [], [], [], [], [], [], []
            for tr, te in StratifiedKFold(5, shuffle=True, random_state=s).split(Sl, coh):
                rg, rs = A.Reducer(64, 2000).fit(Gh[tr]), A.Reducer(64, None).fit(Sh[tr])
                hg, hs = A.train_direct(rg.transform(Gh[tr]), rs.transform(Sh[tr]), dim=64, seed=s)
                Ztr = (A.embed(hg, rg.transform(Gh[tr])) + A.embed(hs, rs.transform(Sh[tr]))) / 2
                Zte = (A.embed(hg, rg.transform(Gh[te])) + A.embed(hs, rs.transform(Sh[te]))) / 2
                clf = LogisticRegression(max_iter=2000).fit(Ztr, coh[tr]); acc_m.append((clf.predict(Zte) == coh[te]).mean())
                Ss_tr, Ss_te = A.embed(hs, rs.transform(Sh[tr])), A.embed(hs, rs.transform(Sh[te]))
                clf = LogisticRegression(max_iter=2000).fit(Ss_tr, coh[tr]); acc_s.append((clf.predict(Ss_te) == coh[te]).mean())
                Sim = Zte @ Ztr.T
                nb = np.argsort(-Sim, axis=1)[:, :K_NB]
                own.append((coh[tr][nb] == coh[te][:, None]).mean())
                # label transfer from OTHER cohorts only (pooled space), and silhouettes (cohort vs biology), and distance correlation
                Sx = np.where(coh[tr][None, :] != coh[te][:, None], Sim, -np.inf)
                nbx = np.argsort(-Sx, axis=1)[:, :K_NB]
                with np.errstate(all="ignore"):
                    Mx = np.nanmean(Y[tr][nbx], axis=1)
                lt.append(np.nanmean([auc_fast(Mx[:, j], Y[te][:, j]) for j in range(Y.shape[1])]))
                from sklearn.metrics import silhouette_score
                sil_c.append(silhouette_score(Zte, coh[te], metric="cosine"))
                yi = Y[te][:, 0]; ok = np.isfinite(yi)
                sil_b.append(silhouette_score(Zte[ok], yi[ok], metric="cosine"))
                rr = np.random.default_rng(s); a_, b_ = rr.integers(0, len(te), 5000), rr.integers(0, len(te), 5000)
                cross = coh[te][a_] != coh[te][b_]
                de = 1 - (Zte[a_] * Zte[b_]).sum(1); db = np.abs(Yc[te][a_] - Yc[te][b_]).mean(1)
                from scipy.stats import spearmanr
                dc.append(spearmanr(de[cross], db[cross])[0])
            pres.append(dict(cond=cond, seed=s, cohort_acc_mean_vector=np.mean(acc_m), cohort_acc_slide=np.mean(acc_s), own_cohort_neighbours=np.mean(own),
                             chance_own=float(sum((coh == c).mean() ** 2 for c in cohorts)), label_transfer_other_cohorts_auc=np.mean(lt),
                             silhouette_cohort=np.mean(sil_c), silhouette_immune=np.mean(sil_b), distance_vs_biology_spearman_cross_cohort=np.mean(dc)))
        print(f"  preservation {cond} done", flush=True)
    PR = pd.DataFrame(pres); safe_io.write_csv(PR, out / "preservation.csv")
    print(PR.groupby("cond").mean(numeric_only=True).round(3).to_string())
    # same tissue, slide-type shift: BLCA diagnostic slides in the space trained with BLCA frozen slides (+ other cohorts)
    bl = np.where(coh == "TCGA-BLCA")[0]
    bl_ids = [ids[i] for i in bl]
    has_dx = np.array([p in dx.index for p in bl_ids])
    D = np.vstack([dx.loc[p].to_numpy(np.float64) if p in dx.index else np.zeros(Sl.shape[1]) for p in bl_ids])
    shift = []
    for cond in ("H0", "H1"):
        Gh, Sh = rna_harmonize(cond, G, coh, hosp, np.arange(len(ids))), slide_harmonize(cond, Sl, coh, hosp)
        Dh = D - D[has_dx].mean(0) if cond == "H1" else D       # H1: the diagnostic slides are their own 'cohort' for centering
        for s in seeds:
            for f, (tr_b, te_b) in enumerate(A.make_splits(np.arange(len(bl)), np.array([p[5:7] for p in bl_ids]), "random", 5, seed=s)):
                tr = np.concatenate([np.where(coh != "TCGA-BLCA")[0], bl[tr_b]])
                rg, rs = A.Reducer(64, 2000).fit(Gh[tr]), A.Reducer(64, None).fit(Sh[tr])
                hg, hs = A.train_direct(rg.transform(Gh[tr]), rs.transform(Sh[tr]), dim=64, seed=s)
                tb = te_b[has_dx[te_b]]
                Zd = A.embed(hs, rs.transform(Dh[tb])); Zf = A.embed(hs, rs.transform(Sh[bl[tb]])); Zg = A.embed(hg, rg.transform(Gh[bl[tb]]))
                shift.append(dict(cond=cond, seed=s, fold=f, dx_to_own_frozen_lift=CC.pooled_top5(Zd @ Zf.T, 20, seed=s)["lift"],
                                  gene_to_dx_lift=CC.pooled_top5(Zg @ Zd.T, 20, seed=s)["lift"], gene_to_frozen_lift=CC.pooled_top5(Zg @ Zf.T, 20, seed=s)["lift"]))
    SH = pd.DataFrame(shift); safe_io.write_csv(SH, out / "blca_slide_type_shift.csv")
    print(SH.groupby("cond").mean(numeric_only=True).drop(columns=["seed", "fold"]).round(2).to_string())
    print("RUN 17 COMPLETE" + (" (SMOKE)" if smoke else ""))


if __name__ == "__main__":
    main()
