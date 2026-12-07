"""Run 19 (Nov 27): missing modalities across cohorts. Plan and rules: run19_missing_crosscohort_plan.md (three judges, fixed before running).
Gene-hub star space (spokes slide, miRNA) over TCGA-BLCA, TCGA-KIRC, CPTAC-LUAD, HTMCP-CC; hospital-level standardization inside each cohort;
patient-level 5-fold split stratified by cohort, 5 seeds.
Usage: python run19_missing_crosscohort.py <out dir> [--smoke]
"""
import os
import pickle
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import crosscohort_data as CD
import joint_space_utils as J
import run17_crosscohort as R17
import safe_io
from run10_missing_modality import auc_fast

MODS = ["gene", "slide", "mirna"]
SUBSETS = [s for k in (1, 2, 3) for s in combinations(MODS, k)]
IFN = ["STAT1", "IRF1", "CXCL9", "CXCL10", "CXCL11", "GBP1", "GBP4", "IDO1", "ISG15", "IFI44L", "MX1", "OAS1", "IFIT1", "IFIT3", "HLA-DRA"]
K_NB = 10


def unit(x):
    return x / np.clip(np.linalg.norm(x, axis=-1, keepdims=True), 1e-8, None)


def main():
    out, smoke = Path(sys.argv[1]), "--smoke" in sys.argv
    out.mkdir(parents=True, exist_ok=True)
    data, _ = CD.load_all()
    mir = CD.load_mirna()
    cohorts = list(data)
    genes = sorted(set.intersection(*[set(g.columns) for g, _ in data.values()]))
    held = sorted({x for v in R17.MARKERS.values() for x in v} | set(IFN))
    inp = [x for x in genes if x not in held]
    mirs = sorted(set.intersection(*[set(m.columns) for m in mir.values()]))
    ids = [p for c in cohorts for p in data[c][0].index]
    coh = np.array([c for c in cohorts for _ in data[c][0].index])
    hosp = np.array([f"{c}:{p[5:7] if c.startswith('TCGA') else c}" for c in cohorts for p in data[c][0].index])
    lab = pd.concat([R17.labels(data[c][0][genes]) for c in cohorts]).loc[ids].to_numpy(float)
    ifn = pd.concat([pd.Series(np.where((s := data[c][0][genes].rank(axis=1, pct=True)[[g for g in IFN if g in genes]].mean(axis=1)) >= s.quantile(2 / 3), 1.0,
                                        np.where(s <= s.quantile(1 / 3), 0.0, np.nan)), index=data[c][0].index) for c in cohorts]).loc[ids].to_numpy()
    G = np.vstack([data[c][0][inp].to_numpy(np.float64) for c in cohorts])
    Sl = np.vstack([data[c][1].to_numpy(np.float64) for c in cohorts])
    M = np.zeros((len(ids), len(mirs))); has_m = np.zeros(len(ids), bool)
    for i, (p, c) in enumerate(zip(ids, coh)):
        if p in mir[c].index:
            M[i] = mir[c].loc[p, mirs].to_numpy(float); has_m[i] = True
    arr = {"gene": R17.rna_harmonize("H1h", G, coh, hosp, None), "slide": R17.slide_harmonize("H1h", Sl, coh, hosp),
           "mirna": M.copy()}
    arr["mirna"][has_m] = R17.rna_harmonize("H1h", M[has_m], coh[has_m], hosp[has_m], None)   # statistics from patients who have miRNA
    mask = {"gene": np.ones(len(ids), bool), "slide": np.ones(len(ids), bool), "mirna": has_m}
    print(f"{len(ids)} patients; {len(inp)} input genes ({len(held)} held out); {len(mirs)} shared miRNAs; miRNA present "
          f"{({c: int(has_m[coh == c].sum()) for c in cohorts})}", flush=True)
    seeds = (0,) if smoke else range(5)
    from sklearn.model_selection import StratifiedKFold
    cache = out / ("cache_smoke.pkl" if smoke else "cache.pkl")
    done = pickle.load(open(cache, "rb")) if cache.exists() else {}
    for s in seeds:
        for f, (tr, te) in enumerate(StratifiedKFold(5, shuffle=True, random_state=s).split(G, coh)):
            if (s, f) in done or (smoke and f > 1):
                continue
            R = J.prep_fold(arr, mask, {"gene": 2000, "mirna": None}, np.sort(tr), np.sort(te), J.CFG["n_pca"])
            heads = J.train_star(R, "gene", ["slide", "mirna"], J.CFG, seed=s)
            Ze = J.embed_all(heads, R, "te")
            V = {m: dict(zip(R[m]["ite"], unit(Ze[m]))) for m in MODS}
            done[s, f] = dict(V=V, te=np.sort(te))
            safe_io.dump_pickle(done, cache)
        print(f"  seed {s} done", flush=True)
    rows, calib, real, thr = [], [], [], []
    rng = np.random.default_rng(0)
    for (s, f), rec in done.items():
        V, te = rec["V"], rec["te"]
        full_ids = [p for p in te if all(p in V[m] for m in MODS)]
        pool = np.array(full_ids)
        P = unit(np.stack([np.mean([V[m][p] for m in MODS], 0) for p in pool]))
        at = {p: i for i, p in enumerate(pool)}
        for sub in SUBSETS:
            for renorm in (True, False):
                Q = np.stack([np.mean([V[m][p] for m in sub], 0) for p in pool])
                Q = unit(Q) if renorm else Q
                S = Q @ P.T
                np.fill_diagonal(S, -np.inf)
                for scope in ("all", "other_cohorts", "own_cohort"):
                    Sx = S.copy()
                    if scope == "other_cohorts":
                        Sx[coh[pool][:, None] == coh[pool][None, :]] = -np.inf
                    elif scope == "own_cohort":
                        Sx[coh[pool][:, None] != coh[pool][None, :]] = -np.inf
                    nb = np.argsort(-Sx, axis=1)[:, :K_NB]
                    with np.errstate(all="ignore"):
                        Mn = np.nanmean(lab[pool][nb], axis=1)
                    rows.append(dict(seed=s, fold=f, subset="+".join(sub), k=len(sub), renorm=renorm, scope=scope, patients=pool, M=Mn))
                calib.append(dict(seed=s, fold=f, subset="+".join(sub), k=len(sub), renorm=renorm, nn_cos=float(np.mean(np.sort(S, 1)[:, -1]))))
        # real missingness: held-out patients without miRNA, slide+gene vector vs pool
        miss = [p for p in te if p in V["gene"] and p in V["slide"] and p not in V["mirna"]]
        if miss:
            Q = unit(np.stack([np.mean([V["gene"][p], V["slide"][p]], 0) for p in miss]))
            nb = np.argsort(-(Q @ P.T), axis=1)[:, :K_NB]
            with np.errstate(all="ignore"):
                real.append(dict(seed=s, fold=f, patients=np.array(miss), M=np.nanmean(lab[pool][nb], axis=1)))
        # graph-entry thresholds: random modality count per pool patient; calibration = even folds, test = odd folds
        kk = rng.integers(1, 4, len(pool))
        subs = {1: ("slide",), 2: ("slide", "gene"), 3: tuple(MODS)}
        Qk = unit(np.stack([np.mean([V[m][p] for m in subs[k]], 0) for p, k in zip(pool, kk)]))
        S = Qk @ Qk.T
        iu = np.triu_indices(len(pool), 1)
        sim, mink = S[iu], np.minimum(kk[iu[0]], kk[iu[1]])
        a, b = ifn[pool][iu[0]], ifn[pool][iu[1]]
        opp = np.where(np.isfinite(a) & np.isfinite(b), (a != b).astype(float), np.nan)
        thr.append(dict(seed=s, fold=f, sim=sim, mink=mink, opp=opp, n=len(pool), kk=kk, iu=iu))
    # ----- primary: retained per cohort and subset (renormalized, all neighbours)
    def table(rows):
        out_ = []
        D = pd.DataFrame(rows)
        for (sub, k, renorm, scope), g in D.groupby(["subset", "k", "renorm", "scope"]):
            pts = np.concatenate(list(g.patients)); Mn = np.vstack(list(g.M))
            for c in cohorts + ["all"]:
                sel = np.ones(len(pts), bool) if c == "all" else (coh[pts] == c)
                y = lab[pts[sel]]
                out_.append(dict(subset=sub, k=k, renorm=renorm, scope=scope, cohort=c, auc=np.nanmean([auc_fast(Mn[sel][:, j], y[:, j]) for j in range(3)]),
                                 pts=pts[sel], M=Mn[sel], y=y))
        return pd.DataFrame(out_)
    T = table(rows)
    full = T[T.subset == "+".join(MODS)].set_index(["renorm", "scope", "cohort"])
    res = []
    for r in T.itertuples():
        f0 = full.loc[(r.renorm, r.scope, r.cohort)]
        ret = (r.auc - 0.5) / (f0.auc - 0.5)
        n = len(r.pts); bs = []
        for _ in range(300 if smoke else 1000):
            i = rng.integers(0, n, n)
            a1 = np.nanmean([auc_fast(r.M[i][:, j], r.y[i][:, j]) for j in range(3)])
            a0 = np.nanmean([auc_fast(f0.M[i][:, j], f0.y[i][:, j]) for j in range(3)])
            bs.append((a1 - 0.5) / (a0 - 0.5))
        lo, hi = np.nanpercentile(bs, [2.5, 97.5])
        res.append(dict(subset=r.subset, k=r.k, renorm=r.renorm, scope=r.scope, cohort=r.cohort, auc=r.auc, full_auc=f0.auc, retained=ret, lo=lo, hi=hi,
                        usable=bool(ret >= 0.70 and lo > 0.60)))
    R = pd.DataFrame(res)
    safe_io.write_csv(R, out / "retained.csv")
    x = R[R.renorm & (R.scope == "all")]
    print("retained (renormalized, all neighbours):\n", x.pivot(index="subset", columns="cohort", values="retained").round(2).to_string())
    print("usable:\n", x.pivot(index="subset", columns="cohort", values="usable").to_string())
    print("other cohorts only:\n", R[R.renorm & (R.scope == "other_cohorts")].pivot(index="subset", columns="cohort", values="retained").round(2).to_string())
    print("own cohort only (baseline):\n", R[R.renorm & (R.scope == "own_cohort")].pivot(index="subset", columns="cohort", values="auc").round(3).to_string())
    # ----- real missingness vs simulated slide+gene
    if real:
        pts = np.concatenate([r["patients"] for r in real]); Mn = np.vstack([r["M"] for r in real]); y = lab[pts]
        a_real = np.nanmean([auc_fast(Mn[:, j], y[:, j]) for j in range(3)])
        a_sim = float(x[(x.subset == "gene+slide") & (x.cohort == "all")].auc.iloc[0])
        print(f"real missing miRNA: {len(set(pts))} patients, AUC {a_real:.3f} vs simulated gene+slide {a_sim:.3f}", flush=True)
        safe_io.write_csv(pd.DataFrame([dict(n_patients=len(set(pts)), auc_real=a_real, auc_simulated=a_sim)]), out / "real_vs_simulated.csv")
    C = pd.DataFrame(calib).groupby(["k", "renorm"]).nn_cos.mean().unstack("renorm")
    safe_io.write_csv(C.reset_index(), out / "calibration.csv")
    print("nearest-neighbour cosine by modality count (columns: renormalized?):\n", C.round(3).to_string())
    # ----- thresholds: calibration on even folds, test on odd folds
    cal = [t for t in thr if t["fold"] % 2 == 0]; tst = [t for t in thr if t["fold"] % 2 == 1]
    sim_c = np.concatenate([t["sim"] for t in cal]); mk_c = np.concatenate([t["mink"] for t in cal]); op_c = np.concatenate([t["opp"] for t in cal])
    npairs = sum(t["n"] for t in cal)
    tg = np.sort(sim_c)[::-1][min(len(sim_c) - 1, int(npairs * K_NB / 2))]          # average degree 10
    target = np.nanmean(op_c[(sim_c >= tg) & (mk_c == 3)])
    tk = {}
    for k in (1, 2, 3):
        s_, o_ = sim_c[mk_c == k], op_c[mk_c == k]
        cands = np.quantile(s_, np.linspace(0.5, 0.9995, 400))
        fnr = np.array([np.nanmean(o_[s_ >= c]) for c in cands])
        tk[k] = float(cands[np.nanargmin(np.abs(fnr - target))])
    ev = []
    for t in tst:
        for name, th in (("global", {1: tg, 2: tg, 3: tg}), ("per_min_k", tk)):
            keep = t["sim"] >= np.vectorize(th.get)(t["mink"])
            deg = np.bincount(t["iu"][0][keep], minlength=t["n"]) + np.bincount(t["iu"][1][keep], minlength=t["n"])
            for k in (1, 3):
                sel = keep & (t["mink"] == k)
                ev.append(dict(rule=name, k=k, fnr=np.nanmean(t["opp"][sel]) if sel.any() else np.nan, edges=int(sel.sum()),
                               no_edge_share=float(np.mean(deg[t["kk"] == k] == 0))))
    E = pd.DataFrame(ev).groupby(["rule", "k"]).agg(fnr=("fnr", "mean"), edges=("edges", "sum"), no_edge_share=("no_edge_share", "mean")).reset_index()
    safe_io.write_csv(E, out / "thresholds.csv")
    g, p = E.set_index(["rule", "k"]).loc["global"], E.set_index(["rule", "k"]).loc["per_min_k"]
    dec = dict(global_threshold=tg, per_k=tk, slide_only_fnr_drop=g.loc[1, "fnr"] - p.loc[1, "fnr"],
               slide_only_edge_retention=p.loc[1, "edges"] / max(g.loc[1, "edges"], 1), full_fnr_change=p.loc[3, "fnr"] - g.loc[3, "fnr"])
    dec["adopt_per_k"] = bool(dec["slide_only_fnr_drop"] >= 0.05 and dec["slide_only_edge_retention"] >= 0.5 and abs(dec["full_fnr_change"]) <= 0.01)
    print(E.round(3).to_string(index=False)); print("THRESHOLDS:", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in dec.items()})
    safe_io.write_csv(pd.DataFrame([{k: str(v) for k, v in dec.items()}]), out / "threshold_decision.csv")
    print("RUN 19 COMPLETE" + (" (SMOKE)" if smoke else ""))


if __name__ == "__main__":
    main()
