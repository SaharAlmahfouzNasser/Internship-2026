"""Run 27i: does the shared space help a patient who has only a slide? Rules: run27i_slide_only_plan.md (Final version, 3 judges).

Every primary arm uses the same reference set: the other held-out-pool patients who have a slide (query excluded).
Arms: 1 (slide embedding vs candidates' full patient vectors, 10 nearest), 1b (slide vs slide in the shared space), 2 (raw slide PCA,
10 nearest), 3 (L2 logistic regression C=0.1 balanced on raw slide PCA, leave-one-out on the candidates), 3b (same on the shared
slide embedding); reported only: ceiling (arm 3 trained on the fold's training patients; inputs rebuilt and checked against the cache),
upper (full patient vector, 10 nearest), and arms 1/2 restricted to other-hospital candidates.
usage: python run27i_slide_only.py <blca|kirc> <out dir> [--smoke]
"""
import json, os, sys, warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alignment_utils as A
import joint_space_utils as J
import run1_frozen_shared as R1
import run20_patient_graph as G
import run27_partB as PB
import safe_io

warnings.filterwarnings("ignore")
K_NB, C_LR, MIN_POS = 10, 0.1, 10
ARMS = ["arm1", "arm1b", "arm2", "arm3", "arm3b", "ceiling", "upper", "arm1_otherhosp", "arm2_otherhosp"]


def knn_share(sim, Yc, k=K_NB):
    """sim: candidates similarity vector; Yc: candidates x F labels (NaN = unknown). Share of the k most similar (per feature, among known)."""
    order = np.argsort(-sim)
    out = np.full(Yc.shape[1], np.nan)
    for j in range(Yc.shape[1]):
        o = order[np.isfinite(Yc[order, j])][:k]
        if len(o):
            out[j] = Yc[o, j].mean()
    return out


def lr_score(Xtr, ytr, x):
    ok = np.isfinite(ytr)
    if ok.sum() < 10 or len(np.unique(ytr[ok])) < 2:
        return np.nan
    m = LogisticRegression(C=C_LR, class_weight="balanced", max_iter=2000).fit(Xtr[ok], ytr[ok])
    return float(m.predict_proba(x[None])[0, 1])


def main():
    cohort, out = sys.argv[1], Path(sys.argv[2]); smoke = "--smoke" in sys.argv
    out.mkdir(parents=True, exist_ok=True)
    seeds, n_boot = ((0,), 50) if smoke else ((0, 1, 2, 3, 4), 1000)
    ids, sites, arr, mask, F, grp, C = {"blca": PB.cohort_blca, "kirc": PB.cohort_kirc}[cohort]()
    rule = np.isin(grp, ("mut", "cna"))
    has_slide = mask["slide"]
    Fr = F.loc[:, rule]
    pos = (Fr[has_slide] == 1).sum()
    keep_cols = [c for c in Fr.columns if pos[c] >= MIN_POS]
    if cohort == "kirc":
        keep_cols += [c for c in F.columns if c.startswith("cna_shallow")]          # reported separately (descriptive)
    names = keep_cols; Y = F[names].to_numpy(float); grp_k = np.array([n.split(":")[0] for n in names])
    print(json.dumps(dict(cohort=cohort, n=len(ids), slide=int(has_slide.sum()), calls=names)), flush=True)
    # rebuild folds and check against the cache
    folds = {(sc, s): A.make_splits(np.arange(len(ids)), sites, sc, 5, seed=s) for sc in ("site", "random") for s in seeds}
    summ = dict(cohort=cohort, calls=names, smoke=smoke, check={})
    res = {}
    for scheme in ("site", "random"):
        N, Fn = Y.shape
        acc = {a: np.zeros((N, Fn)) for a in ARMS}; cnt = {a: np.zeros((N, Fn)) for a in ARMS}
        n_ok = 0
        for s in seeds:
            for f in range(5):
                rec = C.get((scheme, s, f, False))
                if rec is None:
                    continue
                tr, te = folds[(scheme, s)][f]
                R = J.prep_fold(arr, mask, R1.TOP_VAR, tr, te, J.CFG["n_pca"])
                same = np.array_equal(R["slide"]["ite"], rec["ite"]["slide"]) and np.allclose(R["slide"]["Xte"], rec["Xte"]["slide"], atol=1e-4)
                if not same:
                    raise SystemExit(f"STOP: rebuilt slide fold differs from cache ({scheme}, seed {s}, fold {f})")
                n_ok += 1
                pool, V, _ = G.pool_vectors(rec)
                where = {p: i for i, p in enumerate(pool)}
                sl = rec["ite"]["slide"]; Zs = G.unit(rec["Zte"]["slide"]); Xs = G.unit(rec["Xte"]["slide"]); Xs_raw = rec["Xte"]["slide"]
                Vsl = V[[where[p] for p in sl]]
                Ysl = Y[sl]; hs = sites[sl]
                # ceiling: training patients' slide PCA
                Xtr, itr = R["slide"]["Xtr"], R["slide"]["itr"]
                ceil = np.full((len(sl), Fn), np.nan)
                for j in range(Fn):
                    yt = Y[itr, j]; ok = np.isfinite(yt)
                    if ok.sum() >= 10 and len(np.unique(yt[ok])) == 2:
                        ceil[:, j] = LogisticRegression(C=C_LR, class_weight="balanced", max_iter=2000).fit(Xtr[ok], yt[ok]).predict_proba(Xs_raw)[:, 1]
                for i in range(len(sl)):
                    cand = np.delete(np.arange(len(sl)), i)
                    other = cand[hs[cand] != hs[i]]
                    sc_ = {"arm1": knn_share(Vsl[cand] @ Zs[i], Ysl[cand]), "arm1b": knn_share(Zs[cand] @ Zs[i], Ysl[cand]),
                           "arm2": knn_share(Xs[cand] @ Xs[i], Ysl[cand]), "upper": knn_share(Vsl[cand] @ Vsl[i], Ysl[cand]),
                           "arm3": np.array([lr_score(Xs_raw[cand], Ysl[cand, j], Xs_raw[i]) for j in range(Fn)]),
                           "arm3b": np.array([lr_score(rec["Zte"]["slide"][cand], Ysl[cand, j], rec["Zte"]["slide"][i]) for j in range(Fn)]),
                           "ceiling": ceil[i]}
                    if len(other) >= K_NB:
                        sc_["arm1_otherhosp"] = knn_share(Vsl[other] @ Zs[i], Ysl[other]); sc_["arm2_otherhosp"] = knn_share(Xs[other] @ Xs[i], Ysl[other])
                    p = sl[i]
                    for a, v in sc_.items():
                        ok = np.isfinite(v); acc[a][p] += np.where(ok, v, 0); cnt[a][p] += ok
        summ["check"][scheme] = f"{n_ok} folds rebuilt and identical to the cache"
        print(scheme, summ["check"][scheme], flush=True)
        with np.errstate(invalid="ignore"):
            P = {a: acc[a] / cnt[a] for a in ARMS}
        rows = [dict(scheme=scheme, call=n, group=grp_k[j], positives=int(np.nansum(Y[has_slide, j])), **{a: G.auc(P[a][:, j], Y[:, j]) for a in ARMS}) for j, n in enumerate(names)]
        T = pd.DataFrame(rows); res[scheme] = T
        rulecols = np.isin(grp_k, ("mut", "cna"))
        units = sites if scheme == "site" else np.array(ids)
        u = np.unique(units[has_slide]); mem = {x: np.where((units == x) & has_slide)[0] for x in u}; rng = np.random.default_rng(17)
        def mean_auc(a, idx, cols):
            return np.nanmean([G.auc(P[a][idx, j], Y[idx, j]) for j in np.where(cols)[0]])
        allidx = np.where(has_slide)[0]
        groups = {"rule": rulecols, "mut": grp_k == "mut", "cna": grp_k == "cna"}
        if cohort == "kirc":
            groups["cna_shallow"] = grp_k == "cna_shallow"
        boots = [np.concatenate([mem[x] for x in rng.choice(u, len(u))]) for _ in range(n_boot)]
        out_s = {}
        for gname, cols in groups.items():
            if not cols.any():
                continue
            pt = {a: mean_auc(a, allidx, cols) for a in ARMS}
            B = {a: np.array([mean_auc(a, ix, cols) for ix in boots]) for a in ("arm1", "arm2", "arm3", "arm1b", "arm3b")}
            d = lambda x, y: [pt[x] - pt[y], float(np.nanpercentile(B[x] - B[y], 2.5)), float(np.nanpercentile(B[x] - B[y], 97.5))]
            out_s[gname] = dict(mean_auc=pt, arm3_ci=[float(np.nanpercentile(B["arm3"], 2.5)), float(np.nanpercentile(B["arm3"], 97.5))],
                                arm1_minus_arm2=d("arm1", "arm2"), arm1_minus_arm3=d("arm1", "arm3"), arm1_minus_arm1b=d("arm1", "arm1b"),
                                arm3b_minus_arm3=d("arm3b", "arm3"))
        r = out_s["rule"]
        moot = r["arm3_ci"][0] <= 0.5
        helps = r["arm1_minus_arm2"][1] > 0 and r["arm1_minus_arm3"][1] > 0
        norole = r["arm1_minus_arm2"][2] < 0.02 and r["arm1_minus_arm3"][2] < 0.02
        out_s["reading"] = "moot (slide carries no usable molecular signal)" if moot else "helps" if helps else "no added role" if norole else "inconclusive"
        summ[scheme] = out_s
        print(scheme, json.dumps({g: {k: (v if not isinstance(v, dict) else {a: round(x, 3) for a, x in v.items()}) for k, v in d_.items()} if isinstance(d_, dict) else d_ for g, d_ in out_s.items()}, default=float), flush=True)
        safe_io.dump_json(summ, out / f"{cohort}_27i_summary.json", indent=1, default=float)
    safe_io.write_csv(pd.concat(res.values()), out / f"{cohort}_27i_per_call.csv", index=False)
    print(res["site"].round(3).to_string(index=False))
    print(f"RUN 27i {cohort} COMPLETE" + (" (SMOKE)" if smoke else ""), flush=True)


if __name__ == "__main__":
    main()
