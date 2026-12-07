"""Run 10 (Nov 25): missing-modality test, rules in missing_modality_test_plan.md (signed off before running). TCGA-BLCA, frozen slides, gene-hub
space of run 1, retrained here to keep the training patients' embeddings. Queries: held-out patients with all five modalities; their modalities are
hidden; the pool (other held-out patients) keeps what it has (aligned mean). k = 5 neighbours.

Arms: A available average; B EHR fill (5 closest training patients on age, sex, stage, grade); C random fill; D cross-modal fill (5 nearest training
patients by the aligned vectors present); E linked graphs (one neighbour list per modality on UNALIGNED PCA features, reciprocal ranks; hidden
modalities reached through the 10 nearest pool patients, weight 0.5).
Patterns: P1 slide only; P2 each omics alone; P3 a random pair; P4 patterns of patients who are really incomplete.
Note: donors' embeddings come from training patients, whose alignment is tighter than that of held-out patients (affects B, C, D alike).

Usage: python run10_missing_modality.py <out dir> [--smoke]
"""
import os
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alignment_utils as A
import joint_space_utils as J
import run1_frozen_shared as R1
import safe_io
import tuning_utils as TU

MODS, K, ARMS = R1.MODS5, 5, "ABCDE"
PATTERNS = ["slide", "gene", "meth", "mirna", "rppa", "random pair", "realistic"]


def unit(x):
    return x / np.clip(np.linalg.norm(x, axis=-1, keepdims=True), 1e-8, None)


def raw_frozen():
    """As R1.load, without centering (needed for the unknown-hospital version)."""
    import comm_run  # noqa: F401  (same environment as run 1)
    import omics_loaders as OL
    import region_match_tcga as RM
    import survival_crosscohort as SV
    import tcga_preproc_check as TP
    ids, sites, arms, clin, gene = R1.load()
    dx, fz = TP.load_slide("keep_backbone"), RM.frozen_table(SV.FROZEN, "keep_backbone")[0]
    both = sorted(set(dx.index) & set(fz.index))
    mirna = pd.read_csv(R1.MIRNA, index_col=0).rename(index=lambda s: s[:12])
    arr, mask = J.stack_modalities({"gene": gene, "meth": OL.load_methylation(TP.CBIO_DIR), "mirna": mirna[~mirna.index.duplicated()],
                                    "rppa": OL.load_rppa(TP.CBIO_DIR), "slide": fz.loc[both]}, ids)
    return ids, sites, arms["slide_frozen"], arr, mask, clin, gene


def ehr(clin):
    e = pd.DataFrame({"age": pd.to_numeric(clin["AGE"], errors="coerce"), "male": (clin["SEX"].astype(str).str.lower() == "male").astype(float),
                      "stage": clin["AJCC_PATHOLOGIC_TUMOR_STAGE"].astype(str).str.strip().map({"Stage I": 1, "Stage II": 2, "Stage III": 3, "Stage IV": 4}),
                      "grade": (clin["GRADE"] == "High Grade").astype(float)})
    e = e.fillna(e.median())
    return ((e - e.mean()) / e.std()).to_numpy()


def fold_vectors(arr, mask, tr, te, seed):
    R = J.prep_fold(arr, mask, R1.TOP_VAR, tr, te, J.CFG["n_pca"])
    heads = J.train_star(R, R1.HUB, R1.SPOKES, J.CFG, seed=seed)
    Zt, Ze = J.embed_all(heads, R, "tr"), J.embed_all(heads, R, "te")
    tab = lambda ix, v: dict(zip(ix, unit(v)))
    return {m: tab(R[m]["itr"], Zt[m]) for m in MODS}, {m: tab(R[m]["ite"], Ze[m]) for m in MODS}, {m: tab(R[m]["ite"], R[m]["Xte"]) for m in MODS}


def evaluate(Ztr, Zte, Xte, E, sites, real, seed):
    """One fold: per query, pattern and arm, the 5 neighbours (positions) and diagnostics."""
    pool = np.array(sorted(set().union(*[set(Zte[m]) for m in MODS])))
    V = unit(np.stack([np.mean([Zte[m][p] for m in MODS if p in Zte[m]], axis=0) for p in pool]))
    queries = [p for p in pool if all(p in Zte[m] for m in MODS)]
    tr_all = np.array(sorted(set().union(*[set(Ztr[m]) for m in MODS])))
    W = {m: (np.array(list(Ztr[m])), np.stack(list(Ztr[m].values()))) for m in MODS}
    TRm = {m: {p: i for i, p in enumerate(W[m][0])} for m in MODS}
    # per-modality ranks among pool patients that have the modality (unaligned features)
    RK = {}
    for m in MODS:
        idx = np.array([p for p in pool if p in Xte[m]])
        S = np.stack([Xte[m][p] for p in idx])
        S = S @ S.T
        np.fill_diagonal(S, -np.inf)
        RK[m] = (idx, {p: i for i, p in enumerate(idx)}, 1 / (10 + np.argsort(np.argsort(-S, 1), 1) + 1.0))
    rng = np.random.default_rng(1000 + seed)
    rows = []
    at = {p: i for i, p in enumerate(pool)}
    for q in queries:
        pat = {m: [m] for m in MODS}
        pat["random pair"] = list(rng.choice(MODS, 2, replace=False))
        pat["realistic"] = list(real[rng.integers(len(real))]) if real else None
        pat["full"] = MODS
        d_e = ((E[tr_all] - E[q]) ** 2).sum(1)
        order_e, order_r = tr_all[np.argsort(d_e)], tr_all[rng.permutation(len(tr_all))]
        pool_e = [p for p in pool[np.argsort(((E[pool] - E[q]) ** 2).sum(1))] if p != q][:K]
        for name, keep in pat.items():
            if not keep:
                continue
            hid = [m for m in MODS if m not in keep]
            zs = [Zte[m][q] for m in keep]
            qA = unit(np.mean(zs, axis=0))
            scores = {}
            for a in ("A",) if name == "full" else ARMS:
                if a == "E":
                    s = np.zeros(len(pool))
                    for m in keep:
                        idx, pos, rk = RK[m]
                        s[[at[p] for p in idx]] += rk[pos[q]]
                    for m in keep:
                        idx, pos, rk = RK[m]
                        for b in idx[np.argsort(-rk[pos[q]])][:10]:
                            if b == q:
                                continue
                            for h in hid:
                                i2, p2, r2 = RK[h]
                                if b in p2:
                                    s[[at[p] for p in i2]] += 0.5 * r2[p2[b]] / (10 * len(hid) * len(keep))
                    scores[a] = s
                    continue
                add = []
                if a != "A":
                    if a == "D":
                        sim = np.full(len(tr_all), -np.inf)
                        for i, p in enumerate(tr_all):
                            c = [W[m][1][TRm[m][p]] @ Zte[m][q] for m in keep if p in TRm[m]]
                            if c:
                                sim[i] = np.mean(c)
                        order = tr_all[np.argsort(-sim)]
                    else:
                        order = order_e if a == "B" else order_r
                    for h in hid:
                        don = [p for p in order if p in TRm[h]][:K]
                        add.append(unit(np.mean([W[h][1][TRm[h][p]] for p in don], axis=0)))
                scores[a] = V @ unit(np.mean(zs + add, axis=0))
            for a, s in scores.items():
                s = s.copy()
                s[at[q]] = -np.inf
                nb = pool[np.argsort(-s)[:K]]
                rows.append(dict(q=q, pattern=name, arm=a, nb=nb, sim=float(np.sort(s)[-K:].mean()), same=np.mean(sites[nb] == sites[q]),
                                 chance=(np.sum(sites[pool] == sites[q]) - 1) / (len(pool) - 1), ehr=len(set(nb) & set(pool_e)) / K))
    return rows


def auc_fast(s, y):
    ok = np.isfinite(y) & np.isfinite(s)
    s, y = s[ok], y[ok]
    n1 = y.sum()
    n0 = len(y) - n1
    return (rankdata(s)[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0) if n1 and n0 else np.nan


def signal(tab, Y, w=None):
    """Mean over seeds and key features of the AUC of the neighbours' mean feature against the query's own. tab: seed -> (queries, S matrix)."""
    out = []
    for q, S in tab.values():
        if w is None:
            i = np.arange(len(q))
        else:
            pos = {p: j for j, p in enumerate(q)}
            i = np.array([pos[p] for p in w if p in pos])
        out.append(np.nanmean([auc_fast(S[i, j], Y[q[i], j]) for j in range(Y.shape[1])]))
    return float(np.mean(out))


def main():
    out, smoke = Path(sys.argv[1]), "--smoke" in sys.argv
    out.mkdir(parents=True, exist_ok=True)
    ids, sites, (carr, mask), rarr, mask2, clin, gene = raw_frozen()
    assert all(np.array_equal(mask[m], mask2[m]) for m in MODS)
    F = R1.features(ids, clin, gene)
    key = [k for k in R1.KEY if k in F.columns]
    Y, E = F[key].to_numpy(float), ehr(clin)
    real = [tuple(m for m in MODS if mask[m][i]) for i in range(len(ids)) if 0 < sum(mask[m][i] for m in MODS) < 5]
    print(f"key features {len(key)}: {key}; really incomplete patients {len(real)}: {pd.Series(['+'.join(r) for r in real]).value_counts().to_dict()}", flush=True)
    seeds = (0,) if smoke else range(5)
    cache = out / ("cache_smoke.pkl" if smoke else "cache.pkl")
    done = pickle.load(open(cache, "rb")) if cache.exists() else {}
    for center in ("known", "unknown"):
        for scheme in ("site", "random"):
            if center == "unknown" and scheme == "random":
                continue
            for s in seeds:
                if (center, scheme, s) in done:
                    continue
                rows = []
                for f, (tr, te) in enumerate(A.make_splits(np.arange(len(ids)), sites, scheme, 5, seed=s)):
                    if smoke and f:
                        break
                    arr = carr
                    if center == "unknown":
                        arr = {}
                        for m in MODS:
                            x, t = rarr[m].copy(), tr[mask[m][tr]]
                            e = te[mask[m][te]]
                            x[e] -= x[t].mean(0)
                            x[t] = TU.site_center(x[t], sites[t])
                            arr[m] = x
                    rows += evaluate(*fold_vectors(arr, mask, tr, te, 0), E, sites, real, 100 * s + f)
                done[center, scheme, s] = rows
                safe_io.dump_pickle(done, cache)
                print(f"  {center} {scheme} seed {s} done ({len(rows)} rows)", flush=True)
    if smoke:
        print("RUN 10 SMOKE OK")
        return
    res, boots = [], {}
    rng = np.random.default_rng(0)
    for center, scheme in (("known", "site"), ("known", "random"), ("unknown", "site")):
        T, info = {}, {}
        for s in seeds:
            d = pd.DataFrame(done[center, scheme, s])
            for (p, a), g in d.groupby(["pattern", "arm"]):
                with np.errstate(all="ignore"):
                    S = np.stack([np.nanmean(Y[n], axis=0) for n in g.nb])
                T.setdefault((p, a), {})[s] = (g.q.to_numpy(), S)
                info.setdefault((p, a), []).append(g)
        full = T[("full", "A")]
        qs = np.unique(np.concatenate([x[0] for x in full.values()]))
        W = [rng.choice(qs, len(qs)) for _ in range(1000)]
        bf = np.array([signal(full, Y, w) for w in W])
        f0 = signal(full, Y)
        print(f"\n{center} hospital, {scheme}: {len(qs)} queries, full-vector key AUC {f0:.3f}", flush=True)
        fullnb = {(s, q): set(n) for s in seeds for q, n in zip(*[pd.DataFrame(done[center, scheme, s]).query("pattern=='full'")[c] for c in ("q", "nb")])}
        for (p, a), tab in T.items():
            if p == "full":
                continue
            g = pd.concat([x.assign(seed=s) for s, x in zip(seeds, info[p, a])])
            b = (np.array([signal(tab, Y, w) for w in W]) - 0.5) / (bf - 0.5)
            boots[center, scheme, p, a] = b
            res.append(dict(center=center, scheme=scheme, pattern=p, arm=a, retained=(signal(tab, Y) - 0.5) / (f0 - 0.5), lo=np.percentile(b, 2.5), hi=np.percentile(b, 97.5),
                            overlap=np.mean([len(set(n) & fullnb[s, q]) / K for s, q, n in zip(g.seed, g.q, g.nb)]), same_hospital=g.same.mean() / g.chance.mean(),
                            ehr_overlap=g.ehr.mean(), mean_sim=g.sim.mean()))
        safe_io.write_csv(pd.DataFrame(res), out / "missing_results.csv")
    R = pd.DataFrame(res)
    for c, sc in (("known", "site"), ("unknown", "site"), ("known", "random")):
        x = R[(R.center == c) & (R.scheme == sc)]
        print(f"\n== {c} hospital, {sc}: retained signal\n", x.pivot(index="pattern", columns="arm", values="retained").reindex(PATTERNS).round(2).to_string())
        print("same-hospital ratio\n", x.pivot(index="pattern", columns="arm", values="same_hospital").reindex(PATTERNS).round(2).to_string())
    x = R[(R.center == "known") & (R.scheme == "site")]
    print("\nfull table, main setting\n", x.round(3).to_string(index=False))
    u = x[(x.arm == "A") & x.pattern.isin(["slide", "gene", "meth", "mirna", "rppa"])]
    u = u.assign(usable=(u.retained >= 0.70) & (u.lo > 0.60) & (u.same_hospital <= 1.5))
    print("\nUSABLE (arm A):\n", u[["pattern", "retained", "lo", "same_hospital", "usable"]].round(2).to_string(index=False))
    g = lambda p, a: boots["known", "site", p, a]
    rt = lambda p, a: float(x[(x.pattern == p) & (x.arm == a)].retained.iloc[0])
    P = sorted((((1 + np.sum(g("slide", a) - g("slide", "A") <= 0)) / 1001), a) for a in "BDE")
    for i, (pv, a) in enumerate(P):
        d = rt("slide", a) - rt("slide", "A")
        c = np.percentile(g("slide", a) - g("slide", "A"), [2.5, 97.5])
        print(f"P1 slide only, {a} minus A: {d:+.3f} [{c[0]:+.3f}, {c[1]:+.3f}], Holm p {min(1, pv * (3 - i)):.3f}, BEATS A: {bool(d >= 0.05 and c[0] > 0 and pv * (3 - i) < 0.05)}")
    for p in PATTERNS:
        c = np.percentile(g(p, "B") - g(p, "C"), [2.5, 97.5])
        print(f"{p}: B minus C {rt(p, 'B') - rt(p, 'C'):+.3f} [{c[0]:+.3f}, {c[1]:+.3f}]")
    print("RUN 10 COMPLETE")


if __name__ == "__main__":
    main()
