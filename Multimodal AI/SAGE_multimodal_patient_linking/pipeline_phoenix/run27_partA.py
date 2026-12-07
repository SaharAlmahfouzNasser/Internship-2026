"""Run 27 Part A: what the TCGA-BLCA patient graph's edges mean (rules: run27_patient_graph_eval_plan.md, Final version, 3 judges).

Items: A1 (edge meaning: co-carrier lift, edges vs non-edges, cosine bins, comparators, edge cards, forced edges),
M1 (clinical neighbour agreement), M3 (summary stability, with null), M4 (masking reliability r(k)),
A4 (edge confidence weight checks; shared-modality similarity comparison), A5 (neighbourhood summary vs pool base rate + random-10).
Held-out pools = run 1's cached cross-validated embeddings (frozen arm), edge rule rebuilt in each pool (as run 20).
Primary scheme = held-out hospitals ("site"), as run 20; random splits reported.

usage: python run27_partA.py <out dir> <run1 embeddings.pkl> <run20 release dir> [--smoke]
"""
import hashlib, itertools, json, os, pickle, sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binom, spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run1_frozen_shared as R1
import run20_patient_graph as G
import safe_io

ARM, DEG = "slide_frozen", 10
RULE_GROUPS = ("mut", "cna", "dclin")
BINS = [-1.0, 0.0, 0.1, 0.2, 0.3, 0.35, 0.409, 0.5, 1.0001]


# ----------------------------------------------------------------------------- labels
def labels(ids, clin, gene):
    F = R1.features(ids, clin, gene)                       # run 20's 35 features
    extra = {}
    g = clin["GRADE"].astype(str).reindex(ids)
    extra["dclin: high grade"] = g.map({"High Grade": 1.0, "Low Grade": 0.0})
    age = pd.to_numeric(clin["AGE"], errors="coerce").reindex(ids)
    extra["demo: age >= 70"] = (age >= 70).astype(float).where(age.notna())
    sx = clin["SEX"].astype(str).reindex(ids)
    extra["demo: male"] = sx.map({"Male": 1.0, "Female": 0.0})
    t = pd.to_numeric(clin["OS_MONTHS"], errors="coerce").reindex(ids)
    e = clin["OS_STATUS"].astype(str).str.startswith("1").reindex(ids)
    d3 = pd.Series(np.nan, index=ids)
    d3[(e) & (t <= 36) & (t >= 0)] = 1.0
    d3[(t > 36)] = 0.0
    extra["outcome: death within 3 years"] = d3
    X = pd.DataFrame(extra, index=ids)
    X = X[[c for c in X if (X[c] == 1).sum() >= 30 and (X[c] == 0).sum() >= 30]]     # run 20 inclusion rule, applied to the added traits
    F = F.rename(columns=lambda c: ("d" + c) if c.startswith("clin: ") else c.replace("immune/stromal: ", "rna: immune/stromal "))
    F = pd.concat([F, X], axis=1)
    grp = np.array([c.split(":")[0] for c in F.columns])
    return F, grp, t.to_numpy(float), e.to_numpy(bool)


# ----------------------------------------------------------------------------- co-carrier lift with patient weights
def lift_terms(Y, K, A, w):
    """Per feature: weighted share of pairs in A where both carry, among pairs in A where both are known; and weighted prevalence.
    Y: n x F (0/1 with NaN->0), K: n x F known mask, A: n x n 0/1 pair mask (symmetric, zero diagonal), w: n weights."""
    wy, wk = w[:, None] * Y, w[:, None] * K
    num = (wy * (A @ wy)).sum(0); den = (wk * (A @ wk)).sum(0)
    p = wy.sum(0) / np.clip(wk.sum(0), 1e-12, None)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (num / den) / p ** 2


def kappa_pairs(Y, K, A):
    """Cohen's kappa per feature over unordered pairs in A (both known)."""
    out = []
    iu = np.triu_indices(len(A), 1)
    m = A[iu] > 0
    for j in range(Y.shape[1]):
        k = (K[:, j][iu[0]] * K[:, j][iu[1]] > 0) & m
        a, b = Y[iu[0][k], j], Y[iu[1][k], j]
        if len(a) < 10:
            out.append(np.nan); continue
        po = np.mean(a == b); pa, pb = a.mean(), b.mean()
        pe = pa * pb + (1 - pa) * (1 - pb)
        out.append((po - pe) / (1 - pe) if pe < 1 else np.nan)
    return np.array(out)


def group_mean(v, grp, groups=RULE_GROUPS):
    per = {g: np.nanmean(v[grp == g]) if np.any(grp == g) else np.nan for g in set(grp)}
    return float(np.nanmean([per.get(g, np.nan) for g in groups])), per     # a cohort may lack a group (HTMCP-CC: no mutation calls)


# ----------------------------------------------------------------------------- pools
def pools(C, scheme, seeds, n_folds, sh=False, ts=0):
    for s in seeds:
        for f in range(n_folds):
            yield s, f, C[(ARM, scheme, s, f, ts, sh)]


def adj(nb, n):
    A = np.zeros((n, n))
    for i, js in enumerate(nb):
        A[i, js] = 1
    return np.maximum(A, A.T)


def rna_only_sim(rec, pool):
    where = {p: i for i, p in enumerate(pool)}
    S = np.full((len(pool), len(pool)), -1.0)
    rows = np.array([where[p] for p in rec["ite"]["gene"]]); X = G.unit(rec["Xte"]["gene"])
    S[np.ix_(rows, rows)] = X @ X.T
    return S, np.isin(np.arange(len(pool)), rows)


def boot_weights(units, n, rng):
    """Resample units (patients or hospitals); return per-patient multiplicity weights for n replicates."""
    u, inv = np.unique(units, return_inverse=True)
    W = np.zeros((n, len(units)))
    for b in range(n):
        cnt = np.bincount(rng.integers(0, len(u), len(u)), minlength=len(u))
        W[b] = cnt[inv]
    return W


# ----------------------------------------------------------------------------- A1
def a1(C, Y0, K, grp, sites, ids, scheme, seeds, n_folds, n_boot, rng):
    units = sites if scheme == "site" else np.array(ids)
    W = boot_weights(units, n_boot, rng)
    variants = {"aligned": dict(sh=False), "shuffled": dict(sh=True)}
    acc = {}  # key -> list over pools of (point lift vector, boot lift matrix)
    bins_acc = {b: [] for b in range(len(BINS) - 1)}; bins_boot = {b: [] for b in range(len(BINS) - 1)}
    within = []; tert = []
    for v, kw in variants.items():
        for s, f, rec in pools(C, scheme, seeds, n_folds, **kw):
            pool, V, cnt = G.pool_vectors(rec)
            S = V @ V.T; n = len(pool)
            nb, fl, thr = G.edge_rule(S)
            A = adj(nb, n); NE = 1 - A - np.eye(n)
            same = (sites[pool][:, None] == sites[pool][None, :]).astype(float)
            Yp, Kp = Y0[pool], K[pool]
            masks = {"edges": A, "nonedges": NE, "nonedges_same_hospital": NE * same}
            if v == "aligned":
                Srna, has = rna_only_sim(rec, pool)
                sub = np.where(has)[0]
                nbr, _, _ = G.edge_rule(Srna[np.ix_(sub, sub)])
                Ar = np.zeros((n, n)); Ar[np.ix_(sub, sub)] = adj(nbr, len(sub))
                masks["rna_only_edges"] = Ar
                NEr = np.zeros((n, n)); NEr[np.ix_(sub, sub)] = 1 - Ar[np.ix_(sub, sub)] - np.eye(len(sub))
                masks["rna_only_nonedges"] = NEr
                iu = np.triu_indices(n, 1); cs = S[iu]
                for b in range(len(BINS) - 1):
                    Mb = np.zeros((n, n)); sel = (cs >= BINS[b]) & (cs < BINS[b + 1])
                    Mb[iu[0][sel], iu[1][sel]] = 1; Mb = Mb + Mb.T
                    if sel.sum() >= 20:
                        bins_acc[b].append(lift_terms(Yp, Kp, Mb, np.ones(n)))
                        bins_boot[b].append(np.array([lift_terms(Yp, Kp, Mb, W[k][pool]) for k in range(len(W))]))
                ec = S * A; ev = ec[ec > 0]
                if len(ev) > 30:
                    lo, hi = np.percentile(ev, [33.3, 66.7])
                    for nm, sel in (("edge_bottom_third", (ec > 0) & (ec <= lo)), ("edge_top_third", ec > hi)):
                        within.append((nm, lift_terms(Yp, Kp, sel.astype(float), np.ones(n))))
            for nm, M in masks.items():
                key = f"{v}|{nm}"
                acc.setdefault(key, []).append((lift_terms(Yp, Kp, M, np.ones(n)), np.array([lift_terms(Yp, Kp, M, W[k][pool]) for k in range(len(W))])))
    point = {k: np.nanmean(np.stack([a for a, _ in L]), 0) for k, L in acc.items()}
    boot = {k: np.nanmean(np.stack([b for _, b in L]), 0) for k, L in acc.items()}
    gm = lambda vec: group_mean(vec, grp)[0]
    rows = []
    for k in point:
        rows.append(dict(scheme=scheme, set=k, rule_group_mean=gm(point[k]),
                         **{f"lift_{g}": group_mean(point[k], grp)[1].get(g) for g in sorted(set(grp))}))
    diff = lambda a, b: np.array([gm(boot[a][i]) - gm(boot[b][i]) for i in range(len(W))])
    d = diff("aligned|edges", "aligned|nonedges")
    res = dict(edges_minus_nonedges=gm(point["aligned|edges"]) - gm(point["aligned|nonedges"]),
               lo=float(np.nanpercentile(d, 2.5)), hi=float(np.nanpercentile(d, 97.5)))
    for a, b, nm in (("aligned|edges", "shuffled|edges", "aligned_minus_shuffled_edges"), ("aligned|edges", "aligned|rna_only_edges", "aligned_minus_rna_only_edges"),
                     ("aligned|edges", "aligned|nonedges_same_hospital", "edges_minus_same_hospital_nonedges")):
        dd = diff(a, b)
        res[nm] = [gm(point[a]) - gm(point[b]), float(np.nanpercentile(dd, 2.5)), float(np.nanpercentile(dd, 97.5))]
    # bins
    mids, vals, bvals = [], [], []
    for b in range(len(BINS) - 1):
        if bins_acc[b]:
            mids.append((BINS[b] + min(BINS[b + 1], 1)) / 2)
            vals.append(gm(np.nanmean(np.stack(bins_acc[b]), 0)))
            bb = np.nanmean(np.stack(bins_boot[b]), 0)
            bvals.append([gm(bb[i]) for i in range(len(W))])
    bvals = np.array(bvals)
    rho = spearmanr(mids, vals).correlation
    rb = [spearmanr(mids, bvals[:, i]).correlation for i in range(bvals.shape[1])]
    bin_rows = [dict(scheme=scheme, bin_lo=BINS[b], bin_hi=BINS[b + 1], **{f"lift_{g}": group_mean(np.nanmean(np.stack(bins_acc[b]), 0), grp)[1].get(g) for g in sorted(set(grp))},
                     rule_group_mean=gm(np.nanmean(np.stack(bins_acc[b]), 0)), n_pools=len(bins_acc[b])) for b in range(len(BINS) - 1) if bins_acc[b]]
    res["spearman_bins"] = [float(rho), float(np.nanpercentile(rb, 2.5)), float(np.nanpercentile(rb, 97.5))]
    wt = {nm: gm(np.nanmean(np.stack([v for n2, v in within if n2 == nm]), 0)) for nm in ("edge_bottom_third", "edge_top_third")}
    res["within_edge_gradient"] = wt
    return pd.DataFrame(rows), pd.DataFrame(bin_rows), res


def released_check(rel, Y0, K, grp, ids):
    E = pd.read_csv(next(rel.glob("*_edges.csv"))); emb = np.load(next(rel.glob("*_embeddings.npy")))
    pid = pd.read_csv(next(rel.glob("*_embedding_ids.csv"))).patient.tolist()
    pos = {p: i for i, p in enumerate(ids)}; rows = np.array([pos[p] for p in pid])
    n = len(pid); A = np.zeros((n, n)); w = {p: i for i, p in enumerate(pid)}
    for s, t in zip(E.source, E.target):
        A[w[s], w[t]] = A[w[t], w[s]] = 1
    NE = 1 - A - np.eye(n)
    Yp, Kp = Y0[rows], K[rows]
    le, ln = lift_terms(Yp, Kp, A, np.ones(n)), lift_terms(Yp, Kp, NE, np.ones(n))
    ke, kn = kappa_pairs(Yp, Kp, A), kappa_pairs(Yp, Kp, NE)
    out = dict(edges=group_mean(le, grp)[0], nonedges=group_mean(ln, grp)[0], kappa_edges=group_mean(ke, grp)[1], kappa_nonedges=group_mean(kn, grp)[1],
               lift_edges_by_group=group_mean(le, grp)[1], lift_nonedges_by_group=group_mean(ln, grp)[1])
    return out, (emb, pid, E, rows)


# ----------------------------------------------------------------------------- edge cards and forced edges
CARD_FIELDS = ["age", "sex", "stage", "pT", "pN", "histological_subtype", "grade", "hospital"]


def edge_cards(rel, emb, pid, E, F, out, rng):
    nodes = pd.read_csv(next(rel.glob("*_nodes.csv"))).set_index("patient")
    S = emb @ emb.T; np.fill_diagonal(S, np.nan)
    pos = {p: i for i, p in enumerate(pid)}
    Es = E.sort_values("cosine", ascending=False)
    strata = {"strongest": Es.head(6), "median": Es.iloc[len(Es) // 2 - 3: len(Es) // 2 + 3], "just_above_cutoff": Es[(Es.cosine >= 0.409) & (Es.cosine < 0.43) & ~Es.forced].sample(6, random_state=0),
              "forced": Es[Es.forced]}
    iu = np.triu_indices(len(pid), 1); cs = S[iu]
    eset = {(min(pos[a], pos[b]), max(pos[a], pos[b])) for a, b in zip(E.source, E.target)}
    below = [(i, j) for i, j, c in zip(iu[0], iu[1], cs) if 0.38 <= c < 0.409 and (i, j) not in eset]
    near0 = [(i, j) for i, j, c in zip(iu[0], iu[1], cs) if -0.02 <= c <= 0.02]
    pairs = [(nm, r.source, r.target) for nm, D in strata.items() for _, r in D.iterrows()]
    for nm, L in (("just_below_cutoff", below), ("near_zero", near0)):
        for k in rng.choice(len(L), 5, replace=False):
            i, j = L[k]; pairs.append((nm, pid[i], pid[j]))
    feats = [c for c in F.columns if c.split(":")[0] in ("mut", "cna")]
    cards, key = [], []
    order = rng.permutation(len(pairs))
    for cid, k in enumerate(order):
        nm, a, b = pairs[k]
        def desc(p):
            d = {f: (None if pd.isna(nodes.loc[p, f]) else nodes.loc[p, f]) for f in CARD_FIELDS if f in nodes.columns}
            d["mutations"] = [f.split(": ")[1] for f in feats if f.startswith("mut") and F.loc[p, f] == 1]
            d["copy_number"] = [f.split(": ")[1] for f in feats if f.startswith("cna") and F.loc[p, f] == 1]
            d["mutation_profiled"] = bool(F.loc[p, [f for f in feats if f.startswith("mut")]].notna().any())
            return d
        cards.append(dict(card=cid + 1, patient_A=desc(a), patient_B=desc(b)))
        key.append(dict(card=cid + 1, stratum=nm, a=a, b=b, cosine=float(S[pos[a], pos[b]])))
    safe_io.dump_json(cards, out / "A1_edge_cards_blind.json", indent=1, default=str)
    safe_io.write_csv(pd.DataFrame(key), out / "A1_edge_cards_key.csv", index=False)
    fe = []
    for _, r in Es[Es.forced].iterrows():
        for p in (r.source, r.target):
            i = pos[p]; top = np.argsort(-np.nan_to_num(S[i], nan=-9))[:10]
            fe.append(dict(edge=f"{r.source}-{r.target}", patient=p, n_modalities=int(nodes.loc[p, "n_modalities"]), degree=int(nodes.loc[p, "degree"]),
                           top10=[(pid[j], round(float(S[i, j]), 3)) for j in top]))
    safe_io.dump_json(fe, out / "A1_forced_edges.json", indent=1, default=str)


# ----------------------------------------------------------------------------- neighbour scores (M1, A4, A5 share these)
def neighbour_lists(C, scheme, seeds, n_folds, sim="aligned", sh=False):
    for s, f, rec in pools(C, scheme, seeds, n_folds, sh=sh):
        pool, V, cnt = G.pool_vectors(rec)
        S = V @ V.T if sim == "aligned" else shared_sim(rec, pool)
        nb, fl, _ = G.edge_rule(S)
        yield s, f, rec, pool, S, nb, cnt


def nb_means(Y, pool, nb, min_known=1):
    out = np.full((len(pool), Y.shape[1]), np.nan)
    Yp = Y[pool]
    for i, js in enumerate(nb):
        if len(js):
            k = np.isfinite(Yp[js]).sum(0)
            with np.errstate(all="ignore"):
                m = np.nanmean(Yp[js], 0)
            m[k < min_known] = np.nan
            out[i] = m
    return out


def per_patient_scores(C, Y, scheme, seeds, n_folds, min_known, **kw):
    N, Fn = Y.shape; acc, cnt = np.zeros((N, Fn)), np.zeros((N, Fn))
    for s, f, rec, pool, S, nb, c in neighbour_lists(C, scheme, seeds, n_folds, **kw):
        M = nb_means(Y, pool, nb, min_known); ok = np.isfinite(M)
        acc[pool] += np.where(ok, M, 0); cnt[pool] += ok
    with np.errstate(invalid="ignore"):
        return acc / cnt


def cindex(score, t, e):
    ok = np.isfinite(score) & np.isfinite(t) & (t >= 0); s, t, e = score[ok], t[ok], e[ok]
    num = den = 0.0
    for i in np.where(e)[0]:
        later = t > t[i]
        den += later.sum(); num += (s[i] > s[later]).sum() + 0.5 * (s[i] == s[later]).sum()
    return num / den if den else np.nan


def m1(C, Y, names, grp, sites, ids, t, e, seeds, n_folds, n_boot):
    rows, extra = [], {}
    for scheme in ("site", "random"):
        P = {v: per_patient_scores(C, Y, scheme, seeds, n_folds, 1, sh=(v == "shuffled")) for v in ("aligned", "shuffled")}
        jo = [j for j, n in enumerate(names) if n.startswith("outcome")]      # 3-year death: >= 5 evaluable neighbours
        for v in P:
            P[v][:, jo] = per_patient_scores(C, Y[:, jo], scheme, seeds, n_folds, 5, sh=(v == "shuffled"))
        units = sites if scheme == "site" else np.array(ids)
        r = np.random.default_rng(7)
        u = np.unique(units); members = {x: np.where(units == x)[0] for x in u}
        idxs = [np.concatenate([members[x] for x in r.choice(u, len(u))]) for _ in range(n_boot)]
        for j, n in enumerate(names):
            a, sh = G.auc(P["aligned"][:, j], Y[:, j]), G.auc(P["shuffled"][:, j], Y[:, j])
            d = [G.auc(P["aligned"][ix, j], Y[ix, j]) - G.auc(P["shuffled"][ix, j], Y[ix, j]) for ix in idxs]
            rows.append(dict(scheme=scheme, trait=n, group=grp[j], n_targets=int(np.sum(np.isfinite(Y[:, j]) & np.isfinite(P["aligned"][:, j]))),
                             auc_aligned=a, auc_shuffled=sh, diff=a - sh, diff_lo=np.nanpercentile(d, 2.5), diff_hi=np.nanpercentile(d, 97.5),
                             captured=bool(np.nanpercentile(d, 2.5) > 0)))
        jd = names.index("outcome: death within 3 years")
        extra[scheme] = dict(cindex_neighbour_death_share=cindex(P["aligned"][:, jd], t, e),
                             n_targets_death3=int(np.isfinite(Y[:, jd]).sum()), n_dropped_censored_before_3y=int(np.sum(np.isnan(Y[:, jd]) & np.isfinite(t) & (t >= 0))))
    return pd.DataFrame(rows), extra


# ----------------------------------------------------------------------------- M3 summary stability
def summaries(V, Y0, K, nb_fn):
    S = V @ V.T; nb, _, _ = G.edge_rule(S)
    base = (Y0 * K).sum(0) / np.clip(K.sum(0), 1, None)
    out = np.full(Y0.shape, np.nan)
    for i, js in enumerate(nb):
        k = K[js].sum(0)
        with np.errstate(invalid="ignore"):
            m = (Y0[js] * K[js]).sum(0) / k
        m[k == 0] = np.nan
        out[i] = m - base
    return out


def m3(arr, mask, Y, rule_cols, n_sub, seeds, rng):
    Y0, K = np.nan_to_num(Y[:, rule_cols]), np.isfinite(Y[:, rule_cols]).astype(float)
    allp = np.arange(len(Y))
    Vf, hasf, _ = G.released_vectors(arr, mask, allp, seeds)
    keep = np.where(hasf)[0]
    Sf = summaries(Vf[keep], Y0[keep], K[keep], None); Sf = Sf - np.nanmean(Sf, 0)
    own, null = [], []
    for d in range(n_sub):
        sub = np.sort(rng.choice(keep, int(0.8 * len(keep)), replace=False))
        Vs, hs, _ = G.released_vectors(arr, mask, sub, seeds)
        Ss = summaries(Vs[sub], Y0[sub], K[sub], None); Ss = Ss - np.nanmean(Ss, 0)
        loc = np.searchsorted(keep, sub)
        F_ = Sf[loc]
        def corr(a, b):
            ok = np.isfinite(a) & np.isfinite(b)
            return np.corrcoef(a[ok], b[ok])[0, 1] if ok.sum() >= 5 and a[ok].std() > 0 and b[ok].std() > 0 else np.nan
        own += [corr(F_[i], Ss[i]) for i in range(len(sub))]
        perm = rng.permutation(len(sub))
        null += [corr(F_[i], Ss[perm[i]]) for i in range(len(sub)) if perm[i] != i]
        print(f"  M3 subsample {d} done", flush=True)
    med, n95 = float(np.nanmedian(own)), float(np.nanpercentile(null, 95))
    return dict(median_own=med, null_median=float(np.nanmedian(null)), null_95=n95, passes=bool(med >= 0.6 and med > n95), n_pairs=len(own))


# ----------------------------------------------------------------------------- M4 masking + shared-modality similarity
def shared_sim(rec, pool, drop=None):
    """Mean over modalities both patients have of the per-modality cosine, z-scored within each modality over the pool's pairs.
    drop: dict patient_row -> set of modalities to hide for that row."""
    where = {p: i for i, p in enumerate(pool)}; n = len(pool)
    S, Cn = np.zeros((n, n)), np.zeros((n, n))
    for m, ite in rec["ite"].items():
        rows = np.array([where[p] for p in ite]); X = G.unit(rec["Zte"][m])
        M = X @ X.T; iu = np.triu_indices(len(rows), 1); mu, sd = M[iu].mean(), M[iu].std()
        Z = (M - mu) / sd
        h = np.ones(len(rows))
        if drop:
            for k, r in enumerate(rows):
                if m in drop.get(r, ()):
                    h[k] = 0
        HH = np.outer(h, h)
        S[np.ix_(rows, rows)] += Z * HH; Cn[np.ix_(rows, rows)] += HH
    with np.errstate(invalid="ignore"):
        S = S / Cn
    S[Cn == 0] = -9
    return S


def masked_vector(rec, pool, row, keep_mods):
    where = {p: i for i, p in enumerate(pool)}; v = np.zeros(rec["Zte"]["gene"].shape[1]); c = 0
    for m, ite in rec["ite"].items():
        if m in keep_mods:
            k = np.where(ite == pool[row])[0]
            if len(k):
                v += G.unit(rec["Zte"][m][k])[0]; c += 1
    return G.unit((v / max(c, 1))[None])[0]


def mask_sets(observed):
    sp = ["slide", "meth", "mirna", "rppa"]
    sets = [("gene",) + c for r in (1, 2, 3) for c in itertools.combinations(sp, r)]
    sets += [("slide",)]
    for o in observed:
        if o not in sets and len(o) < 5:
            sets.append(o)
    return sets


def m4_a4(C, Y, grp, rule_cols, sites, mask, ids, seeds, n_folds, n_boot):
    mods = R1.MODS5
    observed = sorted({tuple(m for m in mods if mask[m][i]) for i in range(len(ids))})
    sets = mask_sets(observed)
    recs = []
    for scheme in ("site", "random"):
        for s, f, rec in pools(C, scheme, seeds, n_folds):
            pool, V, cnt = G.pool_vectors(rec)
            S = V @ V.T; np.fill_diagonal(S, -np.inf)
            Ssh = shared_sim(rec, pool); np.fill_diagonal(Ssh, -np.inf)
            full = np.where(cnt == 5)[0]
            for i in full:
                ref = set(np.argsort(-S[i])[:10]); ref_sh = set(np.argsort(-Ssh[i])[:10])
                for ks in sets:
                    v = masked_vector(rec, pool, i, ks)
                    si = V @ v; si[i] = -np.inf
                    nb = set(np.argsort(-si)[:10])
                    Sm = shared_sim(rec, pool, drop={i: set(mods) - set(ks)}); Sm[i, i] = -np.inf
                    nb_sh = set(np.argsort(-Sm[i])[:10])
                    recs.append(dict(scheme=scheme, seed=s, fold=f, patient=ids[pool[i]], hospital=sites[pool[i]], kept="+".join(ks), k=len(ks),
                                     overlap=len(nb & ref) / 10, overlap_shared=len(nb_sh & ref_sh) / 10))
    M4 = pd.DataFrame(recs)
    r = M4[M4.scheme == "site"].groupby("kept").overlap.mean().to_dict(); r["+".join(mods)] = 1.0
    return M4, r, observed


def edge_weight_checks(C, Y0, K, grp, cnt_mask_r, ids, mask, seeds, n_folds):
    mods = R1.MODS5
    pat = {i: "+".join(m for m in mods if mask[m][i]) for i in range(len(ids))}
    def rr(i):
        p = pat[i]
        return cnt_mask_r.get(p, min(cnt_mask_r.values()))
    rows = []
    for s, f, rec in pools(C, "site", seeds, n_folds):
        pool, V, cnt = G.pool_vectors(rec); S = V @ V.T; nb, fl, _ = G.edge_rule(S); n = len(pool)
        A = adj(nb, n); Wt = np.array([[rr(pool[i]) * rr(pool[j]) for j in range(n)] for i in range(n)])
        ew = Wt[A > 0]
        if len(np.unique(ew)) < 2:
            continue
        cuts = np.quantile(ew, [1 / 3, 2 / 3])
        for nm, sel in (("low", Wt <= cuts[0]), ("mid", (Wt > cuts[0]) & (Wt <= cuts[1])), ("high", Wt > cuts[1])):
            M = A * sel
            if M.sum() > 0:
                rows.append(dict(seed=s, fold=f, tertile=nm, n_edges=int(M.sum() / 2), lift=group_mean(lift_terms(Y0[pool], K[pool], M, np.ones(n)), grp)[0]))
    return pd.DataFrame(rows)


def a4_compare(C, Y, grp, sites, seeds, n_folds, n_boot):
    rule = np.isin(grp, RULE_GROUPS)
    P = {v: per_patient_scores(C, Y, "site", seeds, n_folds, 1, sim=v) for v in ("aligned", "shared")}
    B = G.boot_mean_auc([P["aligned"][:, rule], P["shared"][:, rule]], Y[:, rule], sites, n=n_boot)
    d = B[:, 1] - B[:, 0]
    a = np.nanmean(G.feature_aucs(P["aligned"][:, rule], Y[:, rule])); sh = np.nanmean(G.feature_aucs(P["shared"][:, rule], Y[:, rule]))
    return dict(auc_patient_vector=a, auc_shared_modality=sh, diff=sh - a, lo=float(np.percentile(d, 2.5)), hi=float(np.percentile(d, 97.5)))


# ----------------------------------------------------------------------------- A5
def bh(p):
    p = np.asarray(p); n = len(p); o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def call(Yp, cand, js, base_idx_known):
    """Enriched calls for one patient: binomial one-sided, BH within patient (q<0.10), >=3 carriers."""
    res = []
    pv, meta = [], []
    for j in range(Yp.shape[1]):
        kc = cand[np.isfinite(Yp[cand, j])]
        if len(kc) < 5:
            continue
        p0 = Yp[kc, j].mean()
        kn = js[np.isfinite(Yp[js, j])]
        if len(kn) == 0 or p0 in (0, 1):
            continue
        c = int(Yp[kn, j].sum())
        pv.append(binom.sf(c - 1, len(kn), p0)); meta.append((j, c, p0))
    if not pv:
        return res
    q = bh(pv)
    for (j, c, p0), qq in zip(meta, q):
        if qq < 0.10 and c >= 3:
            res.append((j, p0))
    return res


def a5(C, Y, names, grp, sites, seeds, n_folds, n_boot, rng, stage_col):
    mc = np.where(np.isin(grp, ("mut", "cna")))[0]
    Yr = Y[:, mc]
    recs = []
    for scheme in ("site", "random"):
        for s, f, rec, pool, S, nb, cnt in neighbour_lists(C, scheme, seeds, n_folds):
            Yp = Yr[pool]; n = len(pool)
            st = Y[pool, stage_col]
            for i in range(n):
                cand = np.delete(np.arange(n), i)
                arms = {"graph": nb[i], "random10": rng.choice(cand, 10, replace=False)}
                if np.isfinite(st[i]):
                    filt = nb[i][st[nb[i]] == st[i]]
                    arms["graph_stage_filtered"] = filt
                for arm, js in arms.items():
                    if arm == "graph_stage_filtered" and len(js) < 5:
                        recs.append(dict(scheme=scheme, arm=arm, patient=pool[i], hospital=sites[pool[i]], feature=None, own=np.nan, p0=np.nan, too_few=True)); continue
                    for j, p0 in call(Yp, cand, np.asarray(js), None):
                        recs.append(dict(scheme=scheme, arm=arm, patient=pool[i], hospital=sites[pool[i]], feature=names[mc[j]], own=Yp[i, j], p0=p0, too_few=False))
    D = pd.DataFrame(recs)
    out = {}
    for scheme in ("site", "random"):
        d = D[(D.scheme == scheme) & ~D.too_few & D.own.notna()]
        units = "hospital" if scheme == "site" else "patient"
        r = np.random.default_rng(11)
        u = d[units].unique()
        def stat(dd):
            g = dd[dd.arm == "graph"]; c = dd[dd.arm == "random10"]
            pg = g.own.mean() - g.p0.mean() if len(g) else np.nan
            pc = c.own.mean() - c.p0.mean() if len(c) else np.nan
            return pg, (g.own.mean() - c.own.mean()) if len(g) and len(c) else np.nan
        bs = []
        groups = {k: v for k, v in d.groupby(units)}
        for _ in range(n_boot):
            pick = r.choice(u, len(u))
            bs.append(stat(pd.concat([groups[x] for x in pick])))
        bs = np.array(bs)
        g = d[d.arm == "graph"]; c = d[d.arm == "random10"]; fl = d[d.arm == "graph_stage_filtered"]
        pt = stat(d)
        out[scheme] = dict(n_calls_graph=int(len(g)), n_calls_random=int(len(c)), n_calls_filtered=int(len(fl)),
                           precision_graph=float(g.own.mean()) if len(g) else None, callweighted_base_graph=float(g.p0.mean()) if len(g) else None,
                           precision_random=float(c.own.mean()) if len(c) else None, callweighted_base_random=float(c.p0.mean()) if len(c) else None,
                           precision_filtered=float(fl.own.mean()) if len(fl) else None,
                           share_filtered_too_few=float(D[(D.scheme == scheme) & (D.arm == "graph_stage_filtered")].too_few.mean()) if len(D[(D.scheme == scheme) & (D.arm == "graph_stage_filtered")]) else None,
                           graph_minus_base=[pt[0], float(np.nanpercentile(bs[:, 0], 2.5)), float(np.nanpercentile(bs[:, 0], 97.5))],
                           graph_minus_random=[pt[1], float(np.nanpercentile(bs[:, 1], 2.5)), float(np.nanpercentile(bs[:, 1], 97.5))],
                           calls_per_summary_graph=float(len(g) / max(1, D[(D.scheme == scheme)].patient.nunique())))
        enough_g, enough_c = len(g) >= 30, len(c) >= 30
        out[scheme]["rule"] = ("pass" if enough_g and pt[0] is not None and np.nanpercentile(bs[:, 0], 2.5) > 0 and
                               ((enough_c and np.nanpercentile(bs[:, 1], 2.5) > 0) or not enough_c) else
                               "too few graph calls" if not enough_g else "fail")
        out[scheme]["random_control_below_30_calls_fallback"] = not enough_c
    return D, out


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main():
    out, cache, rel = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    smoke = "--smoke" in sys.argv
    out.mkdir(parents=True, exist_ok=True)
    seeds, n_folds, n_boot, n_sub, rseeds = ((0,), 5, 50, 1, (0,)) if smoke else ((0, 1, 2, 3, 4), 5, 1000, 5, (0, 1, 2, 3, 4))
    rng = np.random.default_rng(27)
    ids, sites, arms, clin, gene = R1.load()
    arr, mask = arms[ARM]
    F, grp, t, e = labels(ids, clin, gene)
    names = list(F.columns); Y = F.to_numpy(float)
    Y0, K = np.nan_to_num(Y), np.isfinite(Y).astype(float)
    C = pickle.load(open(cache, "rb"))
    summ = dict(n_patients=len(ids), features={g: int((grp == g).sum()) for g in sorted(set(grp))}, code_sha256=sha(__file__), smoke=smoke)
    print(json.dumps(summ["features"]), flush=True)

    # A1
    A1rows, A1bins, A1res = [], [], {}
    for scheme in ("site", "random"):
        r, b, res = a1(C, Y0, K, grp, sites, ids, scheme, seeds, n_folds, n_boot if not smoke else 20, rng)
        A1rows.append(r); A1bins.append(b); A1res[scheme] = res
        print(f"A1 {scheme}:", json.dumps(res, default=float), flush=True)
    safe_io.write_csv(pd.concat(A1rows), out / "A1_lift_by_set.csv", index=False); safe_io.write_csv(pd.concat(A1bins), out / "A1_lift_by_cosine_bin.csv", index=False)
    rc, (emb, pid, E, rows) = released_check(rel, Y0, K, grp, ids)
    A1res["released_in_sample"] = rc
    p = A1res["site"]
    A1res["A1a_pass"] = bool(p["lo"] > 0 and np.sign(rc["edges"] - rc["nonedges"]) == np.sign(p["edges_minus_nonedges"]))
    A1res["A1b_pass"] = bool(A1res["site"]["spearman_bins"][1] > 0)
    edge_cards(rel, emb, pid, E, F, out, np.random.default_rng(5))
    summ["A1"] = A1res
    safe_io.dump_json(summ, out / "run27_partA_summary.json", indent=1, default=float)

    # M1
    M1, M1x = m1(C, Y, names, grp, sites, ids, t, e, seeds, n_folds, n_boot if not smoke else 20)
    safe_io.write_csv(M1, out / "M1_trait_agreement.csv", index=False); summ["M1"] = M1x
    print(M1[M1.scheme == "site"].round(3).to_string(index=False), flush=True)
    safe_io.dump_json(summ, out / "run27_partA_summary.json", indent=1, default=float)

    # A5
    stage_col = names.index("dclin: stage III-IV")
    D5, A5 = a5(C, Y, names, grp, sites, seeds, n_folds, n_boot if not smoke else 20, rng, stage_col)
    safe_io.write_csv(D5, out / "A5_calls.csv", index=False); summ["A5"] = A5
    print("A5:", json.dumps(A5, default=float), flush=True)
    safe_io.dump_json(summ, out / "run27_partA_summary.json", indent=1, default=float)

    # M4 + A4
    rule_cols = np.where(np.isin(grp, RULE_GROUPS))[0]
    M4, r, observed = m4_a4(C, Y, grp, rule_cols, sites, mask, ids, seeds, n_folds, n_boot)
    safe_io.write_csv(M4, out / "M4_masking.csv", index=False)
    T = M4[M4.scheme == "site"].groupby("kept")[["overlap", "overlap_shared"]].mean().reset_index()
    safe_io.write_csv(T, out / "M4_reliability_by_set.csv", index=False)
    summ["M4"] = dict(r=r, observed_patterns=["+".join(o) for o in observed], no_rna_patients=[ids[i] for i in range(len(ids)) if not mask["gene"][i] and any(mask[m][i] for m in R1.SPOKES)])
    print(T.round(3).to_string(index=False), flush=True)
    EW = edge_weight_checks(C, Y0, K, grp, r, ids, mask, seeds, n_folds)
    safe_io.write_csv(EW, out / "A4_lift_by_weight_tertile.csv", index=False)
    summ["A4_weight_tertiles"] = EW.groupby("tertile").lift.mean().to_dict()
    cmp_ = a4_compare(C, Y, grp, sites, seeds, n_folds, n_boot if not smoke else 20)
    sh23 = M4[(M4.scheme == "site") & M4.k.isin([2, 3])]
    dd = sh23.overlap_shared - sh23.overlap
    rb = np.random.default_rng(3); hs = sh23.hospital.unique(); gidx = {h: np.where(sh23.hospital.to_numpy() == h)[0] for h in hs}
    bd = [dd.to_numpy()[np.concatenate([gidx[h] for h in rb.choice(hs, len(hs))])].mean() for _ in range(n_boot if not smoke else 20)]
    cmp_["overlap_2to3_diff"] = [float(dd.mean()), float(np.percentile(bd, 2.5)), float(np.percentile(bd, 97.5))]
    cmp_["adopt_shared_modality"] = bool(cmp_["diff"] >= 0.01 and cmp_["lo"] > -0.005 and cmp_["overlap_2to3_diff"][1] > -0.02)
    summ["A4_shared_modality"] = cmp_
    print("A4:", json.dumps(cmp_, default=float), flush=True)
    safe_io.dump_json(summ, out / "run27_partA_summary.json", indent=1, default=float)

    # M3 (retrains the space on subsamples; last)
    summ["M3"] = m3(arr, mask, Y, rule_cols, n_sub, rseeds, np.random.default_rng(31))
    print("M3:", json.dumps(summ["M3"]), flush=True)
    safe_io.dump_json(summ, out / "run27_partA_summary.json", indent=1, default=float)
    print("RUN 27 PART A COMPLETE" + (" (SMOKE)" if smoke else ""), flush=True)


if __name__ == "__main__":
    main()
