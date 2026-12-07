"""Shared helpers for notebooks 17b and 18: patient graphs built in the shared space of one fold's held-out pool.

A record `rec` is what notebook 17 caches for one fold: rec["ite"][m] (patient positions of the held-out patients that have modality m),
rec["Zte"][m] (their embeddings in the shared stage-1 space), rec["Xte"][m] (their PCA features, the unaligned reference), and, for the
random-split fold of seed 0, rec["itr"][m] / rec["Ztr"][m] (the training patients, used by the hospital probe). `get_rec(scheme, fold)`
returns the record of a configuration.

A graph variant is a function rec -> (pool, unit vectors) or None. The first circle of a patient is its k nearest other patients in the pool;
the second circle is the neighbors of those neighbors. Everything is scored inside held-out pools (embeddings of different folds live in
different spaces and cannot be pooled into one graph).
"""
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

import alignment_utils as A
import neighbor_utils as NU

N_SPLITS = 5
SCHEMES = ("random", "site")


# ----------------------------------------------------------------------------- vectors and graphs
def unit(X):
    return X / np.clip(np.linalg.norm(X, axis=1, keepdims=True), 1e-8, None)


def knn_graph(V, k):
    S = V @ V.T
    np.fill_diagonal(S, -np.inf)
    k = min(k, len(V) - 1)
    return np.argsort(-S, axis=1)[:, :k]


def second_circle(nb):
    out = []
    for i in range(len(nb)):
        first = set(nb[i])
        two = set()
        for j in nb[i]:
            two.update(nb[j])
        two -= first
        two.discard(i)
        out.append(np.array(sorted(two), dtype=int))
    return out


def modality_vectors(rec):
    return {m: (rec["ite"][m], unit(rec["Zte"][m])) for m in rec["ite"]}


def single_vectors(rec, m):
    mv = modality_vectors(rec)
    return mv.get(m)


def combo_vectors(rec, mods, min_pool=20):
    """Mean of the unit vectors of the listed modalities, for the held-out patients that have ALL of them (complete case)."""
    mv = modality_vectors(rec)
    if any(m not in mv for m in mods):
        return None
    common = mv[mods[0]][0]
    for m in mods[1:]:
        common = np.intersect1d(common, mv[m][0])
    if len(common) < min_pool:
        return None
    acc = 0
    for m in mods:
        ite, Z = mv[m]
        pos = {p: i for i, p in enumerate(ite)}
        acc = acc + Z[[pos[p] for p in common]]
    return common, unit(acc)


def available_mean(rec, mods=None, min_pool=20):
    """Mean of the unit vectors over whatever modalities each patient has (optionally restricted to `mods`)."""
    mv = modality_vectors(rec)
    acc = {}
    for m, (ite, Z) in mv.items():
        if mods is not None and m not in mods:
            continue
        for p, z in zip(ite, Z):
            acc.setdefault(p, []).append(z)
    if len(acc) < min_pool:
        return None
    pool = np.array(sorted(acc))
    return pool, unit(np.stack([np.mean(acc[p], axis=0) for p in pool]))


def raw_vectors(rec, m):
    if m not in rec["Xte"]:
        return None
    return rec["ite"][m], unit(rec["Xte"][m])


def random_vectors(rec, seed=0):
    base = available_mean(rec)
    pool = base[0]
    return pool, unit(np.random.default_rng(seed).normal(size=(len(pool), 64)))


# ----------------------------------------------------------------------------- D1, D2, D4 on a graph variant
def d1_stats(recs, vec_fn, sites, k):
    """Weighted over folds: same-hospital share of the first and second circle, and what chance gives for the same pools."""
    n_tot = s1 = s2 = ch = 0.0
    for rec in recs:
        v = vec_fn(rec)
        if v is None or len(v[0]) < 20:
            continue
        pool, V = v
        nb = knn_graph(V, k)
        nb2 = second_circle(nb)
        st = sites[pool]
        n = len(pool)
        same1 = np.mean([np.mean(st[nb[i]] == st[i]) for i in range(n)])
        same2 = np.nanmean([np.mean(st[c] == st[i]) if len(c) else np.nan for i, c in enumerate(nb2)])
        chance = np.mean([(np.sum(st == st[i]) - 1) / (n - 1) for i in range(n)])
        n_tot += n; s1 += n * same1; s2 += n * same2; ch += n * chance
    if n_tot == 0:
        return dict(n=0, same1=np.nan, same2=np.nan, chance=np.nan, ratio1=np.nan, ratio2=np.nan)
    return dict(n=n_tot / len(recs), same1=s1 / n_tot, same2=s2 / n_tot, chance=ch / n_tot, ratio1=(s1 / n_tot) / (ch / n_tot), ratio2=(s2 / n_tot) / (ch / n_tot))


def auc_arrays(recs, vec_fn, Y, k):
    """Pooled over folds: AUC of the neighbors' mean feature value against the query's own value, first and second circle; arrays over features."""
    S1, S2, YQ = [], [], []
    for rec in recs:
        v = vec_fn(rec)
        if v is None or len(v[0]) < 20:
            continue
        pool, V = v
        nb = knn_graph(V, k)
        nb2 = second_circle(nb)
        Yp = Y[pool]
        with np.errstate(all="ignore"):
            S1.append(np.nanmean(Yp[nb], axis=1))
            S2.append(np.vstack([np.nanmean(Yp[c], axis=0) if len(c) else np.full(Yp.shape[1], np.nan) for c in nb2]))
        YQ.append(Yp)
    if not S1:
        nf = Y.shape[1]
        return np.full(nf, np.nan), np.full(nf, np.nan)
    S1, S2, YQ = np.vstack(S1), np.vstack(S2), np.vstack(YQ)
    a1 = np.array([NU._auc(S1[:, j], YQ[:, j]) for j in range(Y.shape[1])])
    a2 = np.array([NU._auc(S2[:, j], YQ[:, j]) for j in range(Y.shape[1])])
    return a1, a2


def variant_summary(get_rec, vec_fn, sites, Y, groups, bar=(0.60, 0.58), k=5, n_splits=N_SPLITS):
    """One row for a graph variant: pool size, D1 ratios (held-out hospitals, random), D2 recovered features by the 07b bar (first and
    second circle) and mean AUC by feature group on held-out hospitals."""
    out = {}
    aucs = {}
    for scheme in SCHEMES:
        recs = [get_rec(scheme, f) for f in range(n_splits)]
        d1 = d1_stats(recs, vec_fn, sites, k)
        out[f"n_{scheme}"] = d1["n"]
        out[f"d1_{scheme}"] = d1["ratio1"]
        out[f"d1_second_{scheme}"] = d1["ratio2"]
        aucs[scheme] = auc_arrays(recs, vec_fn, Y, k)
    rec_first = np.nansum((aucs["random"][0] >= bar[0]) & (aucs["site"][0] >= bar[1]))
    rec_second = np.nansum((aucs["random"][1] >= bar[0]) & (aucs["site"][1] >= bar[1]))
    out["d2_recovered_first"], out["d2_recovered_second"] = int(rec_first), int(rec_second)
    for g in sorted(set(groups)):
        idx = np.where(groups == g)[0]
        out[f"auc_{g}"] = float(np.nanmean(aucs["site"][0][idx])) if len(idx) else np.nan
    return out


def stability(get_rec_a, get_rec_b, vec_fn, k, n_splits=N_SPLITS):
    """Mean overlap of the k nearest neighbors between two training seeds (same folds)."""
    res = {}
    for scheme in SCHEMES:
        num = den = 0.0
        for f in range(n_splits):
            va, vb = vec_fn(get_rec_a(scheme, f)), vec_fn(get_rec_b(scheme, f))
            if va is None or vb is None or len(va[0]) < 20:
                continue
            n0, n1 = knn_graph(va[1], k), knn_graph(vb[1], k)
            n = len(va[0])
            num += n * np.mean([len(set(n0[i]) & set(n1[i])) / n0.shape[1] for i in range(n)])
            den += n
        res[scheme] = num / den if den else np.nan
    return res


# ----------------------------------------------------------------------------- cross-modal cohorts (a patient with one modality uses another modality's pool)
def cross_modal_summary(get_rec, q, c, sites, Y, groups, bar=(0.60, 0.58), k=5, n_splits=N_SPLITS, exclude_same_site=False):
    """Queries: held-out patients that have modality q; pool: the other held-out patients that have modality c (embeddings in the shared
    space). First circle only."""
    out, aucs = {}, {}
    for scheme in SCHEMES:
        S1, YQ = [], []
        n_tot = s1 = ch = 0.0
        for f in range(n_splits):
            rec = get_rec(scheme, f)
            if q not in rec["ite"] or c not in rec["ite"]:
                continue
            iq, ic = rec["ite"][q], rec["ite"][c]
            Zq, Zc = unit(rec["Zte"][q]), unit(rec["Zte"][c])
            S = Zq @ Zc.T
            S = np.where(iq[:, None] == ic[None, :], -np.inf, S)
            if exclude_same_site:                                   # candidates from the query's own hospital are not allowed as neighbors
                S = np.where(sites[iq][:, None] == sites[ic][None, :], -np.inf, S)
            kk = min(k, len(ic) - 1)
            nb = np.argsort(-S, axis=1)[:, :kk]
            valid = np.isfinite(np.take_along_axis(S, nb, axis=1))
            stq, stc = sites[iq], sites[ic]
            for i in range(len(iq)):
                n_tot += 1
                s1 += np.mean(stc[nb[i]] == stq[i])
                cand = (ic != iq[i])
                ch += np.mean(stc[cand] == stq[i])
            with np.errstate(all="ignore"):
                S1.append(np.nanmean(np.where(valid[:, :, None], Y[ic][nb], np.nan), axis=1))
            YQ.append(Y[iq])
        out[f"d1_{scheme}"] = (s1 / n_tot) / (ch / n_tot) if n_tot else np.nan
        out[f"n_{scheme}"] = n_tot / n_splits
        if S1:
            S1, YQ = np.vstack(S1), np.vstack(YQ)
            aucs[scheme] = np.array([NU._auc(S1[:, j], YQ[:, j]) for j in range(Y.shape[1])])
        else:
            aucs[scheme] = np.full(Y.shape[1], np.nan)
    out["d2_recovered_first"] = int(np.nansum((aucs["random"] >= bar[0]) & (aucs["site"] >= bar[1])))
    for g in sorted(set(groups)):
        idx = np.where(groups == g)[0]
        out[f"auc_{g}"] = float(np.nanmean(aucs["site"][idx])) if len(idx) else np.nan
    return out


# ----------------------------------------------------------------------------- neighbors from OTHER hospitals only (is the recovered biology hospital-driven?)
def knn_other_site(V, st, k):
    """k nearest neighbors among the pool's patients from OTHER hospitals only (self and same-hospital patients are not candidates).
    Returns (neighbor index matrix, validity mask: False where fewer than k candidates exist)."""
    S = V @ V.T
    S = np.where(st[:, None] == st[None, :], -np.inf, S)
    kk = min(k, V.shape[0] - 1)
    order = np.argsort(-S, axis=1)[:, :kk]
    valid = np.isfinite(np.take_along_axis(S, order, axis=1))
    return order, valid


def auc_arrays_excl(recs, vec_fn, Y, k, sites):
    S1, YQ = [], []
    for rec in recs:
        v = vec_fn(rec)
        if v is None or len(v[0]) < 20:
            continue
        pool, V = v
        order, valid = knn_other_site(V, sites[pool], k)
        Yp = Y[pool]
        nb_y = np.where(valid[:, :, None], Yp[order], np.nan)
        with np.errstate(all="ignore"):
            S1.append(np.nanmean(nb_y, axis=1))
        YQ.append(Yp)
    if not S1:
        return np.full(Y.shape[1], np.nan)
    S1, YQ = np.vstack(S1), np.vstack(YQ)
    return np.array([NU._auc(S1[:, j], YQ[:, j]) for j in range(Y.shape[1])])


def variant_summary_excl(get_rec, vec_fn, sites, Y, groups, bar=(0.60, 0.58), k=5, n_splits=N_SPLITS):
    """Features recovered (07b bar) and mean AUC by feature group when a patient's neighbors may NOT come from its own hospital."""
    aucs = {scheme: auc_arrays_excl([get_rec(scheme, f) for f in range(n_splits)], vec_fn, Y, k, sites) for scheme in SCHEMES}
    out = {"d2_recovered_excl": int(np.nansum((aucs["random"] >= bar[0]) & (aucs["site"] >= bar[1])))}
    for g in sorted(set(groups)):
        idx = np.where(groups == g)[0]
        out[f"auc_excl_{g}"] = float(np.nanmean(aucs["site"][idx])) if len(idx) else np.nan
    return out


# ----------------------------------------------------------------------------- retrieval with a fused query
def loo_retrieval(get_rec, target, query_mods, scheme, n_splits=N_SPLITS, min_pool=20):
    """Query: the mean of the unit vectors of `query_mods` that a patient has (each patient needs at least one); candidates: the target
    modality's vectors of the same held-out pool. Top-5 hit rate of the patient's own target vector, both directions, and its lift over chance."""
    num = den = chance = 0.0
    for f in range(n_splits):
        rec = get_rec(scheme, f)
        mv = modality_vectors(rec)
        if target not in mv:
            continue
        it, Zt = mv[target]
        acc = {}
        for m in query_mods:
            if m in mv and m != target:
                for p, z in zip(*mv[m]):
                    acc.setdefault(p, []).append(z)
        keep = [i for i, p in enumerate(it) if p in acc]
        if len(keep) < min_pool:
            continue
        Q = unit(np.stack([np.mean(acc[it[i]], axis=0) for i in keep]))
        T = Zt[keep]
        r = A.retrieval_metrics(Q @ T.T)
        n = len(keep)
        num += n * r["top5"]; den += n; chance += n * r["chance_top5"]
    if den == 0:
        return dict(top5=np.nan, chance=np.nan, lift=np.nan, n=0)
    return dict(top5=num / den, chance=chance / den, lift=(num / den) / (chance / den), n=den / n_splits)


def pair_lift(get_rec, a, b, scheme, n_splits=N_SPLITS):
    return loo_retrieval(get_rec, b, [a], scheme, n_splits)


# ----------------------------------------------------------------------------- D5: hospital predicted from the embedding
def probe_accuracy(get_rec, sites, seed_scheme="random", n_splits=N_SPLITS):
    """Logistic regression trained on the training patients' embeddings (rec['Ztr']) predicts the hospital of the held-out patients.
    Returns name -> (accuracy, accuracy of always guessing the most common training hospital)."""
    accs = {}
    for f in range(n_splits):
        rec = get_rec(seed_scheme, f)
        if "Ztr" not in rec:
            continue
        acc_tr = {}
        for m, itr in rec["itr"].items():
            for p, z in zip(itr, unit(rec["Ztr"][m])):
                acc_tr.setdefault(p, []).append(z)
        ptr = np.array(sorted(acc_tr))
        Mtr = unit(np.stack([np.mean(acc_tr[p], axis=0) for p in ptr]))
        te_mean = available_mean(rec)
        sets = {"mean": (ptr, Mtr, *te_mean)}
        for m in ("gene", "slide"):
            if m in rec["itr"]:
                sets[m] = (rec["itr"][m], unit(rec["Ztr"][m]), rec["ite"][m], unit(rec["Zte"][m]))
        for name, (itr, Ztr_, ite, Zte_) in sets.items():
            if len(np.unique(sites[itr])) < 2:
                continue
            clf = LogisticRegression(max_iter=300, C=1.0).fit(Ztr_, sites[itr])
            pred = clf.predict(Zte_)
            vals, cnt = np.unique(sites[itr], return_counts=True)
            base = np.mean(sites[ite] == vals[np.argmax(cnt)])
            a = accs.setdefault(name, [0, 0.0, 0.0])
            a[0] += len(ite); a[1] += np.sum(pred == sites[ite]); a[2] += base * len(ite)
    return {name: (hit / n, base / n) for name, (n, hit, base) in accs.items()}


# ----------------------------------------------------------------------------- one-line summary of a whole configuration (notebook 18)
def config_summary(get_rec, sites, Y, groups, bar=(0.60, 0.58), k=5, n_splits=N_SPLITS):
    out = {}
    for name, fn in (("mean", available_mean), ("slide", lambda r: single_vectors(r, "slide")), ("gene", lambda r: single_vectors(r, "gene"))):
        for scheme in SCHEMES:
            d = d1_stats([get_rec(scheme, f) for f in range(n_splits)], fn, sites, k)
            out[f"d1_{name}_{scheme}"] = d["ratio1"]
    s = variant_summary(get_rec, available_mean, sites, Y, groups, bar, k, n_splits)
    out["d2_recovered_mean_graph"] = s["d2_recovered_first"]
    for g in sorted(set(groups)):
        out[f"auc_{g}_mean_graph"] = s[f"auc_{g}"]
    pr = probe_accuracy(get_rec, sites, n_splits=n_splits)
    for name, (acc, base) in pr.items():
        out[f"d5_{name}"] = acc
        out[f"d5_guess_{name}"] = base
    for a, b in (("gene", "slide"), ("gene", "meth"), ("gene", "mirna")):
        for scheme in SCHEMES:
            out[f"lift_{a}_{b}_{scheme}"] = pair_lift(get_rec, a, b, scheme, n_splits)["lift"]
    return out


# ----------------------------------------------------------------------------- missing modalities at inference (no retraining)
def all_subsets(mods):
    """Every non-empty subset of `mods`, as tuples in the order of `mods`."""
    out = []
    for mask_ in range(1, 2 ** len(mods)):
        out.append(tuple(m for i, m in enumerate(mods) if mask_ >> i & 1))
    return out


def query_vector(Qm, subset, option, weights=None, priority=None):
    """The vector of a query patient that keeps only `subset` of its modalities. Qm: modality -> (n_queries, d) unit vectors.
    option 'mean': equal-weight mean of the retained unit vectors (the notebook 17 mean vector); 'weighted': mean weighted by `weights`
    (fixed in advance); 'priority': the single retained modality that comes first in `priority` (fixed in advance)."""
    if option == "mean":
        acc = sum(Qm[m] for m in subset)
    elif option == "weighted":
        acc = sum(weights[m] * Qm[m] for m in subset)
    elif option == "priority":
        first = [m for m in priority if m in subset][0]
        acc = Qm[first]
    else:
        raise ValueError(option)
    return unit(acc)


def missing_modality_table(get_rec, sites, Y, feat_names, key_features, mods_all, options=("mean",), weights=None, priority=None, k=5,
                           bar=(0.60, 0.58), n_splits=N_SPLITS, subsets=None):
    """A new patient with only some of its modalities against the other held-out patients, without retraining.
    Queries: the held-out patients that have ALL of `mods_all` (so that every subset is compared on the same patients). Pool: every held-out
    patient with the vector of notebook 17 (the mean over the modalities it has). For a subset S of the query's modalities its vector is
    rebuilt from S only (see query_vector) and its first circle (k nearest other pool patients) is read. One row per (option, subset):
      signal: AUC of the neighbors' mean feature value against the query's own value on held-out hospitals (mean over all features,
      mean over `key_features`, and the number of features recovered by the 07b bar over random and held-out-hospital splits);
      overlap: share of the k neighbors that are also neighbors of the full-vector query; cosine: of the subset vector with the full one;
      d1: same-hospital share of the neighbors against chance."""
    subsets = subsets or all_subsets(list(mods_all))
    nf = Y.shape[1]
    key_idx = [i for i, f in enumerate(feat_names) if f in key_features]
    conds = [(o, s) for o in options for s in subsets if not (o == "priority" and len(s) == 1)]
    acc = {c: {sch: dict(S1=[], YQ=[], ov=[], cos=[], same=[], chance=[]) for sch in SCHEMES} for c in conds}
    for sch in SCHEMES:
        for f in range(n_splits):
            rec = get_rec(sch, f)
            base = available_mean(rec)
            if base is None:
                continue
            pool, V = base
            mv = modality_vectors(rec)
            pos = {p: i for i, p in enumerate(pool)}
            have = None
            for m in mods_all:
                if m not in mv:
                    have = set()
                    break
                have = set(mv[m][0]) if have is None else have & set(mv[m][0])
            queries = sorted(have)
            if len(queries) < 5:
                continue
            Qm = {}
            for m in mods_all:
                ite, Z = mv[m]
                row = {p: i for i, p in enumerate(ite)}
                Qm[m] = unit(Z[[row[p] for p in queries]])
            qpos = np.array([pos[p] for p in queries])
            Yp = Y[pool]
            st = sites[pool]
            full = unit(sum(Qm[m] for m in mods_all))

            def first_circle(Q):
                Sim = Q @ V.T
                Sim[np.arange(len(qpos)), qpos] = -np.inf
                return np.argsort(-Sim, axis=1)[:, :min(k, len(pool) - 1)]

            nb_full = first_circle(full)
            for c in conds:
                o, s = c
                Q = query_vector(Qm, s, o, weights, priority)
                nb = first_circle(Q)
                d = acc[c][sch]
                with np.errstate(all="ignore"):
                    d["S1"].append(np.nanmean(Yp[nb], axis=1))
                d["YQ"].append(Yp[qpos])
                d["ov"].append(np.array([len(set(nb[i]) & set(nb_full[i])) / nb.shape[1] for i in range(len(qpos))]))
                d["cos"].append(np.sum(Q * full, axis=1))
                d["same"].append(np.array([np.mean(st[nb[i]] == st[qpos[i]]) for i in range(len(qpos))]))
                d["chance"].append(np.array([(np.sum(st == st[qpos[i]]) - 1) / (len(pool) - 1) for i in range(len(qpos))]))
    rows = []
    for c in conds:
        o, s = c
        aucs = {}
        for sch in SCHEMES:
            d = acc[c][sch]
            if not d["S1"]:
                aucs[sch] = np.full(nf, np.nan)
                continue
            S1, YQ = np.vstack(d["S1"]), np.vstack(d["YQ"])
            aucs[sch] = np.array([NU._auc(S1[:, j], YQ[:, j]) for j in range(nf)])
        ds = acc[c]["site"]
        row = dict(option=o, subset="+".join(s), size=len(s), n_queries=int(sum(len(x) for x in ds["ov"])),
                   auc_all=float(np.nanmean(aucs["site"])), auc_key=float(np.nanmean(aucs["site"][key_idx])) if key_idx else np.nan,
                   recovered=int(np.nansum((aucs["random"] >= bar[0]) & (aucs["site"] >= bar[1]))),
                   overlap=float(np.mean(np.concatenate(ds["ov"]))), cosine=float(np.mean(np.concatenate(ds["cos"]))),
                   d1=float(np.mean(np.concatenate(ds["same"])) / np.mean(np.concatenate(ds["chance"]))))
        for i in key_idx:
            row[f"auc: {feat_names[i]}"] = float(aucs["site"][i])
        rows.append(row)
    return pd.DataFrame(rows)
