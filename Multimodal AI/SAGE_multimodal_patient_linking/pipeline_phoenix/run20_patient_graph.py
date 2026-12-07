"""Run 20: build and validate the static patient graph (TCGA-BLCA, frozen-slide gene-hub shared space).
Plan and rules: run20_patient_graph_plan.md (fixed before running, three judges).

Validation uses run 1's cached cross-validated embeddings (frozen arm): in every held-out pool the RELEASED edge rule is rebuilt
(global cosine threshold for average degree 10 + a forced nearest neighbour for isolated patients) and scored on the 35 explicit
features. The released graph is fitted on all patients (no labels or outcomes), 5 training seeds averaged.

usage: python run20_patient_graph.py <out dir> <run1 embeddings.pkl> [--smoke]
"""
import hashlib
import json
import os
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, skew

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import joint_space_utils as J
import run1_frozen_shared as R1
import safe_io
import survival_crosscohort as SV
import tcga_preproc_check as TP

VERSION = "pg_blca_v1_20261127"
DEG, K_BRIDGE, ARM = 10, 5, "slide_frozen"
BAR = (0.60, 0.58)
rng0 = np.random.default_rng(0)


# ----------------------------------------------------------------------------- vectors and the edge rule
def unit(X):
    return X / np.clip(np.linalg.norm(X, axis=1, keepdims=True), 1e-8, None)


def pool_vectors(rec, key="Zte"):
    """Held-out pool: positions, unit mean-of-present-modalities vectors (aligned), modality count."""
    pool = np.array(sorted(set().union(*[set(v) for v in rec["ite"].values()])))
    where = {p: i for i, p in enumerate(pool)}
    V, cnt = np.zeros((len(pool), rec[key][next(iter(rec[key]))].shape[1])), np.zeros(len(pool))
    for m, ite in rec["ite"].items():
        rows = [where[p] for p in ite]
        V[rows] += unit(rec[key][m]); cnt[rows] += 1
    return pool, unit(V / cnt[:, None]), cnt


def raw_similarity(rec, pool):
    """Raw-feature graph: per-modality cosine of the unit PCA vectors, averaged over the modalities both patients have
    (= cosine of concatenated unit vectors when nothing is missing). PCA spaces of different modalities are not comparable,
    so their vectors are not averaged."""
    where = {p: i for i, p in enumerate(pool)}
    n = len(pool); S, C = np.zeros((n, n)), np.zeros((n, n))
    for m, ite in rec["ite"].items():
        rows = np.array([where[p] for p in ite]); X = unit(rec["Xte"][m])
        S[np.ix_(rows, rows)] += X @ X.T; C[np.ix_(rows, rows)] += 1
    with np.errstate(invalid="ignore"):
        S = S / C
    S[C == 0] = -1.0
    return S


def edge_rule(S, deg=DEG):
    """Global threshold giving average degree `deg`, plus a forced nearest neighbour for isolated patients.
    Returns neighbour lists, forced-edge flags (per list entry), the threshold."""
    S = S.copy(); n = len(S); np.fill_diagonal(S, -np.inf)
    iu = np.triu_indices(n, 1)
    n_edges = min(int(round(deg * n / 2)), len(iu[0]))
    t = np.sort(S[iu])[::-1][n_edges - 1]
    A = S >= t
    forced = np.zeros_like(A)
    for i in np.where(A.sum(1) == 0)[0]:
        j = int(np.argmax(S[i])); forced[i, j] = forced[j, i] = True
    A = A | forced
    nb = [np.where(A[i])[0] for i in range(n)]
    fl = [forced[i, nb[i]] for i in range(n)]
    return nb, fl, float(t)


def knn(S, k):
    S = S.copy(); np.fill_diagonal(S, -np.inf)
    return [row for row in np.argsort(-S, axis=1)[:, :k]]


def neighbour_means(Yp, nb, fl=None, drop_forced=False):
    out = np.full(Yp.shape, np.nan)
    for i, js in enumerate(nb):
        if drop_forced and fl is not None:
            js = js[~fl[i]]
        if len(js):
            with np.errstate(all="ignore"):
                out[i] = np.nanmean(Yp[js], axis=0)
    return out


def auc(s, y):
    ok = np.isfinite(y) & np.isfinite(s); s, y = s[ok], y[ok]
    n1 = y.sum(); n0 = len(y) - n1
    return (rankdata(s)[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0) if n1 and n0 else np.nan


# ----------------------------------------------------------------------------- scoring held-out pools
def score_variant(C, scheme, seeds, n_folds, Y, sites, sim_fn, arm=ARM, ts=0, sh=False, mode="rule"):
    """Per patient: neighbour means averaged over split seeds (NaN-aware). Also same-hospital share, chance, degree, forced, count."""
    N, F = Y.shape
    acc, cnt = np.zeros((N, F)), np.zeros((N, F))
    hosp = []; info = []
    for s in seeds:
        for f in range(n_folds):
            rec = C[(arm, scheme, s, f, ts, sh)]
            pool, S, mcount = sim_fn(rec)
            if mode.startswith("rule"):
                nb, fl, _ = edge_rule(S)
            else:
                nb, fl = knn(S, K_BRIDGE), None
            M = neighbour_means(Y[pool], nb, fl, drop_forced=(mode == "rule_noforced"))
            ok = np.isfinite(M)
            acc[pool] += np.where(ok, M, 0); cnt[pool] += ok
            st = sites[pool]
            for i, js in enumerate(nb):
                hosp.append((np.mean(st[js] == st[i]), (np.sum(st == st[i]) - 1) / (len(pool) - 1)))
                info.append((mcount[i], len(js), 0 if fl is None else int(fl[i].sum())))
    with np.errstate(invalid="ignore"):
        P = acc / cnt
    return P, np.array(hosp), np.array(info)


def sims_aligned(key="Zte"):
    def fn(rec):
        pool, V, c = pool_vectors(rec, key)
        return pool, V @ V.T, c
    return fn


def sims_raw(rec):
    pool, _, c = pool_vectors(rec)
    return pool, raw_similarity(rec, pool), c


def sims_random(seed):
    r = np.random.default_rng(seed)
    def fn(rec):
        pool, _, c = pool_vectors(rec)
        V = unit(r.standard_normal((len(pool), 64)))
        return pool, V @ V.T, c
    return fn


def feature_aucs(P, Y, idx=None):
    idx = np.arange(len(Y)) if idx is None else idx
    return np.array([auc(P[idx, j], Y[idx, j]) for j in range(Y.shape[1])])


def boot_mean_auc(Ps, Y, units, n=1000, seed=0):
    """Ps: list of per-patient score matrices (same patients). Resample `units` (patient or hospital labels) with replacement.
    Returns array (n, len(Ps)) of mean feature AUC."""
    r = np.random.default_rng(seed)
    have = np.isfinite(Ps[0]).any(1)
    u = np.unique(units[have]); members = {x: np.where((units == x) & have)[0] for x in u}
    out = []
    for _ in range(n):
        idx = np.concatenate([members[x] for x in r.choice(u, len(u), replace=True)])
        out.append([np.nanmean(feature_aucs(P, Y, idx)) for P in Ps])
    return np.array(out)


# ----------------------------------------------------------------------------- release
def released_vectors(arr, mask, idx, seeds):
    R = J.prep_fold(arr, mask, R1.TOP_VAR, idx, idx, J.CFG["n_pca"])
    V = np.zeros((len(arr["gene"]), J.CFG["dim"])); per_seed = []
    for sd in seeds:
        Z = J.embed_all(J.train_star(R, R1.HUB, R1.SPOKES, J.CFG, seed=sd), R, "te")
        out, c = np.zeros_like(V), np.zeros(len(V))
        for m, z in Z.items():
            out[R[m]["ite"]] += unit(z); c[R[m]["ite"]] += 1
        Vs = np.zeros_like(V); has = c > 0
        Vs[has] = unit(out[has] / c[has, None])
        per_seed.append(Vs); V += Vs
    has = np.zeros(len(V), bool)
    for m in Z:
        has[R[m]["ite"]] = True
    V[has] = unit(V[has])
    return V, has, per_seed


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    out, cache = Path(sys.argv[1]), Path(sys.argv[2])
    smoke = "--smoke" in sys.argv
    out.mkdir(parents=True, exist_ok=True)
    seeds, n_folds, n_boot, n_null = ((0,), 5, 100, 10) if smoke else ((0, 1, 2, 3, 4), 5, 1000, 100)
    ids, sites, arms, clin, gene = R1.load()
    arr, mask = arms[ARM]
    F = R1.features(ids, clin, gene); Y = F.to_numpy(float); names = list(F.columns)
    C = pickle.load(open(cache, "rb"))
    print(f"{len(ids)} patients, {len(names)} features; cache {len(C)} records", flush=True)

    # ---- validation
    res, P = {}, {}
    variants = {"aligned": (sims_aligned(), dict()), "shuffled": (sims_aligned(), dict(sh=True)), "raw": (sims_raw, dict())}
    for scheme in ("random", "site"):
        for v, (fn, kw) in variants.items():
            P[(v, scheme)], H, I = score_variant(C, scheme, seeds, n_folds, Y, sites, fn, **kw)
            res[(v, scheme)] = dict(aucs=feature_aucs(P[(v, scheme)], Y), H=H, I=I)
        P[("aligned_noforced", scheme)], _, _ = score_variant(C, scheme, seeds, n_folds, Y, sites, sims_aligned(), mode="rule_noforced")
        P[("aligned_k5", scheme)], Hk, _ = score_variant(C, scheme, seeds, n_folds, Y, sites, sims_aligned(), mode="knn")
        res[("aligned_k5", scheme)] = dict(aucs=feature_aucs(P[("aligned_k5", scheme)], Y), H=Hk)
        res[("aligned_noforced", scheme)] = dict(aucs=feature_aucs(P[("aligned_noforced", scheme)], Y))
        print(f"  scored {scheme}", flush=True)
    rows = []
    for (v, scheme), r in res.items():
        a = r["aucs"]
        rows.append(dict(variant=v, scheme=scheme, mean_auc=np.nanmean(a), **{f"auc_{g}": np.nanmean(a[[n.split(':')[0] == g for n in names]]) for g in sorted({n.split(':')[0] for n in names})},
                         same_hospital_ratio=(r["H"][:, 0].mean() / r["H"][:, 1].mean()) if "H" in r else np.nan))
    T = pd.DataFrame(rows); safe_io.write_csv(T, out / "validation_summary.csv"); print(T.round(3).to_string(index=False), flush=True)
    FA = pd.DataFrame({f"{v}|{s}": r["aucs"] for (v, s), r in res.items()}, index=names); safe_io.write_csv(FA.reset_index(names="feature"), out / "feature_aucs.csv")
    recovered = lambda v: int(np.nansum((res[(v, "random")]["aucs"] >= BAR[0]) & (res[(v, "site")]["aucs"] >= BAR[1])))
    rec_al = recovered("aligned")

    # random-vector null for the recovered count
    null = []
    for d in range(n_null):
        a = {sc: feature_aucs(score_variant(C, sc, seeds, n_folds, Y, sites, sims_random(1000 + d))[0], Y) for sc in ("random", "site")}
        null.append(int(np.nansum((a["random"] >= BAR[0]) & (a["site"] >= BAR[1]))))
    null95 = float(np.percentile(null, 95))

    # intervals: hospitals resampled for held-out hospitals
    B = boot_mean_auc([P[("aligned", "site")], P[("shuffled", "site")], P[("raw", "site")]], Y, sites, n=n_boot)
    d_sh, d_raw = B[:, 0] - B[:, 1], B[:, 0] - B[:, 2]
    Br = boot_mean_auc([P[("aligned", "random")]], Y, np.array(ids), n=n_boot)
    point = {v: np.nanmean(res[(v, "site")]["aucs"]) for v in ("aligned", "shuffled", "raw")}
    H = res[("aligned", "site")]["H"]; ratio = H[:, 0].mean() / H[:, 1].mean()

    # stability: two training seeds, split seed 0 (top-10 neighbour overlap and edge-rule overlap)
    ov10, ovr = [], []
    for scheme in ("random", "site"):
        for f in range(n_folds):
            a, b = C[(ARM, scheme, 0, f, 0, False)], C[(ARM, scheme, 0, f, 1, False)]
            pa, Va, _ = pool_vectors(a); pb, Vb, _ = pool_vectors(b); assert np.array_equal(pa, pb)
            na, nb_ = knn(Va @ Va.T, 10), knn(Vb @ Vb.T, 10)
            ov10 += [len(set(x) & set(y)) / 10 for x, y in zip(na, nb_)]
            ea, _, _ = edge_rule(Va @ Va.T); eb, _, _ = edge_rule(Vb @ Vb.T)
            ovr += [len(set(x) & set(y)) / max(1, len(set(x) | set(y))) for x, y in zip(ea, eb)]
    rules = dict(
        mean_auc_site_aligned=point["aligned"], mean_auc_site_shuffled=point["shuffled"], mean_auc_site_raw=point["raw"],
        diff_vs_shuffled=point["aligned"] - point["shuffled"], diff_vs_shuffled_lo=float(np.percentile(d_sh, 2.5)), diff_vs_shuffled_hi=float(np.percentile(d_sh, 97.5)),
        mean_auc_random_aligned=float(np.nanmean(res[("aligned", "random")]["aucs"])), mean_auc_random_lo=float(np.percentile(Br[:, 0], 2.5)), mean_auc_random_hi=float(np.percentile(Br[:, 0], 97.5)),
        recovered=rec_al, recovered_shuffled=recovered("shuffled"), recovered_raw=recovered("raw"), recovered_k5=recovered("aligned_k5"),
        recovered_noforced=recovered("aligned_noforced"), null_recovered_95=null95, null_recovered_mean=float(np.mean(null)),
        same_hospital_ratio=float(ratio), same_hospital_ratio_k5=float(res[("aligned_k5", "site")]["H"][:, 0].mean() / res[("aligned_k5", "site")]["H"][:, 1].mean()),
        seed_overlap_top10=float(np.mean(ov10)), seed_jaccard_rule=float(np.mean(ovr)),
        diff_vs_raw=point["aligned"] - point["raw"], diff_vs_raw_lo=float(np.percentile(d_raw, 2.5)), diff_vs_raw_hi=float(np.percentile(d_raw, 97.5)))
    rules["R1_usable"] = bool(rules["diff_vs_shuffled_lo"] > 0 and rec_al >= 8 and rec_al > null95)
    rules["R2_hospital"] = bool(ratio <= 1.5)
    rules["R3_stability"] = bool(rules["seed_overlap_top10"] >= 0.5)
    rules["R4_not_worse_than_raw"] = bool(rules["diff_vs_raw_lo"] > -0.02)
    I = res[("aligned", "site")]["I"]
    byk = pd.DataFrame(I, columns=["modalities", "degree", "forced"]).groupby("modalities").agg(n=("degree", "size"), degree=("degree", "mean"), forced_share=("forced", lambda x: (x > 0).mean()))
    safe_io.write_csv(byk.reset_index(), out / "validation_degree_by_modality_count.csv")
    print("degree by modality count (held-out pools):\n", byk.round(3).to_string(), flush=True)
    print("RULES:", json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in rules.items()}), flush=True)

    # ---- release: fitted on all patients, 5 seeds averaged
    allp = np.arange(len(ids))
    V, has, per_seed = released_vectors(arr, mask, allp, (0,) if smoke else (0, 1, 2, 3, 4))
    keep = np.where(has)[0]; Vk = V[keep]
    nb, fl, thr = edge_rule(Vk @ Vk.T)
    S = Vk @ Vk.T; np.fill_diagonal(S, -np.inf); order = np.argsort(-S, axis=1); rank = np.empty_like(order)
    for i in range(len(order)):
        rank[i, order[i]] = np.arange(1, len(order) + 1)
    E = []
    for i, js in enumerate(nb):
        for j, f in zip(js, fl[i]):
            if i < j:
                E.append(dict(source=ids[keep[i]], target=ids[keep[j]], cosine=round(float(S[i, j]), 6), rank_at_source=int(rank[i, j]), rank_at_target=int(rank[j, i]), forced=bool(f)))
    E = pd.DataFrame(E)
    mcount = sum(mask[m].astype(int) for m in R1.MODS5)
    deg = np.array([len(x) for x in nb]); kocc = np.bincount(np.concatenate(knn(Vk @ Vk.T, 10)), minlength=len(keep))
    # 80% subsample edge overlap (descriptive)
    sub_j = []
    for d in range(2 if smoke else 5):
        sub = np.sort(rng0.choice(keep, int(0.8 * len(keep)), replace=False))
        Vs, hs, _ = released_vectors(arr, mask, sub, (0,) if smoke else (0, 1, 2, 3, 4))
        loc = np.array([np.where(keep == p)[0][0] for p in sub])
        e1, _, _ = edge_rule(Vs[sub] @ Vs[sub].T); e0, _, _ = edge_rule(Vk[loc] @ Vk[loc].T)
        s1 = {(min(i, j), max(i, j)) for i, js in enumerate(e1) for j in js}; s0 = {(min(i, j), max(i, j)) for i, js in enumerate(e0) for j in js}
        sub_j.append(len(s1 & s0) / len(s1 | s0))
    rel = dict(version=VERSION, patients=int(len(keep)), edges=int(len(E)), forced_edges=int(E.forced.sum()), threshold=thr, mean_degree=float(deg.mean()),
               isolated_before_forcing=int(sum(f.all() for f in fl if len(f))), hubness_skew_k10=float(skew(kocc)), max_k_occurrence=int(kocc.max()),
               subsample80_edge_jaccard=float(np.mean(sub_j)), seed_pair_top10_overlap_released=float(np.mean([len(set(a) & set(b)) / 10 for a, b in zip(knn(per_seed[0][keep] @ per_seed[0][keep].T, 10), knn(per_seed[-1][keep] @ per_seed[-1][keep].T, 10))])) if len(per_seed) > 1 else np.nan)
    relk = pd.DataFrame(dict(modalities=mcount[keep], degree=deg, forced=[int(f.sum()) for f in fl])).groupby("modalities").agg(n=("degree", "size"), degree=("degree", "mean"), forced_share=("forced", lambda x: (x > 0).mean()))
    print("RELEASED:", json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in rel.items()}), "\n", relk.round(3).to_string(), flush=True)

    # ---- release files
    R = out / VERSION; R.mkdir(exist_ok=True)
    pid = [ids[i] for i in keep]
    want = {"AGE": "age", "SEX": "sex", "AJCC_PATHOLOGIC_TUMOR_STAGE": "stage", "GRADE": "grade", "HISTOLOGICAL_SUBTYPE": "histological_subtype",
            "AJCC_TUMOR_PATHOLOGIC_PT": "pT", "AJCC_NODES_PATHOLOGIC_PN": "pN", "AJCC_METASTASIS_PATHOLOGIC_PM": "pM"}
    nodes = pd.DataFrame(dict(patient=pid, cohort="TCGA-BLCA", hospital=sites[keep], n_modalities=mcount[keep], degree=deg))
    for m in R1.MODS5:
        nodes[f"has_{m}"] = mask[m][keep]
    for c, nm in want.items():
        if c in clin.columns:
            nodes[nm] = clin[c].reindex(pid).to_numpy()
    safe_io.write_csv(nodes, R / f"{VERSION}_nodes.csv")
    oc = [c for c in ("OS_MONTHS", "OS_STATUS", "DFS_MONTHS", "DFS_STATUS") if c in clin.columns]
    O = clin[oc].reindex(pid).reset_index(names="patient")
    if "OS_MONTHS" in O:
        O["exclude_from_survival"] = pd.to_numeric(O.OS_MONTHS, errors="coerce") < 0
    safe_io.write_csv(O, R / f"{VERSION}_outcomes.csv")
    rule_of = {"mut": "non-silent mutation in the TCGA-BLCA MAF (genes mutated in >= 3% of patients)", "cna": "GISTIC call <= -1.5 (deletion) / >= 1.5 (amplification)",
               "clin": "clinical table field", "immune/stromal": "top vs bottom tertile of the mean z-score of 10 immune/stromal marker genes (middle tertile = not called)"}
    typ = {"mut": "gene_mutation", "cna": "gene_copy_number", "clin": "clinical_concept", "immune/stromal": "marker_set"}
    L = []
    for j, n in enumerate(names):
        g = n.split(":")[0]; ent = n.split(": ", 1)[1]
        sym = ent.split(" ")[0] if g in ("mut", "cna") else ent
        for i in keep:
            v = Y[i, j]
            L.append(dict(patient=ids[i], feature=n, entity=sym, entity_type=typ[g], event=("deletion" if "deletion" in n else "amplification" if "amplification" in n else "mutation" if g == "mut" else ent),
                          value=(None if np.isnan(v) else int(v)), status=("called" if np.isfinite(v) else ("middle tertile" if g == "immune/stromal" else "not profiled or not applicable")),
                          rule=rule_of[g], source=f"cBioPortal {TP.CBIO_DIR.name}", kg_node_id=None))
    safe_io.write_csv(pd.DataFrame(L), R / f"{VERSION}_patient_features.csv")
    safe_io.write_csv(E.assign(version=VERSION), R / f"{VERSION}_edges.csv")
    tmp = R / f".{VERSION}_embeddings.npy.tmp"
    np.save(open(tmp, "wb"), Vk.astype(np.float32)); os.replace(tmp, R / f"{VERSION}_embeddings.npy")
    safe_io.write_csv(pd.DataFrame(dict(row=np.arange(len(pid)), patient=pid)), R / f"{VERSION}_embedding_ids.csv")
    try:
        import networkx as nx
        G = nx.Graph()
        for _, r in nodes.iterrows():
            G.add_node(r.patient, **{k: (str(v) if not isinstance(v, (int, float, bool, np.integer, np.floating, np.bool_)) or (isinstance(v, float) and np.isnan(v)) else v.item() if hasattr(v, "item") else v) for k, v in r.items() if k != "patient"})
        for _, r in E.iterrows():
            G.add_edge(r.source, r.target, cosine=float(r.cosine), forced=bool(r.forced))
        tmp = R / f".{VERSION}.graphml.tmp"; nx.write_graphml(G, tmp); os.replace(tmp, R / f"{VERSION}_graph.graphml")
    except Exception as e:  # graphml is a convenience copy; CSVs are the source of truth
        print("graphml not written:", e, flush=True)
    here = Path(os.path.dirname(os.path.abspath(__file__)))
    code = {f: sha(here / f) for f in ("run20_patient_graph.py", "run1_frozen_shared.py", "joint_space_utils.py", "alignment_utils.py", "omics_loaders.py", "tcga_preproc_check.py")}
    inputs = {}
    for p in (Path(R1.MIRNA), TP.CBIO_DIR / "data_clinical_patient.txt", Path(SV.FROZEN) / "slide_embeddings_keep_backbone.npy", cache):
        if p.exists():
            inputs[str(p)] = sha(p)
    man = dict(version=VERSION, built="2026-11-27", space=dict(hub=R1.HUB, spokes=R1.SPOKES, slide="TCGA-BLCA frozen, KEEP backbone, primary tumour", centering="hospital (tissue source site), unsupervised",
               pca=J.CFG["n_pca"], top_var=R1.TOP_VAR, heads="linear", objective="direct contrastive (InfoNCE) spoke-to-hub", cfg=J.CFG, training_seeds=[0, 1, 2, 3, 4]),
               vector="mean of unit modality vectors present, averaged over seeds, unit length", edge_rule=dict(average_degree=DEG, threshold=thr, forced_nearest_neighbour=True),
               validation=rules, release=rel, code_sha256=code, input_sha256=inputs,
               note="Cosines are only comparable within this version. Patients with a slide are those with both frozen and diagnostic slides (as run 1).")
    safe_io.dump_json(man, R / f"{VERSION}_manifest.json", indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    safe_io.write_csv(pd.DataFrame([rules]), out / "rules.csv")
    print("RUN 20 COMPLETE" + (" (SMOKE)" if smoke else ""), flush=True)


if __name__ == "__main__":
    main()
