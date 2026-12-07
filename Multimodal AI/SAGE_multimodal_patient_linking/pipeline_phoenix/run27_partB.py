"""Run 27 Part B: does "neighbours share molecular more than disease-clinical state" hold in other cohorts?
Rules: run27_patient_graph_eval_plan.md, Final version (3 judges), Part B. One cohort per call; TCGA-BLCA is the reference and is
re-scored with the same Part B rule (degree = 12% of the pool, minimum 3).

Primary contrast (held-out hospitals): mean over molecular features (mutation + copy number) of (AUC aligned - AUC shuffled space)
minus the same mean over disease-clinical features; hospital bootstrap. Holds if the lower bound > 0. A cohort is evaluable with
>= 3 molecular and >= 2 disease-clinical features (each >= 30 patients per side; 20 if the cohort has < 200 patients).
Also reported: the same contrast against an RNA-only graph, co-carrier lift edges vs non-edges by group, demographic and outcome
traits, hospital ratio, summary stability (M3), masking reliability (M4).

Cohort-specific choices fixed before any score (Dec 1, after the feasibility checks):
- KIRC mutations: driver list VHL, PBRM1, SETD2, BAP1, KDM5C, MTOR, PTEN, ARID1A, ATM (long passenger genes such as TTN are excluded).
- KIRC copy number: cBioPortal PanCancer GISTIC (API extract, ICE ~/scratch/TCGA-KIRC/cbio_cna). Deep calls (+-2, the BLCA rule) give
  no gene with 30 per side, so KIRC's molecular side is mutations only. Shallow arm-level calls (<= -1 loss: VHL/3p, CDKN2A/9p, PTEN/10q,
  NF2/22q; >= +1 gain: SQSTM1/5q, MYC/8q) are reported as a separate descriptive group "cna_shallow", outside the rule.
- KIRC disease-clinical: stage III-IV, pT3-4, grade G3-4, N+ (if it reaches the minimum). Demographic: age >= 70, male.
- CPTAC-LUAD and HTMCP-CC (added Dec 1, before scoring): per-cohort cross-validated star spaces built here (2 folds x 5 seeds, random
  splits only, no hospital centering: no hospital variable). Mutation drivers and copy-number genes listed in CPTAC_* / HTMCP_*; copy
  number from GDC gene-level files, log2 ratio >= +1.0 amplification, <= -1.0 deletion (the plan's HTMCP cutoffs, used for both).
  Disease-clinical: CPTAC stage III-IV, pT2-4, N+ (T and N from GDC case metadata); HTMCP FIGO III-IV, grade G3, adenocarcinoma vs
  squamous. Demographic: CPTAC age >= 70; HTMCP age >= 50 (younger cohort; descriptive only). Sex is not used (CPTAC not loaded;
  HTMCP all female).

usage: python run27_partB.py <cohort: blca|kirc> <out dir> [--smoke]
"""
import json, os, sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import joint_space_utils as J
import run20_patient_graph as G
import run27_partA as PA
import safe_io

RULE_MOL, RULE_CLIN = ("mut", "cna"), ("dclin",)
KIRC_DRIVERS = ["VHL", "PBRM1", "SETD2", "BAP1", "KDM5C", "MTOR", "PTEN", "ARID1A", "ATM"]
SHALLOW = {"VHL": (7428, -1, "loss (3p)"), "CDKN2A": (1029, -1, "loss (9p)"), "PTEN": (5728, -1, "loss (10q)"), "NF2": (4771, -1, "loss (22q)"),
           "SQSTM1": (8878, 1, "gain (5q)"), "MYC": (4609, 1, "gain (8q)")}


def keep_min(F, n):
    return F[[c for c in F if (F[c] == 1).sum() >= n and (F[c] == 0).sum() >= n]]


def death3(t, e, ids):
    d = pd.Series(np.nan, index=ids)
    d[e & (t <= 36) & (t >= 0)] = 1.0
    d[t > 36] = 0.0
    return d


# ----------------------------------------------------------------------------- cohorts
def cohort_blca():
    import run1_frozen_shared as R1
    ids, sites, arms, clin, gene = R1.load()
    arr, mask = arms["slide_frozen"]
    F, grp, t, e = PA.labels(ids, clin, gene)
    C0 = __import__("pickle").load(open(os.path.expanduser("~/scratch/runs_nov25/run1/embeddings.pkl"), "rb"))
    C = {(sc, s, f, sh): C0[("slide_frozen", sc, s, f, 0, sh)] for (a, sc, s, f, ts, sh) in C0 if a == "slide_frozen" and ts == 0}
    return ids, sites, arr, mask, F, grp, C


def cohort_kirc():
    import run_kirc_k1 as KK
    ids, sites, arr, mask = KK.load()
    K = KK.K
    f = {}
    mut = pd.read_csv(K / "matrices" / "mut.csv", index_col=0).reindex(ids)
    for g in KIRC_DRIVERS:
        if g in mut.columns:
            f[f"mut: {g}"] = mut[g].astype(float)
    cn = pd.DataFrame(json.load(open(K / "cbio_cna" / "kirc_gistic_selected.json")))
    cn = cn[cn.sampleId.str[13:15] == "01"].drop_duplicates(["patientId", "entrezGeneId"])
    cnm = cn.pivot(index="patientId", columns="entrezGeneId", values="alteration").reindex(ids)
    for g, (eid, k) in {"CDKN2A": (1029, "del"), "PTEN": (5728, "del"), "VHL": (7428, "del"), "MYC": (4609, "amp"), "SQSTM1": (8878, "amp")}.items():
        v = cnm[eid] if eid in cnm else pd.Series(np.nan, index=ids)
        f[f"cna: {g} {'deletion' if k == 'del' else 'amplification'}"] = ((v <= -2) if k == "del" else (v >= 2)).astype(float).where(v.notna())
    for g, (eid, sgn, nm) in SHALLOW.items():
        v = cnm[eid] if eid in cnm else pd.Series(np.nan, index=ids)
        f[f"cna_shallow: {g} {nm}"] = ((v <= -1) if sgn < 0 else (v >= 1)).astype(float).where(v.notna())
    na = ["[Not Available]", "[Not Applicable]", "[Unknown]", "[Not Evaluated]", "[Discrepancy]"]
    pat = pd.read_csv(K / "raw" / "Clinical_Supplement" / "nationwidechildrens.org_clinical_patient_kirc.txt", sep="\t", skiprows=[1, 2],
                      na_values=na).set_index("bcr_patient_barcode").reindex(ids)
    c = pd.read_csv(K / "matrices" / "clinical.csv", index_col=0).reindex(ids)
    stage = c["stage"].astype(str).str.strip()
    f["dclin: stage III-IV"] = stage.map(lambda s: 1.0 if s in ("Stage III", "Stage IV") else 0.0 if s in ("Stage I", "Stage II") else np.nan)
    gr = c["grade"].astype(str).str.extract(r"G(\d)")[0].astype(float)
    f["dclin: grade G3-4"] = (gr >= 3).astype(float).where(gr.notna())
    for col, nm, pos, neg in (("ajcc_tumor_pathologic_pt", "dclin: pT3-4", ("T3", "T4"), ("T1", "T2")), ("ajcc_nodes_pathologic_pn", "dclin: positive nodes", ("N1", "N2"), ("N0",))):
        if col in pat:
            s = pat[col].astype(str)
            f[nm] = s.map(lambda x: 1.0 if x.startswith(pos) else 0.0 if x.startswith(neg) else np.nan)
    age = pd.to_numeric(pat["age_at_initial_pathologic_diagnosis"], errors="coerce")
    f["demo: age >= 70"] = (age >= 70).astype(float).where(age.notna())
    f["demo: male"] = (pat["gender"].astype(str).str.upper() == "MALE").astype(float).where(pat["gender"].notna())
    t = pd.to_numeric(c["os_time"], errors="coerce") / 30.44; e = c["os_event"].astype(float) == 1
    f["outcome: death within 3 years"] = death3(t, e, ids)
    F = keep_min(pd.DataFrame(f, index=ids), 30 if len(ids) >= 200 else 20)
    grp = np.array([x.split(":")[0] for x in F.columns])
    C0 = __import__("pickle").load(open(K / "results" / "full" / "embeddings.pkl", "rb"))
    return ids, sites, arr, mask, F, grp, C0


CPTAC_DRIVERS = ["TP53", "KRAS", "EGFR", "STK11", "KEAP1", "SMARCA4", "NF1", "RBM10", "BRAF", "PIK3CA", "ATM"]
CPTAC_CN = {"CDKN2A": "del", "NKX2-1": "amp", "MYC": "amp", "TERT": "amp", "EGFR": "amp", "MDM2": "amp", "CCND1": "amp"}
HTMCP_DRIVERS = ["PIK3CA", "EP300", "FBXW7", "PTEN", "ARID1A", "KMT2D", "KMT2C", "ERBB3", "STK11", "TP53", "NFE2L2", "CASP8", "HLA-A", "HLA-B"]
HTMCP_CN = {"PIK3CA": "amp", "TERC": "amp", "YAP1": "amp", "CD274": "amp", "ERBB2": "amp", "MYC": "amp", "STK11": "del", "TGFBR2": "del", "CDKN2A": "del"}


def build_cache(arr, mask, n, path, seeds=(0, 1, 2, 3, 4), n_folds=2):
    """Per-cohort cross-validated star space (run 1 recipe, no hospital centering: no hospital variable), random splits."""
    import pickle
    import alignment_utils as A
    from run1_frozen_shared import fold_record, run_cached
    site = np.array(["all"] * n)
    folds = {s: A.make_splits(np.arange(n), site, "random", n_folds, seed=s) for s in seeds}
    jobs = [("random", s, f, sh) for sh in (False, True) for s in seeds for f in range(n_folds)]
    return run_cached(path, jobs, lambda sc, s, f, sh: fold_record(arr, mask, *folds[s][f], 0, shuffle=sh))


def omics_features(M, drivers, cn_genes, ids):
    f = {}
    if "mut" in M:
        mut = M["mut"].reindex(ids)
        for g in drivers:
            if g in mut.columns:
                f[f"mut: {g}"] = mut[g].astype(float)
    if "cna" in M:
        cn = M["cna"].reindex(ids)
        for g, k in cn_genes.items():
            if g in cn.columns:
                v = cn[g]
                f[f"cna: {g} {'deletion' if k == 'del' else 'amplification'}"] = ((v <= -1.0) if k == "del" else (v >= 1.0)).astype(float).where(v.notna())
    return f


def gdc_tn(project_filter, cache):
    """AJCC pathologic T and N per case from the GDC cases API (public metadata), cached."""
    import urllib.parse, urllib.request
    if Path(cache).exists():
        return pd.read_csv(cache, index_col=0)
    q = urllib.parse.urlencode({"filters": json.dumps(project_filter), "fields": "submitter_id,diagnoses.ajcc_pathologic_t,diagnoses.ajcc_pathologic_n,diagnoses.tumor_grade", "size": 5000})
    hits = json.load(urllib.request.urlopen(f"https://api.gdc.cancer.gov/cases?{q}", timeout=120))["data"]["hits"]
    rows = []
    for h in hits:
        dx = h.get("diagnoses") or [{}]
        main = next((d for d in dx if d.get("ajcc_pathologic_t")), dx[0])
        rows.append(dict(PATIENT_ID=h["submitter_id"], pT=main.get("ajcc_pathologic_t"), pN=main.get("ajcc_pathologic_n"), grade=main.get("tumor_grade")))
    d = pd.DataFrame(rows).set_index("PATIENT_ID"); d.to_csv(cache)
    return d


def cohort_cptac():
    import cptac_replication as CR
    import htmcp_loaders as HL
    D = Path(os.path.expanduser("~/scratch/CPTAC-LUAD"))
    keep = CR.tumour_file_names()
    base = HL.manifest
    HL.manifest = lambda r: base(r).pipe(lambda m: m[m.file.map(lambda p: Path(p).name in keep)])
    M = HL.load_all(str(D / "raw"))
    smap = pd.read_csv(D / "slide_map.csv").set_index("slide_id").PatientID
    E = np.load(D / "features_none" / "slide_embeddings_keep_backbone.npy"); order = pd.read_csv(D / "features_none" / "slide_order_keep.csv")["slide_id"].tolist()
    M["slide"] = pd.DataFrame(E, index=[smap[s] for s in order]).groupby(level=0).mean()
    ids = sorted(set(M["gene"].index) & set(M["slide"].index))
    mods = {m: M[m] for m in ("gene", "slide", "meth", "mirna") if m in M}
    arr, mask = J.stack_modalities(mods, ids)
    f = omics_features(M, CPTAC_DRIVERS, CPTAC_CN, ids)
    clin = pd.read_csv(os.path.expanduser("~/scratch/crosscohort/cptac/cptac_clinical.csv"), index_col=0).reindex(ids)
    f["dclin: stage III-IV"] = clin["stage"].map(lambda s: 1.0 if s >= 3 else 0.0 if s in (1, 2) else np.nan)
    tn = gdc_tn({"op": "and", "content": [{"op": "=", "content": {"field": "project.project_id", "value": "CPTAC-3"}},
                                          {"op": "=", "content": {"field": "primary_site", "value": "Bronchus and lung"}}]},
                D / "cptac_tn.csv").reindex(ids)
    f["dclin: pT2-4"] = tn["pT"].astype(str).map(lambda x: 1.0 if x.startswith(("T2", "T3", "T4")) else 0.0 if x.startswith("T1") else np.nan)
    f["dclin: positive nodes"] = tn["pN"].astype(str).map(lambda x: 1.0 if x.startswith(("N1", "N2", "N3")) else 0.0 if x.startswith("N0") else np.nan)
    f["demo: age >= 70"] = (clin["age"] >= 70).astype(float).where(clin["age"].notna())
    t = pd.to_numeric(clin["time"], errors="coerce") / 30.44; e = clin["event"] == 1
    f["outcome: death within 3 years"] = death3(t, e, ids)
    F = keep_min(pd.DataFrame(f, index=ids), 30 if len(ids) >= 200 else 20)
    C = build_cache(arr, mask, len(ids), D / "run27_cv_cache.pkl")
    return ids, np.array(["CPTAC"] * len(ids)), arr, mask, F, np.array([x.split(":")[0] for x in F.columns]), C


def cohort_htmcp():
    import htmcp_loaders as HL
    D = Path(os.environ.get("SAGE_HTMCP", "/path/to/scratch/HTMCP-CC"))
    M = HL.load_all(str(D / "raw"))
    E = np.load(D / "features_none" / "slide_embeddings_keep_backbone.npy"); order = pd.read_csv(D / "features_none" / "slide_order_keep.csv")["slide_id"].tolist()
    M["slide"] = pd.DataFrame(E, index=[s[:17] for s in order]).groupby(level=0).mean()
    ids = sorted(set(M["gene"].index) & set(M["slide"].index))
    mods = {m: M[m] for m in ("gene", "slide", "meth", "mirna") if m in M}
    arr, mask = J.stack_modalities(mods, ids)
    f = omics_features(M, HTMCP_DRIVERS, HTMCP_CN, ids)
    clin = HL.load_clinical(D / "htmcp_clinical.csv").reindex(ids)
    st = clin["figo_stage"].astype(str)
    f["dclin: FIGO III-IV"] = st.map(lambda s: 1.0 if s.startswith(("Stage III", "Stage IV")) else 0.0 if s.startswith(("Stage I", "Stage II")) else np.nan)
    gr = clin["tumor_grade"].astype(str)
    f["dclin: grade G3"] = gr.map(lambda s: 1.0 if "G3" in s else 0.0 if ("G1" in s or "G2" in s) else np.nan)
    hist = clin["histology"].astype(str).str.lower()
    f["dclin: adenocarcinoma histology"] = hist.map(lambda s: 1.0 if "adenocarcinoma" in s else 0.0 if "squamous" in s else np.nan)
    f["demo: age >= 50"] = (clin["age_years"] >= 50).astype(float).where(clin["age_years"].notna())
    t = pd.to_numeric(clin["time_days"], errors="coerce") / 30.44; e = clin["event"] == 1
    f["outcome: death within 3 years"] = death3(t, e, ids)
    F = keep_min(pd.DataFrame(f, index=ids), 30 if len(ids) >= 200 else 20)
    C = build_cache(arr, mask, len(ids), D / "run27_cv_cache.pkl")
    return ids, np.array(["HTMCP"] * len(ids)), arr, mask, F, np.array([x.split(":")[0] for x in F.columns]), C


# ----------------------------------------------------------------------------- scoring
def deg_for(n):
    return max(3, int(round(0.12 * n)))


def pool_iter(C, scheme, seeds, n_folds, sh=False):
    for s in seeds:
        for f in range(n_folds):
            if (scheme, s, f, sh) in C:
                yield s, f, C[(scheme, s, f, sh)]


def scores(C, Y, scheme, seeds, n_folds, variant, sites):
    N, Fn = Y.shape; acc, cnt = np.zeros((N, Fn)), np.zeros((N, Fn)); H = []
    for s, f, rec in pool_iter(C, scheme, seeds, n_folds, sh=(variant == "shuffled")):
        pool, V, _ = G.pool_vectors(rec)
        if variant == "rna_only":
            S, has = PA.rna_only_sim(rec, pool)
        else:
            S = V @ V.T
        nb, fl, _ = G.edge_rule(S, deg_for(len(pool)))
        M = PA.nb_means(Y, pool, nb, 1); ok = np.isfinite(M)
        acc[pool] += np.where(ok, M, 0); cnt[pool] += ok
        st = sites[pool]
        for i, js in enumerate(nb):
            if len(js):
                H.append((np.mean(st[js] == st[i]), (np.sum(st == st[i]) - 1) / (len(pool) - 1)))
    with np.errstate(invalid="ignore"):
        return acc / cnt, np.array(H)


def contrast(P, Y, grp, idx, comp):
    d = np.array([G.auc(P["aligned"][idx, j], Y[idx, j]) - G.auc(P[comp][idx, j], Y[idx, j]) for j in range(Y.shape[1])])
    mol, cl = np.nanmean(d[np.isin(grp, RULE_MOL)]), np.nanmean(d[np.isin(grp, RULE_CLIN)])
    return mol - cl, mol, cl


def lift_edges(C, Y, grp, scheme, seeds, n_folds):
    Y0, K = np.nan_to_num(Y), np.isfinite(Y).astype(float)
    e, ne = [], []
    for s, f, rec in pool_iter(C, scheme, seeds, n_folds):
        pool, V, _ = G.pool_vectors(rec); S = V @ V.T; n = len(pool)
        nb, _, _ = G.edge_rule(S, deg_for(n)); A = PA.adj(nb, n)
        e.append(PA.lift_terms(Y0[pool], K[pool], A, np.ones(n))); ne.append(PA.lift_terms(Y0[pool], K[pool], 1 - A - np.eye(n), np.ones(n)))
    le, ln = np.nanmean(np.stack(e), 0), np.nanmean(np.stack(ne), 0)
    gs = sorted(set(grp))
    return {g: dict(edges=float(np.nanmean(le[grp == g])), nonedges=float(np.nanmean(ln[grp == g]))) for g in gs}


def m4(C, mask, ids, seeds, n_folds, scheme="site"):
    mods = [m for m in ("gene", "slide", "meth", "mirna", "rppa")]
    rows = []
    for s, f, rec in pool_iter(C, scheme, seeds, n_folds):
        pool, V, cnt = G.pool_vectors(rec); S = V @ V.T; np.fill_diagonal(S, -np.inf)
        present = [m for m in mods if m in rec["ite"]]
        sets = PA.mask_sets([])
        sets = [k for k in sets if all(m in present for m in k)]
        for i in np.where(cnt == len(present))[0]:
            ref = set(np.argsort(-S[i])[:10])
            for ks in sets:
                v = PA.masked_vector(rec, pool, i, ks); si = V @ v; si[i] = -np.inf
                rows.append(dict(kept="+".join(ks), overlap=len(set(np.argsort(-si)[:10]) & ref) / 10))
    return pd.DataFrame(rows).groupby("kept").overlap.mean().round(3).to_dict() if rows else {}


def main():
    cohort, out = sys.argv[1], Path(sys.argv[2]); smoke = "--smoke" in sys.argv
    out.mkdir(parents=True, exist_ok=True)
    seeds, n_folds, n_boot, n_sub = ((0,), 5, 50, 1) if smoke else ((0, 1, 2, 3, 4), 5, 1000, 5)
    ids, sites, arr, mask, F, grp, C = {"blca": cohort_blca, "kirc": cohort_kirc, "cptac": cohort_cptac, "htmcp": cohort_htmcp}[cohort]()
    schemes = ("site", "random") if len(set(sites)) > 2 else ("random",)    # no hospital variable: random splits only (plan, Part B)
    names = list(F.columns); Y = F.to_numpy(float)
    counts = {g: int((grp == g).sum()) for g in sorted(set(grp))}
    mol_n, clin_n = int(np.isin(grp, RULE_MOL).sum()), int(np.isin(grp, RULE_CLIN).sum())
    evaluable = mol_n >= 3 and clin_n >= 2
    summ = dict(cohort=cohort, n_patients=len(ids), hospitals=int(len(set(sites))), features=names, counts=counts, evaluable=evaluable,
                code_sha256=PA.sha(__file__), smoke=smoke)
    print(json.dumps({k: summ[k] for k in ("cohort", "n_patients", "hospitals", "counts", "evaluable")}), flush=True)
    rows = []
    for scheme in schemes:
        P, Hs = {}, {}
        for v in ("aligned", "shuffled", "rna_only"):
            P[v], Hs[v] = scores(C, Y, scheme, seeds, n_folds, v, sites)
        for j, n in enumerate(names):
            rows.append(dict(scheme=scheme, trait=n, group=grp[j], **{f"auc_{v}": G.auc(P[v][:, j], Y[:, j]) for v in P}))
        units = sites if scheme == "site" else np.array(ids)
        u = np.unique(units); mem = {x: np.where(units == x)[0] for x in u}; r = np.random.default_rng(13)
        allidx = np.arange(len(ids))
        res = {}
        for comp in ("shuffled", "rna_only"):
            pt = contrast(P, Y, grp, allidx, comp)
            bs = np.array([contrast(P, Y, grp, np.concatenate([mem[x] for x in r.choice(u, len(u))]), comp) for _ in range(n_boot)])
            res[f"mol_minus_clin_vs_{comp}"] = dict(point=pt[0], lo=float(np.nanpercentile(bs[:, 0], 2.5)), hi=float(np.nanpercentile(bs[:, 0], 97.5)),
                                                    mol=pt[1], clin=pt[2])
        H = Hs["aligned"]; res["same_hospital_ratio"] = float(H[:, 0].mean() / H[:, 1].mean()) if len(H) else None
        res["lift_by_group"] = lift_edges(C, Y, grp, scheme, seeds, n_folds)
        summ[scheme] = res
        print(scheme, json.dumps(res, default=float), flush=True)
    T = pd.DataFrame(rows); safe_io.write_csv(T, out / f"{cohort}_trait_aucs.csv", index=False)
    print(T[T.scheme == schemes[0]].round(3).to_string(index=False), flush=True)
    summ["primary_scheme"] = schemes[0]
    s = summ[schemes[0]]["mol_minus_clin_vs_shuffled"]
    summ["primary_holds"] = bool(evaluable and s["lo"] > 0)
    summ["M4"] = m4(C, mask, ids, seeds, n_folds, schemes[0])
    safe_io.dump_json(summ, out / f"{cohort}_summary.json", indent=1, default=float)
    rc = np.where(np.isin(grp, RULE_MOL + RULE_CLIN))[0]
    summ["M3"] = PA.m3(arr, mask, Y, rc, n_sub, seeds, np.random.default_rng(31))
    print("M3:", json.dumps(summ["M3"]), flush=True)
    safe_io.dump_json(summ, out / f"{cohort}_summary.json", indent=1, default=float)
    print(f"RUN 27 PART B {cohort} COMPLETE" + (" (SMOKE)" if smoke else ""), flush=True)


if __name__ == "__main__":
    main()
