"""Run 21: link the patient graph to the literature graph through entities (TCGA-BLCA, graph pg_blca_v1_20261127).
Plan and rules: run21_entity_link_plan.md, section "Final version" (fixed before running, three judges).

1. Patient -> entity edges: calls from patient_features (mutation, deep deletion, amplification, clinical) and extreme-value edges
   (hospital-centred eCDF, 5% / 95%) for expression, methylation, protein and miRNA (input-derived, flagged circular).
2. Neighbourhood enrichment: one-sided hypergeometric, own value hidden, BH within the patient per family, q < 0.10 and >= 3 carriers.
3. Validation in held-out pools (run 1's cross-validated embeddings, the released edge rule rebuilt per pool, as run 20).

usage: python run21_entity_link.py <out dir> <run1 embeddings.pkl> <run20 release dir> [--smoke]
"""
import json
import os
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom, rankdata

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import omics_loaders as OL
import run1_frozen_shared as R1
import run20_patient_graph as G20
import safe_io
import tcga_preproc_check as TP

VERSION = "el_blca_v1_20261127"
GRAPH = "pg_blca_v1_20261127"
Q, MIN_K, MIN_CALLS = 0.10, 3, 5
MARKERS = {"luminal": ["KRT20", "UPK1B", "UPK2", "UPK3A", "GATA3", "FOXA1", "PPARG", "FGFR3"],
           "basal_squamous": ["KRT5", "KRT6A", "KRT14", "KRT16", "CD44", "DSC3"], "neuroendocrine": ["CHGA", "SYP", "ENO2"],
           "immune_checkpoint": ["CD274", "PDCD1", "CTLA4"]}
REL = {"mut": "has_mutation", "deletion": "has_deep_deletion", "amplification": "has_amplification", "clin": "has_clinical_finding"}


# ----------------------------------------------------------------------------- entities
def hospital_centre(df, sites_of):
    s = pd.Series(sites_of, index=df.index)
    return df - df.groupby(s).transform("mean")


def ecdf(df):
    """Mid-rank empirical CDF per column over the patients with a value (NaN stays NaN)."""
    return df.rank(method="average", pct=True)


def extreme_edges(ids, sites, gene, feature_genes):
    """Returns (binary matrix patients x circular entities as DataFrame, metadata rows). Hospital-centred, mid-rank eCDF."""
    site_of = dict(zip(ids, sites))
    cb = TP.CBIO_DIR
    mirna = pd.read_csv(R1.MIRNA, index_col=0).rename(index=lambda s: s[:12]); mirna = mirna[~mirna.index.duplicated()]
    mods = {"expression": gene, "methylation": OL.load_methylation(cb), "protein": OL.load_rppa(cb), "mirna": mirna}
    want_genes = sorted(set(feature_genes) | {g for v in MARKERS.values() for g in v})
    cols, meta = {}, []
    for mod, df in mods.items():
        df = df.reindex([p for p in ids if p in df.index]).dropna(how="all")
        if mod in ("expression", "methylation"):
            df = df[[g for g in want_genes if g in df.columns]]
        if mod == "mirna":
            df = df[df.var().sort_values(ascending=False).index[:50]]
        E = ecdf(hospital_centre(df, [site_of[p] for p in df.index]))
        hi, lo = {"expression": ("high_expression_in_cohort", "low_expression_in_cohort"), "methylation": ("hypermethylated_in_cohort", "hypomethylated_in_cohort"),
                  "protein": ("high_protein_in_cohort", "low_protein_in_cohort"), "mirna": ("high_mirna_in_cohort", "low_mirna_in_cohort")}[mod]
        for c in E.columns:
            for rel, mk in ((hi, E[c] >= 0.95), (lo, E[c] <= 0.05)):
                key = f"{rel}: {c}"
                cols[key] = mk.astype(float).where(E[c].notna()).reindex(ids)
                ent = c.split("|")[1] if (mod == "protein" and "|" in c) else c
                genes = c.split("|")[0].split() if (mod == "protein" and "|" in c) else ([c] if mod in ("expression", "methylation") else [])
                meta.append(dict(key=key, entity=ent, entity_type={"expression": "gene", "methylation": "gene", "protein": "protein_antibody", "mirna": "mirna_precursor"}[mod],
                                 relation=rel, modality=mod, genes=" ".join(genes), phospho=bool(mod == "protein" and "_p" in ent)))
    return pd.DataFrame(cols), pd.DataFrame(meta)


# ----------------------------------------------------------------------------- enrichment
def bh(p):
    """Benjamini-Hochberg q-values along the last axis, NaN-aware."""
    q = np.full(p.shape, np.nan)
    for i in range(p.shape[0]):
        ok = np.isfinite(p[i]); m = ok.sum()
        if not m:
            continue
        pv = p[i, ok]; o = np.argsort(pv); r = np.empty(m); r[o] = np.arange(1, m + 1)
        qq = pv * m / r
        qs = np.minimum.accumulate(qq[o][::-1])[::-1]; out = np.empty(m); out[o] = np.minimum(qs, 1)
        q[i, ok] = out
    return q


def enrich(Yp, nb):
    """Yp: pool x entities (1/0/NaN). Own value hidden: population = pool minus the patient, among known statuses.
    Returns p, k (carriers among neighbours), n (known neighbours), prevalence (population)."""
    known = np.isfinite(Yp); Y1 = np.where(known, Yp, 0)
    Ktot, Mtot = Y1.sum(0), known.sum(0)
    P, Kn, Nn, PR = (np.full(Yp.shape, np.nan) for _ in range(4))
    for i, js in enumerate(nb):
        js = js[js != i]
        n = known[js].sum(0); k = Y1[js].sum(0)
        M = Mtot - known[i]; K = Ktot - Y1[i]
        with np.errstate(all="ignore"):
            p = hypergeom.sf(k - 1, M, K, n)
        p = np.where((n > 0) & (M > 0), p, np.nan)
        P[i], Kn[i], Nn[i] = p, k, n
        with np.errstate(all="ignore"):
            PR[i] = K / M
    return P, Kn, Nn, PR


def enrich_external(Yp, nb, ref_prev):
    """Exploratory (not a rule): reference prevalence from the fold's training patients (outside the pool), binomial test,
    so the patient's own value never enters the reference."""
    from scipy.stats import binom
    known = np.isfinite(Yp); Y1 = np.where(known, Yp, 0)
    P, Kn, Nn, PR = (np.full(Yp.shape, np.nan) for _ in range(4))
    for i, js in enumerate(nb):
        js = js[js != i]
        n = known[js].sum(0); k = Y1[js].sum(0)
        with np.errstate(all="ignore"):
            P[i] = np.where(n > 0, binom.sf(k - 1, n, ref_prev), np.nan)
        Kn[i], Nn[i], PR[i] = k, n, ref_prev
    return P, Kn, Nn, PR


def random_neighbours(nb, n, rng):
    return [rng.choice(np.delete(np.arange(n), i), len(js), replace=False) for i, js in enumerate(nb)]


def calls_for(rec_fn, C, keys, Y, sites, q=Q, rnd=None):
    """All calls over pools: rows (pool id, patient position, entity index, own value, prevalence). Also coverage per patient-pool."""
    rows, cover, npools = [], [], []
    for pid, key in enumerate(keys):
        pool, S = rec_fn(C[key])
        nb, _, _ = G20.edge_rule(S)
        if rnd is not None:
            nb = random_neighbours(nb, len(pool), rnd)
        Yp = Y[pool]
        if os.environ.get("R21_REFERENCE") == "training":
            outside = np.setdiff1d(np.arange(len(Y)), pool)
            P, Kn, Nn, PR = enrich_external(Yp, nb, np.nanmean(Y[outside], 0))
        else:
            P, Kn, Nn, PR = enrich(Yp, nb)
        Qv = bh(P)
        hit = (Qv < q) & (Kn >= MIN_K)
        ii, jj = np.where(hit)
        own = Yp[ii, jj]
        ok = np.isfinite(own)
        rows.append(np.column_stack([np.full(ok.sum(), pid), pool[ii[ok]], jj[ok], own[ok], PR[ii[ok], jj[ok]]]))
        cover.append(hit.any(1).mean())
        npools.append(len(set(sites[pool])))
    return (np.vstack(rows) if rows else np.zeros((0, 5))), float(np.mean(cover)), npools


def macro_lift(calls, n_ent, weights=None, ents=None):
    """Per-entity normalized lift (precision - prevalence) / (1 - prevalence), macro over entities with >= MIN_CALLS calls.
    weights: per-call weights (bootstrap multiplicities)."""
    w = np.ones(len(calls)) if weights is None else weights
    e = calls[:, 2].astype(int)
    n = np.bincount(e, w, n_ent); hits = np.bincount(e, w * calls[:, 3], n_ent); prev = np.bincount(e, w * calls[:, 4], n_ent)
    with np.errstate(all="ignore"):
        prec, pv = hits / n, prev / n
        nl = (prec - pv) / (1 - pv)
    use = (n >= MIN_CALLS) if ents is None else ents
    return float(np.nanmean(nl[use])) if use.any() else np.nan, use, nl, n


def micro_lift(calls, weights=None):
    """Pooled normalized lift: sum(own - prevalence) / sum(1 - prevalence) over all calls; NaN if no calls."""
    if not len(calls):
        return np.nan
    w = np.ones(len(calls)) if weights is None else weights
    den = (w * (1 - calls[:, 4])).sum()
    return float((w * (calls[:, 3] - calls[:, 4])).sum() / den) if den > 0 else np.nan


def boot_micro(call_sets, sites, n_boot, seed=0):
    r = np.random.default_rng(seed); hs = np.unique(sites); out = []
    for _ in range(n_boot):
        mult = pd.Series(r.choice(hs, len(hs), replace=True)).value_counts()
        out.append([micro_lift(c, mult.reindex(sites[c[:, 1].astype(int)]).fillna(0).to_numpy()) if len(c) else np.nan for c in call_sets])
    return np.array(out)


def boot(call_sets, n_ent, sites, n_boot, seed=0):
    """Hospital bootstrap of macro normalized lift for several call sets (same resampled hospitals). Entity sets fixed at the point estimate."""
    r = np.random.default_rng(seed)
    hs = np.unique(sites)
    ents = [macro_lift(c, n_ent)[1] for c in call_sets]
    out = []
    for _ in range(n_boot):
        mult = pd.Series(r.choice(hs, len(hs), replace=True)).value_counts()
        row = []
        for c, u in zip(call_sets, ents):
            w = mult.reindex(sites[c[:, 1].astype(int)]).fillna(0).to_numpy()
            row.append(macro_lift(c, n_ent, w, u)[0])
        out.append(row)
    return np.array(out)


def main():
    out, cache, gdir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    smoke = "--smoke" in sys.argv
    out.mkdir(parents=True, exist_ok=True)
    seeds, n_boot = ((0,), 100) if smoke else ((0, 1, 2, 3, 4), 1000)
    ids, sites, arms, clin, gene = R1.load()
    F = R1.features(ids, clin, gene)
    non_input = [c for c in F.columns if not c.startswith("immune/stromal")]
    Y = F[non_input].to_numpy(float); n_ent = Y.shape[1]
    strata = np.array([("copy number" if c.startswith("cna") else c.split(":")[0]) for c in non_input])
    C = pickle.load(open(cache, "rb"))
    print(f"{len(ids)} patients; {n_ent} non-input entities ({pd.Series(strata).value_counts().to_dict()})", flush=True)

    # ---- power table (before reading L1): smallest attainable BH q when all n neighbours carry the entity, pool 80, family size n_ent
    prev = np.nanmean(Y, 0)
    power = []
    for j, c in enumerate(non_input):
        M = 80; K = int(round(prev[j] * M))
        for n in (8, 10, 12):
            pmin = hypergeom.sf(n - 1, M, K, n); kmin = next((k for k in range(MIN_K, n + 1) if hypergeom.sf(k - 1, M, K, n) * n_ent < Q), None)
            power.append(dict(entity=c, prevalence=prev[j], neighbours=n, p_all_carry=pmin, q_floor_all_carry=min(1, pmin * n_ent), min_carriers_alone_in_family=kmin))
    PW = pd.DataFrame(power); safe_io.write_csv(PW, out / "power_table.csv")
    print("power (10 neighbours): entities callable at all:", int((PW[PW.neighbours == 10].q_floor_all_carry < Q).sum()), "of", n_ent, flush=True)

    # ---- validation
    res = {}
    for scheme in ("site", "random"):
        keys = [(G20.ARM, scheme, s, f, 0, False) for s in seeds for f in range(5)]
        keys_sh = [(G20.ARM, scheme, s, f, 0, True) for s in seeds for f in range(5)]
        al = lambda rec: (lambda pv: (pv[0], pv[1] @ pv[1].T))(G20.pool_vectors(rec))
        raw = lambda rec: (lambda pv: (pv[0], G20.raw_similarity(rec, pv[0])))(G20.pool_vectors(rec))
        res[(scheme, "aligned")] = calls_for(al, C, keys, Y, sites)
        res[(scheme, "shuffled")] = calls_for(al, C, keys_sh, Y, sites)
        res[(scheme, "raw")] = calls_for(raw, C, keys, Y, sites)
        res[(scheme, "random_neighbours")] = calls_for(al, C, keys, Y, sites, rnd=np.random.default_rng(7))
        if scheme == "site":
            cov = {q: calls_for(al, C, keys, Y, sites, q=q) for q in (0.05, 0.10, 0.20)}
        print(f"  scored {scheme}", flush=True)
    npatpool = {}
    for scheme in ("site", "random"):
        n_pp = sum(len(G20.pool_vectors(C[(G20.ARM, scheme, s, f, 0, False)])[0]) for s in seeds for f in range(5))
        for v in ("aligned", "shuffled", "raw", "random_neighbours"):
            npatpool[(scheme, v)] = n_pp
    rows = []
    for (scheme, v), (calls, cover, npool) in res.items():
        m, use, nl, n = macro_lift(calls, n_ent)
        row = dict(scheme=scheme, variant=v, macro_norm_lift=m, entities_scored=int(use.sum()), calls=len(calls), coverage=cover,
                   micro_precision=float(calls[:, 3].mean()) if len(calls) else np.nan, mean_prevalence_of_calls=float(calls[:, 4].mean()) if len(calls) else np.nan,
                   hospitals_per_pool=float(np.mean(npool)))
        for st in ("mut", "copy number", "clin"):
            sel = use & (strata == st)
            row[f"lift_{st}"] = float(np.nanmean(nl[sel])) if sel.any() else np.nan
        row["micro_norm_lift"] = micro_lift(calls)
        for st in ("mut", "copy number", "clin"):
            row[f"micro_{st}"] = micro_lift(calls[strata[calls[:, 2].astype(int)] == st]) if len(calls) else np.nan
        row["excess_correct_per_100_patients"] = float(100 * (calls[:, 3] - calls[:, 4]).sum() / npatpool[(scheme, v)]) if len(calls) else 0.0
        rows.append(row)
    T = pd.DataFrame(rows); safe_io.write_csv(T, out / "validation_summary.csv"); print(T.round(3).to_string(index=False), flush=True)
    V4 = ("aligned", "shuffled", "random_neighbours", "raw")
    B = boot([res[("site", v)][0] for v in V4], n_ent, sites, n_boot)
    Bm = boot_micro([res[("site", v)][0] for v in V4], sites, n_boot)
    pt = {v: macro_lift(res[("site", v)][0], n_ent)[0] for v in V4}
    pm = {v: micro_lift(res[("site", v)][0]) for v in V4}
    ci = lambda x: (float(np.nanpercentile(x, 2.5)), float(np.nanpercentile(x, 97.5))) if np.isfinite(x).any() else (np.nan, np.nan)
    dropped = lambda x: int((~np.isfinite(x)).sum())
    d_sh = Bm[:, 0] - Bm[:, 1]
    rules = dict(macro_lift_aligned=pt["aligned"], macro_lift_aligned_ci=ci(B[:, 0]), macro_dropped=dropped(B[:, 0]),
                 micro={v: pm[v] for v in V4}, micro_ci={v: ci(Bm[:, i]) for i, v in enumerate(V4)}, micro_dropped={v: dropped(Bm[:, i]) for i, v in enumerate(V4)},
                 calls={v: int(len(res[("site", v)][0])) for v in V4},
                 diff_micro_vs_shuffled=(pm["aligned"] - pm["shuffled"]) if np.isfinite(pm["shuffled"]) else np.nan, diff_micro_vs_shuffled_ci=ci(d_sh), diff_dropped=dropped(d_sh),
                 diff_micro_vs_raw=pm["aligned"] - pm["raw"], diff_micro_vs_raw_ci=ci(Bm[:, 0] - Bm[:, 3]),
                 coverage_curve={str(q): dict(coverage=v[1], micro_precision=float(v[0][:, 3].mean()) if len(v[0]) else None, calls=len(v[0])) for q, v in cov.items()})
    rc = rules["micro_ci"]["random_neighbours"]
    rules["L1"] = bool(np.isfinite(rules["macro_lift_aligned_ci"][0]) and rules["macro_lift_aligned_ci"][0] > 0 and np.isfinite(rc[0]) and rc[0] <= 0 <= rc[1])
    rules["L2"] = bool(np.isfinite(rules["diff_micro_vs_shuffled_ci"][0]) and rules["diff_micro_vs_shuffled_ci"][0] > 0)
    _, use, nl, n = macro_lift(res[("site", "aligned")][0], n_ent)
    PE = pd.DataFrame(dict(entity=non_input, stratum=strata, prevalence=prev, calls=n, norm_lift=nl, scored=use)); safe_io.write_csv(PE, out / "per_entity_site.csv")
    print(PE[PE.scored].sort_values("norm_lift", ascending=False).round(3).to_string(index=False))
    print("RULES:", json.dumps(rules, default=float), flush=True)

    # ---- release on the released graph (all patients)
    nodes = pd.read_csv(gdir / f"{GRAPH}_nodes.csv"); E = pd.read_csv(gdir / f"{GRAPH}_edges.csv")
    gid = nodes.patient.tolist(); where = {p: i for i, p in enumerate(gid)}
    nb = [[] for _ in gid]
    for a, b in zip(E.source, E.target):
        nb[where[a]].append(where[b]); nb[where[b]].append(where[a])
    nb = [np.array(x, int) for x in nb]
    pos = [ids.index(p) for p in gid]
    feat_genes = [c.split(": ", 1)[1].split(" ")[0] for c in non_input if c.startswith(("mut", "cna"))]
    X, xmeta = extreme_edges(ids, sites, gene, feat_genes)
    Yall = F.reindex(ids).iloc[pos]
    imm = [c for c in F.columns if c.startswith("immune/stromal")]
    fam = {"non_input": Yall[non_input], "circular": pd.concat([Yall[imm], X.iloc[pos]], axis=1)}
    enr = []
    for famname, D in fam.items():
        Yd = D.to_numpy(float); P, Kn, Nn, PR = enrich(Yd, nb); Qv = bh(P)
        ii, jj = np.where(Qv < 0.20)
        for i, j in zip(ii, jj):
            enr.append(dict(patient=gid[i], family=famname, feature=D.columns[j], neighbours_with=int(Kn[i, j]), neighbours_known=int(Nn[i, j]),
                            prevalence=round(float(PR[i, j]), 4), p=float(P[i, j]), q=float(Qv[i, j]), called=bool(Qv[i, j] < Q and Kn[i, j] >= MIN_K),
                            own_value=(None if not np.isfinite(Yd[i, j]) else int(Yd[i, j]))))
    ENR = pd.DataFrame(enr)
    # patient -> entity edges
    pe = []
    for c in non_input + imm:
        g = c.split(":")[0]; ent = c.split(": ", 1)[1]
        rel = REL["deletion"] if "deletion" in c else REL["amplification"] if "amplification" in c else REL.get(g, "high_immune_stromal_in_cohort")
        sym = ent.split(" ")[0] if g in ("mut", "cna") else ent
        for p in gid:
            v = F.at[p, c] if p in F.index else np.nan
            if v == 1:
                pe.append(dict(patient=p, entity=sym, relation=rel, evidence="call", value=1, circular=g == "immune/stromal", hospital_concentrated=False, source=f"cBioPortal {TP.CBIO_DIR.name}"))
    site_of = dict(zip(ids, sites))
    mrow = xmeta.set_index("key")
    for key in X.columns:
        car = X.index[X[key] == 1]
        conc = bool(len(car) and pd.Series([site_of[p] for p in car]).value_counts(normalize=True).iloc[0] > 0.5)
        for p in car:
            if p in where:
                pe.append(dict(patient=p, entity=mrow.at[key, "entity"], relation=mrow.at[key, "relation"], evidence="eCDF tail 5% (hospital-centred)", value=1,
                               circular=True, hospital_concentrated=conc, source=f"cBioPortal {TP.CBIO_DIR.name}" if mrow.at[key, "modality"] != "mirna" else "GDC miRNA quantification"))
    PEd = pd.DataFrame(pe)
    entrez = pd.read_csv(TP.CBIO_DIR / "data_mrna_seq_v2_rsem.txt", sep="\t", usecols=["Hugo_Symbol", "Entrez_Gene_Id"]).dropna().drop_duplicates("Hugo_Symbol").set_index("Hugo_Symbol").Entrez_Gene_Id
    ents = PEd.groupby(["entity"]).agg(relations=("relation", lambda x: " ".join(sorted(set(x)))), n_patients=("patient", "nunique")).reset_index()
    tmap = dict(zip(xmeta.entity, xmeta.entity_type)); gl = dict(zip(xmeta.entity, xmeta.genes)); ph = dict(zip(xmeta.entity, xmeta.phospho))
    ents["entity_type"] = [tmap.get(e, "gene" if e in entrez.index else "concept") for e in ents.entity]
    ents["entrez_id"] = [int(entrez[e]) if e in entrez.index else None for e in ents.entity]
    ents["genes"] = [gl.get(e, e if e in entrez.index else "") for e in ents.entity]
    ents["phospho"] = [bool(ph.get(e, False)) for e in ents.entity]
    ents["mirna_precursor"] = ents.entity_type == "mirna_precursor"
    for c in ("hgnc_id", "aliases", "kg_node_id"):
        ents[c] = None
    R = out / VERSION; R.mkdir(exist_ok=True)
    safe_io.write_csv(PEd, R / f"{VERSION}_patient_entity_edges.csv")
    safe_io.write_csv(ENR, R / f"{VERSION}_neighbourhood_enrichment.csv")
    safe_io.write_csv(ents, R / f"{VERSION}_entities.csv")
    rel = dict(patients=len(gid), patient_entity_edges=len(PEd), edges_non_input=int((~PEd.circular).sum()), edges_circular=int(PEd.circular.sum()),
               hospital_concentrated_edges=int(PEd.hospital_concentrated.sum()), entities=len(ents),
               called_non_input=int(ENR[(ENR.family == "non_input") & ENR.called].shape[0]) if len(ENR) else 0,
               patients_with_call_non_input=int(ENR[(ENR.family == "non_input") & ENR.called].patient.nunique()) if len(ENR) else 0,
               called_circular=int(ENR[(ENR.family == "circular") & ENR.called].shape[0]) if len(ENR) else 0)
    print("RELEASED:", json.dumps(rel), flush=True)
    here = Path(os.path.dirname(os.path.abspath(__file__)))
    man = dict(version=VERSION, graph=GRAPH, built="2026-11-27", rule=dict(q=Q, min_carriers=MIN_K, test="one-sided hypergeometric, own value hidden, BH within patient per family"),
               extremes=dict(tails=[0.05, 0.95], centring="hospital", ecdf="mid-rank", markers=MARKERS, mirna="50 most variable precursors", protein="all RPPA antibodies"),
               validation=rules, release=rel, code_sha256={f: G20.sha(here / f) for f in ("run21_entity_link.py", "run20_patient_graph.py", "run1_frozen_shared.py")})
    safe_io.dump_json(man, R / f"{VERSION}_manifest.json", indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    safe_io.dump_json(rules, out / "rules.json", indent=2, default=float)
    print("RUN 21 COMPLETE" + (" (SMOKE)" if smoke else ""), flush=True)


if __name__ == "__main__":
    main()
