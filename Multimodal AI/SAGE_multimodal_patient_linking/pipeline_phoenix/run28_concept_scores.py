"""Run 28 (Dec 3): do KEEP zero-shot concept scores of slides rank patients the way RNA marker scores do, in every cohort?
Plan and rules: run28_concept_scores_plan.md, "Final version (after 3 judges)", fixed before running.

Route (chosen from file contents before any RNA was read): the tile files hold KEEP's per-tile `features` (visual_head output,
L2-normalised, 768-d), so tile scores are exact; no re-encoding and no slide-mean approximation.
Usage: python run28_concept_scores.py <out dir> [--smoke]
"""
import glob
import os
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import crosscohort_data as CD
import safe_io

S = Path(os.path.expanduser("~/scratch"))
OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
SMOKE = "--smoke" in sys.argv
NB = 100 if SMOKE else 1000
RNG = np.random.default_rng(28)

TEMPLATES = ["an H&E image of {}", "a histopathology image showing {}", "{} in a tissue section"]
PROMPTS = {
    "immune": ["lymphocytes", "dense lymphocytic infiltrate", "tumor-infiltrating lymphocytes", "inflammatory cells"],
    "stromal": ["fibrous stroma", "desmoplastic stroma", "collagen-rich connective tissue", "fibroblasts"],
    "proliferation": ["mitotic figures", "high mitotic activity", "proliferating tumor cells"],
    "reference": ["tumor cells", "carcinoma", "cancer cells"],
    "nonsense": ["a car", "a building", "a bicycle"],
}
MARKERS = {
    "immune": ["PTPRC", "CD3E", "CD8A", "CD4", "CD68", "CD2", "CD247", "LCK", "MS4A1", "CD79A"],
    "stromal": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "ACTA2", "PDGFRB", "FAP", "THY1", "SPARC"],
    "proliferation": ["MKI67", "TOP2A", "CCNB1", "BUB1", "CDK1", "CCNA2", "AURKA", "AURKB", "PLK1", "CENPF", "TPX2", "MCM2", "PCNA",
                      "BIRC5", "KIF2C", "CDC20", "UBE2C", "RRM2", "TYMS", "FOXM1"],
}
CONCEPTS = ["immune", "stromal", "proliferation"]
OTHER = {"immune": "stromal", "stromal": "immune"}
FFPE = ["TCGA-KIRC", "CPTAC-LUAD", "HTMCP-CC"]


# ----------------------------------------------------------------------------- text embeddings (KEEP text tower)
def text_embeddings():
    cache = OUT / "text_emb.npz"
    if cache.exists():
        z = np.load(cache); return {k: z[k] for k in z.files}
    import torch
    import timm
    import timm.models.vision_transformer as vt
    from transformers import AutoModel, AutoTokenizer
    orig = timm.create_model

    def create_model(*a, **k):          # same LayerScale patch as wsi_utils.load_encoder("keep")
        ls = vt.LayerScale
        if not getattr(ls, "_accepts_dd", False):
            init0 = ls.__init__

            def init(self, *args, device=None, dtype=None, **kw):
                init0(self, *args, **kw)
            ls.__init__, ls._accepts_dd = init, True
        return orig(*a, **k)
    timm.create_model = create_model
    try:
        m = AutoModel.from_pretrained("Astaxanthin/KEEP", trust_remote_code=True).eval()
    finally:
        timm.create_model = orig
    tok = AutoTokenizer.from_pretrained("Astaxanthin/KEEP")
    out = {}
    with torch.no_grad():
        for k, names in PROMPTS.items():
            texts = [t.format(n) for n in names for t in TEMPLATES]
            x = tok(texts, max_length=256, padding="max_length", truncation=True, return_tensors="pt")
            e = m.encode_text(x).float().numpy()                    # each prompt normalised
            v = e.mean(0); out[k] = v / np.linalg.norm(v)             # averaged, normalised again
    np.savez(cache, **out)
    return out


# ----------------------------------------------------------------------------- slide scores from per-tile features
SLIDE_DIRS = {"TCGA-BLCA": S / "TCGA-BLCA-frozen" / "features_none", "TCGA-KIRC": S / "TCGA-KIRC" / "features_none",
              "CPTAC-LUAD": S / "CPTAC-LUAD" / "features_none", "HTMCP-CC": S / "HTMCP-CC" / "features_none"}


def patient_of(cohort):
    if cohort == "CPTAC-LUAD":
        smap = pd.read_csv(S / "CPTAC-LUAD" / "slide_map.csv").set_index("slide_id").PatientID
        return lambda s: smap.get(s)
    if cohort == "HTMCP-CC":
        return lambda s: s[:17]
    return lambda s: s[:12]


def slide_scores(cohort, T):
    """Per slide: mean over tiles of cos(tile, c) - cos(tile, reference) for each concept, the controls, the share of tiles where
    the concept beats the reference, and the mean normalised tile vector (text-aligned slide mean, for the ridge comparator)."""
    cache = OUT / f"slide_scores_{cohort}.csv"
    if cache.exists():
        return pd.read_csv(cache, index_col=0), np.load(OUT / f"slide_textmean_{cohort}.npy")
    d = SLIDE_DIRS[cohort]
    order = pd.read_csv(d / "slide_order_keep.csv").slide_id.astype(str).tolist()
    if cohort == "TCGA-BLCA":
        order = [s for s in order if s[13:15] == "01"]                    # tumour frozen slides only, as run 17
    if SMOKE:
        order = order[:40]
    files = {Path(f).stem: f for f in glob.glob(str(d / "features" / "keep" / "*.h5"))}
    pid = patient_of(cohort)
    rows, means = [], []
    for s in order:
        if s not in files or pid(s) is None:
            continue
        with h5py.File(files[s]) as h:
            F = h["features"][:].astype(np.float32)
        F /= np.clip(np.linalg.norm(F, axis=1, keepdims=True), 1e-8, None)      # stored fp16: renormalise
        cos = {k: F @ v for k, v in T.items()}
        r = {"slide": s, "patient": pid(s), "n_tiles": len(F)}
        for c in CONCEPTS:
            r[c] = float((cos[c] - cos["reference"]).mean())
            r[c + "_share"] = float((cos[c] > cos["reference"]).mean())
        r["nonsense"] = float(cos["nonsense"].mean())                     # NOT minus the reference
        r["ref_only"] = float(-cos["reference"].mean())                   # "not tumour cells"
        rows.append(r); means.append(F.mean(0))
    df = pd.DataFrame(rows).set_index("slide")
    safe_io.write_csv(df, cache, index=True)
    np.save(OUT / f"slide_textmean_{cohort}.npy", np.array(means))
    return df, np.array(means)


# ----------------------------------------------------------------------------- RNA
def genes(cohort):
    if cohort == "TCGA-BLCA":
        return CD.from_manifest(S / "TCGA-BLCA-star" / "blca_star_manifest.json", S / "TCGA-BLCA-star" / "raw" / "Gene_Expression_Quantification")
    if cohort == "TCGA-KIRC":
        K = S / "TCGA-KIRC"; return CD.from_manifest(K / "kirc_manifest.json", K / "raw" / "Gene_Expression_Quantification")
    if cohort == "CPTAC-LUAD":
        import cptac_replication as CR
        D = S / "CPTAC-LUAD"
        return CD.from_manifest(D / "raw" / "manifest.json", D / "raw" / "Gene_Expression_Quantification", CR.tumour_file_names())
    D = S / "HTMCP-CC"; return CD.from_manifest(D / "raw" / "manifest.json", D / "raw" / "Gene_Expression_Quantification")


def rna_scores(g):
    r = g.rank(axis=1, pct=True)
    return pd.DataFrame({n: r[[x for x in gs if x in g.columns]].mean(axis=1).rank(pct=True) for n, gs in MARKERS.items()}, index=g.index)


# ----------------------------------------------------------------------------- statistics
def rho(a, b):
    return spearmanr(a, b).correlation


def boot_index(clusters):
    """NB resamples of row indices; whole clusters resampled when there are >= 10 of them, else rows."""
    u = np.unique(clusters)
    idx = [np.where(clusters == c)[0] for c in u]
    for _ in range(NB):
        pick = RNG.integers(0, len(u), len(u))
        yield np.concatenate([idx[i] for i in pick])


def within_hospital(x, y, hosp):
    rs, ns = [], []
    for h in np.unique(hosp):
        m = hosp == h
        if m.sum() >= 10:
            rs.append(rho(x[m], y[m])); ns.append(m.sum())
    return (float(np.average(rs, weights=ns)), len(rs)) if rs else (np.nan, 0)


def partial_rho(x, y, z):
    """Spearman partial correlation of x and y given z (ranks, residualised)."""
    rx, ry, rz = (pd.Series(v).rank().values for v in (x, y, z))
    res = lambda a: a - np.polyval(np.polyfit(rz, a, 1), rz)
    return float(np.corrcoef(res(rx), res(ry))[0, 1])


def cochran(rhos, ses):
    z = np.arctanh(np.asarray(rhos)); w = 1 / np.asarray(ses) ** 2
    zbar = (w * z).sum() / w.sum(); Q = float((w * (z - zbar) ** 2).sum()); k = len(z)
    I2 = max(0.0, (Q - (k - 1)) / Q) if Q > 0 else 0.0
    tau2 = max(0.0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))
    return Q, I2, float(np.sqrt(tau2))


def ridge_transfer(data, feat_key, targets):
    """Ridge on standardised features, alpha by inner 5-fold CV, trained on one whole cohort, applied to each other cohort."""
    from sklearn.linear_model import RidgeCV
    from sklearn.model_selection import KFold
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    rows = []
    for t in targets:
        for a, A in data.items():
            m = make_pipeline(StandardScaler(), RidgeCV(alphas=[0.1, 1, 10, 100, 1000], cv=KFold(5, shuffle=True, random_state=0)))
            m.fit(A[feat_key], A["rna"][t].values)
            for b, B in data.items():
                if b != a:
                    rows.append({"feature": feat_key, "target": t, "train": a, "test": b, "alpha": float(m[-1].alpha_),
                                 "rho": rho(m.predict(B[feat_key]), B["rna"][t].values)})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- main
def main():
    T = text_embeddings()
    print("text cosines (concept vs reference):", {k: round(float(T[k] @ T["reference"]), 3) for k in T}, flush=True)
    pur = pd.read_csv(S / "purity" / "abs_tables.txt", sep="\t")
    pur = pur[(pur["call status"] == "called") & pur.array.str.endswith("-01")].assign(patient=lambda d: d.array.str[:12])
    pur = pur.drop_duplicates("patient").set_index("patient").purity
    bb_all = {}
    data = {}
    for c in SLIDE_DIRS:
        sc, tm = slide_scores(c, T)
        bb = pd.read_csv(SLIDE_DIRS[c] / "slide_order_keep.csv").slide_id.astype(str).tolist()
        E = np.load(SLIDE_DIRS[c] / "slide_embeddings_keep_backbone.npy")
        bbdf = pd.DataFrame(E, index=bb).loc[sc.index]
        # one patient = mean over that patient's slides (run 17)
        tmdf = pd.DataFrame(tm, index=sc.index)
        P = sc.drop(columns=["n_tiles"]).groupby("patient").mean()
        Pt = tmdf.groupby(sc.patient.values).mean(); Pb = bbdf.groupby(sc.patient.values).mean()
        R = rna_scores(genes(c))
        ids = sorted(set(P.index) & set(R.index))
        hosp = np.array([p[5:7] for p in ids]) if c.startswith("TCGA") else np.array(ids)
        clusters = hosp if len(np.unique(hosp)) >= 10 else np.array(ids)
        data[c] = {"ids": ids, "slide": P.loc[ids], "rna": R.loc[ids], "hosp": hosp, "clusters": clusters,
                   "textmean": Pt.loc[ids].values, "backbone": Pb.loc[ids].values,
                   "purity": pur.reindex(ids).values if c.startswith("TCGA") else None}
        print(f"{c}: {len(ids)} patients; {len(np.unique(clusters))} bootstrap clusters "
              f"({'hospitals' if clusters is hosp and c.startswith('TCGA') else 'patients'})", flush=True)

    # per cohort x score cells, with bootstrap
    cells, paired = [], []
    alpha_b = 0.05 / 12
    for c, D in data.items():
        X, Rn = D["slide"], D["rna"]
        boots = list(boot_index(D["clusters"]))
        for xs in CONCEPTS + ["nonsense", "ref_only"] + [k + "_share" for k in CONCEPTS]:
            for t in CONCEPTS:
                x, y = X[xs].values, Rn[t].values
                bs = np.array([rho(x[i], y[i]) for i in boots])
                wh, nh = within_hospital(x, y, D["hosp"]) if c.startswith("TCGA") else (np.nan, 0)
                pr = np.nan
                if D["purity"] is not None:
                    ok = ~np.isnan(D["purity"])
                    pr = partial_rho(x[ok], y[ok], D["purity"][ok])
                cells.append({"cohort": c, "score": xs, "rna": t, "n": len(x), "rho": rho(x, y),
                              "lo": np.nanpercentile(bs, 2.5), "hi": np.nanpercentile(bs, 97.5),
                              "lo_bonf": np.nanpercentile(bs, 100 * alpha_b / 2), "hi_bonf": np.nanpercentile(bs, 100 * (1 - alpha_b / 2)),
                              "se_z": float(np.nanstd(np.arctanh(np.clip(bs, -0.999, 0.999)))),
                              "within_hosp_rho": wh, "n_hosp_ge10": nh, "partial_rho_purity": pr})
        for k in CONCEPTS:          # paired bootstrap: concept minus reference-only, on the concept's own target
            x, r0, y = X[k].values, X["ref_only"].values, Rn[k].values
            d = np.array([rho(x[i], y[i]) - rho(r0[i], y[i]) for i in boots])
            paired.append({"cohort": c, "concept": k, "diff": rho(x, y) - rho(r0, y), "lo": np.nanpercentile(d, 2.5), "hi": np.nanpercentile(d, 97.5)})
    cells = pd.DataFrame(cells); paired = pd.DataFrame(paired)
    safe_io.write_csv(cells, OUT / "cells.csv"); safe_io.write_csv(paired, OUT / "paired_vs_ref_only.csv")

    # rules
    get = lambda c, s, t, col="rho": float(cells[(cells.cohort == c) & (cells.score == s) & (cells.rna == t)][col].iloc[0])
    nons = cells[cells.score == "nonsense"]
    R0 = bool(((nons.lo_bonf <= 0.10) & (nons.hi_bonf >= -0.10)).all())
    verdicts = []
    for cohorts, label in ((list(data), "all4"), (FFPE, "ffpe3")):
        need = len(cohorts) - 1
        for k in CONCEPTS:
            rs = [get(c, k, k) for c in cohorts]; los = [get(c, k, k, "lo") for c in cohorts]
            R1 = all(r > 0 for r in rs) and sum(l > 0.10 for l in los) >= need
            if k in OTHER:
                own = [get(c, k, k) > get(c, k, OTHER[k]) for c in cohorts]
            else:
                own = [all(get(c, k, k) > get(c, k, o) for o in OTHER) for c in cohorts]
            beat = [float(paired[(paired.cohort == c) & (paired.concept == k)].lo.iloc[0]) > 0 for c in cohorts]
            R3 = sum(a and b for a, b in zip(own, beat)) >= need
            Q, I2, tau = cochran(rs, [get(c, k, k, "se_z") for c in cohorts])
            R2 = I2 < 0.5
            v = "usable" if R0 and R1 and R2 and R3 else ("signal, not portable" if R0 and R1 and R3 else "not usable")
            verdicts.append({"set": label, "concept": k, "R0": R0, "R1": R1, "R2": R2, "R3": R3, "verdict": v,
                             "rhos": "; ".join(f"{c}={r:.3f}" for c, r in zip(cohorts, rs)), "range": max(rs) - min(rs),
                             "Q": Q, "I2": I2, "tau": tau, "own_gt_other": sum(own), "beats_ref_only": sum(beat)})
    verdicts = pd.DataFrame(verdicts)
    safe_io.write_csv(verdicts, OUT / "verdicts.csv")

    # learned comparator
    rd = pd.concat([ridge_transfer(data, f, CONCEPTS) for f in ("backbone", "textmean")])
    safe_io.write_csv(rd, OUT / "ridge_transfer.csv")
    comp = []
    for f in ("backbone", "textmean"):
        for k in CONCEPTS:
            better = 0
            for c in data:
                tr = rd[(rd.feature == f) & (rd.target == k) & (rd.test == c)].rho.mean()
                zs = get(c, k, k)
                better += (tr - zs) >= 0.10
                comp.append({"feature": f, "concept": k, "cohort": c, "ridge_transfer_mean": tr, "zero_shot": zs})
            comp.append({"feature": f, "concept": k, "cohort": "COUNT ridge >= zero-shot + 0.10", "ridge_transfer_mean": better, "zero_shot": np.nan})
    safe_io.write_csv(pd.DataFrame(comp), OUT / "ridge_vs_zero_shot.csv")

    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
    print("\nR0 (nonsense control):", R0)
    print(nons[["cohort", "rna", "rho", "lo_bonf", "hi_bonf"]].round(3).to_string(index=False))
    print("\nOwn-target cells:")
    print(cells[cells.score == cells.rna][["cohort", "score", "n", "rho", "lo", "hi", "within_hosp_rho", "partial_rho_purity"]].round(3).to_string(index=False))
    print("\nReference-only control:")
    print(cells[cells.score == "ref_only"][["cohort", "rna", "rho", "lo", "hi"]].round(3).to_string(index=False))
    print("\nPaired concept - ref_only:"); print(paired.round(3).to_string(index=False))
    print("\nVerdicts:"); print(verdicts.round(3).to_string(index=False))
    print("\nRidge vs zero-shot:"); print(pd.DataFrame(comp).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
