"""Prognostic signal for the cross-cohort plan (a collaborator's criterion: alignment metrics plus prognostic signal).

Cross-validated Cox C-index of clinical covariates alone vs clinical + the first 10 principal components of an embedding
(chimera_utils.cox_benchmark: PCA and scaling fitted on the training patients; ridge penalty 1.0; 5 folds x 5 repeats).
Every embedding is compared against a random Gaussian embedding of the same size (random-branch control), because adding any
10 columns can move the C-index a little.

TCGA-BLCA (overall survival; clinical = age, stage, high grade, sex, as in notebook 09): the 380 region-match patients.
  Embeddings: gene expression, DX slide, frozen slide (KEEP backbone, hospital-centered), and the aligned gene<->slide vector for
  DX and for frozen (mean of the two 64-d direct-contrastive embeddings; alignment fitted on all patients without outcomes).
HTMCP-CC (overall survival; clinical = age, FIGO stage I-IV, grade): patients with RNA, slide and survival.
  Embeddings: gene expression, slide (KEEP backbone), methylation, aligned gene<->slide vector.

Rule, fixed before running: an embedding adds prognostic signal if its mean C-index gain over clinical exceeds the random control's
gain by >= 0.02 and is positive in >= 80% of folds. Frozen vs DX: the paired difference of their gains, reported, no pass rule.

Usage: python survival_crosscohort.py <out dir>
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alignment_utils as A
import chimera_utils as CH
import htmcp_loaders as HL
import htmcp_replication as HR
import region_match_tcga as RM
import safe_io
import tcga_preproc_check as TP
import tuning_utils as TU

FROZEN = Path(os.environ.get("SAGE_FROZEN", "/path/to/scratch/TCGA-BLCA/svs_frozen_features/features_none"))
HTMCP_RAW = Path(os.environ.get("SAGE_HTMCP_RAW", "/path/to/scratch/HTMCP-CC/raw"))
HTMCP_FEAT = Path(os.environ.get("SAGE_HTMCP_FEAT", "/path/to/scratch/HTMCP-CC/features_none"))


def aligned_mean(xa, xb, seed=0):
    """Mean of the two 64-d direct-contrastive embeddings, fitted on all patients (unsupervised, no outcome)."""
    ra, rb = A.Reducer(64, 2000).fit(xa), A.Reducer(64, None).fit(xb)
    ha, hb = A.train_direct(ra.transform(xa), rb.transform(xb), dim=64, seed=seed)
    return 0.5 * (A.embed(ha, ra.transform(xa)) + A.embed(hb, rb.transform(xb)))


def run(clin, embs, cohort, time_col, event_col):
    rows = []
    rng = np.random.default_rng(0)
    embs = dict(embs, random_control=rng.normal(size=(len(clin), 64)))
    for name, E in embs.items():
        B = CH.cox_benchmark(clin, np.asarray(E, float), time_col, event_col, k_pcs=10, penalizer=1.0, n_splits=5, n_rep=5)
        B["gain"] = B.clinical_plus_embedding - B.clinical
        rows.append(B.assign(cohort=cohort, embedding=name))
        print(f"  {cohort} {name}: clinical {B.clinical.mean():.3f}, + embedding {B.clinical_plus_embedding.mean():.3f}, "
              f"gain {B.gain.mean():+.3f} (positive in {(B.gain > 0).mean():.0%})", flush=True)
    return pd.concat(rows, ignore_index=True)


def tcga():
    c = pd.read_csv(TP.CBIO_DIR / "data_clinical_patient.txt", sep="\t", comment="#").set_index("PATIENT_ID")
    clin = pd.DataFrame({
        "age": pd.to_numeric(c["AGE"], errors="coerce"),
        "stage": c["AJCC_PATHOLOGIC_TUMOR_STAGE"].astype(str).str.strip().map({"Stage I": 1, "Stage II": 2, "Stage III": 3, "Stage IV": 4}),
        "high_grade": (c["GRADE"] == "High Grade").astype(float),
        "male": (c["SEX"].astype(str).str.lower() == "male").astype(float),
        "time": pd.to_numeric(c["OS_MONTHS"], errors="coerce"),
        "event": c["OS_STATUS"].astype(str).str.startswith("1").astype(float)})
    gene = TP.load_gene(True)
    dx = TP.load_slide("keep_backbone")
    fz, _, _ = RM.frozen_table(FROZEN, "keep_backbone")
    ids = sorted(set(gene.index) & set(dx.index) & set(fz.index) & set(clin.dropna(subset=["time"]).index))
    clin = clin.loc[ids]
    clin[["age", "stage"]] = clin[["age", "stage"]].fillna(clin[["age", "stage"]].median())
    sites = np.array([p[5:7] for p in ids])
    G = TU.site_center(gene.loc[ids].to_numpy(np.float64), sites)
    D = TU.site_center(dx.loc[ids].to_numpy(np.float64), sites)
    F = TU.site_center(fz.loc[ids].to_numpy(np.float64), sites)
    print(f"TCGA-BLCA: {len(ids)} patients, {int(clin.event.sum())} deaths", flush=True)
    embs = {"gene": G, "slide_DX": D, "slide_frozen": F, "aligned_gene_DX": aligned_mean(G, D), "aligned_gene_frozen": aligned_mean(G, F)}
    return run(clin, embs, "TCGA-BLCA", "time", "event")


def htmcp(out):
    cl = HL.load_clinical(out / "htmcp_clinical.csv")
    stage_num = cl["figo_stage"].astype(str).str.extract(r"Stage (IV|III|II|I)")[0].map({"I": 1, "II": 2, "III": 3, "IV": 4})
    grade = cl["tumor_grade"].astype(str).str.extract(r"G(\d)")[0].astype(float)
    clin = pd.DataFrame({"age": cl["age_years"], "stage": stage_num, "grade": grade, "time": cl["time_days"], "event": cl["event"]})
    gene, meth = HL.load_gene(HTMCP_RAW), HL.load_methylation(HTMCP_RAW)
    slide = HR.slide_table(HTMCP_FEAT, "keep_backbone", 17)
    ids = sorted(set(gene.index) & set(slide.index) & set(clin.dropna(subset=["time"]).index))
    ids = [p for p in ids if clin.loc[p, "time"] > 0]
    clin = clin.loc[ids]
    clin[["age", "stage", "grade"]] = clin[["age", "stage", "grade"]].fillna(clin[["age", "stage", "grade"]].median())
    G, S = gene.loc[ids].to_numpy(np.float64), slide.loc[ids].to_numpy(np.float64)
    print(f"HTMCP-CC: {len(ids)} patients, {int(clin.event.sum())} deaths", flush=True)
    res = run(clin, {"gene": G, "slide": S, "aligned_gene_slide": aligned_mean(G, S)}, "HTMCP-CC", "time", "event")
    mids = [p for p in ids if p in meth.index]
    print(f"HTMCP-CC methylation subset: {len(mids)} patients", flush=True)
    res_m = run(clin.loc[mids], {"meth": meth.loc[mids].to_numpy(np.float64)}, "HTMCP-CC (meth subset)", "time", "event")
    return pd.concat([res, res_m], ignore_index=True)


def main():
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    res = pd.concat([tcga(), htmcp(out)], ignore_index=True)
    safe_io.write_csv(res, out / "survival_folds.csv", index=False)
    summ = []
    for coh, r in res.groupby("cohort"):
        ctrl = r[r.embedding == "random_control"].set_index(["rep", "fold"]).gain
        for name, g in r.groupby("embedding"):
            g = g.set_index(["rep", "fold"])
            vs = (g.gain - ctrl).dropna() if name != "random_control" else pd.Series(dtype=float)
            summ.append(dict(cohort=coh, embedding=name, clinical=round(g.clinical.mean(), 3), plus_embedding=round(g.clinical_plus_embedding.mean(), 3),
                             gain=round(g.gain.mean(), 3), gain_vs_random=round(vs.mean(), 3) if len(vs) else np.nan,
                             share_pos_vs_random=round((vs > 0).mean(), 2) if len(vs) else np.nan,
                             passes=bool(len(vs) and vs.mean() >= 0.02 and (vs > 0).mean() >= 0.8)))
    summ = pd.DataFrame(summ)
    t = res[res.cohort == "TCGA-BLCA"].set_index(["rep", "fold", "embedding"]).gain.unstack()
    for a, b in (("slide_frozen", "slide_DX"), ("aligned_gene_frozen", "aligned_gene_DX")):
        d = (t[a] - t[b]).dropna()
        print(f"TCGA {a} minus {b}: C-index gain difference {d.mean():+.3f} (positive in {(d > 0).mean():.0%} of folds)")
    safe_io.write_csv(summ, out / "survival_summary.csv", index=False)
    print(summ.to_string(index=False))


if __name__ == "__main__":
    main()
