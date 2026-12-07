"""CoMM (fusion, comm_port.py) against our alignment, on the same patients, features and tests as Results 3 and 5.

Part 1, prognostic signal (primary: CoMM is a fusion method, its output is one patient vector). Same Cox benchmark as
survival_crosscohort.py (clinical vs clinical + 10 PCs of an embedding, 5 folds x 5 repeats, random-embedding control). For each pair:
  aligned  : our mean of the two direct-contrastive embeddings (survival_crosscohort.aligned_mean)
  concat   : PCA-64 of each modality, concatenated (no learning)
  comm     : CoMM fused vector
All three are fitted on all patients without outcomes. Pairs: TCGA-BLCA gene + frozen slide, gene + diagnostic slide (hospital-centered,
377 patients); HTMCP-CC gene + slide; CPTAC-LUAD gene + slide.
Part 2, cross-modal retrieval (secondary): CoMM's single-modality views (gene alone, slide alone) vs our direct contrastive, trained per
fold; TCGA gene<->frozen slide (pools of 20 / 76) and CPTAC-LUAD gene<->slide (pools of 20 / whole fold), 5 folds x 5 seeds.

Rules, fixed before running:
  survival: CoMM beats our aligned vector if its C-index gain exceeds ours by >= 0.02, positive in >= 80% of folds (per pair); and, as in
            Result 5, an embedding adds prognostic signal if it beats the random control by >= 0.02 in >= 80% of folds.
  retrieval: CoMM beats direct if mean top-5 gain >= 0.03, positive in >= 80% of folds (pool 20), as for SOTAlign / TEMI.

Usage: python comm_run.py <out dir>   (env as survival_crosscohort.py, plus SAGE_CPTAC=<CPTAC-LUAD dir>, SAGE_CPTAC_CLIN=<clinical csv>)
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alignment_utils as A
import comm_port as CM
import cptac_replication as CP
import crosscohort_utils as CC
import htmcp_loaders as HL
import htmcp_replication as HR
import region_match_tcga as RM
import safe_io
import survival_crosscohort as SV
import tcga_preproc_check as TP
import tuning_utils as TU

CPTAC = Path(os.environ.get("SAGE_CPTAC", str(Path.home() / "scratch/CPTAC-LUAD")))
CPTAC_CLIN = os.environ.get("SAGE_CPTAC_CLIN", str(Path.home() / "scratch/crosscohort/cptac/cptac_clinical.csv"))


def comm_fused(xa, xb, seed=0):
    ra, rb = A.Reducer(64, 2000).fit(xa), A.Reducer(64, None).fit(xb)
    return CM.fused(CM.train_comm([ra.transform(xa), rb.transform(xb)], seed=seed), [ra.transform(xa), rb.transform(xb)])


def concat(xa, xb):
    ra, rb = A.Reducer(64, 2000).fit(xa), A.Reducer(64, None).fit(xb)
    return np.hstack([ra.transform(xa), rb.transform(xb)])


def three(xa, xb, tag):
    return {f"aligned_{tag}": SV.aligned_mean(xa, xb), f"concat_{tag}": concat(xa, xb), f"comm_{tag}": comm_fused(xa, xb)}


def tcga_data():
    c = pd.read_csv(TP.CBIO_DIR / "data_clinical_patient.txt", sep="\t", comment="#").set_index("PATIENT_ID")
    clin = pd.DataFrame({
        "age": pd.to_numeric(c["AGE"], errors="coerce"),
        "stage": c["AJCC_PATHOLOGIC_TUMOR_STAGE"].astype(str).str.strip().map({"Stage I": 1, "Stage II": 2, "Stage III": 3, "Stage IV": 4}),
        "high_grade": (c["GRADE"] == "High Grade").astype(float),
        "male": (c["SEX"].astype(str).str.lower() == "male").astype(float),
        "time": pd.to_numeric(c["OS_MONTHS"], errors="coerce"),
        "event": c["OS_STATUS"].astype(str).str.startswith("1").astype(float)})
    gene, dx = TP.load_gene(True), TP.load_slide("keep_backbone")
    fz, _, _ = RM.frozen_table(SV.FROZEN, "keep_backbone")
    ids = sorted(set(gene.index) & set(dx.index) & set(fz.index) & set(clin.dropna(subset=["time"]).index))
    clin = clin.loc[ids]
    clin[["age", "stage"]] = clin[["age", "stage"]].fillna(clin[["age", "stage"]].median())
    sites = np.array([p[5:7] for p in ids])
    G, D, F = (TU.site_center(x.loc[ids].to_numpy(np.float64), sites) for x in (gene, dx, fz))
    return clin, G, D, F


def htmcp_data(out):
    cl = HL.load_clinical(out / "htmcp_clinical.csv")
    clin = pd.DataFrame({"age": cl["age_years"],
                         "stage": cl["figo_stage"].astype(str).str.extract(r"Stage (IV|III|II|I)")[0].map({"I": 1, "II": 2, "III": 3, "IV": 4}),
                         "grade": cl["tumor_grade"].astype(str).str.extract(r"G(\d)")[0].astype(float),
                         "time": cl["time_days"], "event": cl["event"]})
    gene, slide = HL.load_gene(SV.HTMCP_RAW), HR.slide_table(SV.HTMCP_FEAT, "keep_backbone", 17)
    ids = [p for p in sorted(set(gene.index) & set(slide.index) & set(clin.dropna(subset=["time"]).index)) if clin.loc[p, "time"] > 0]
    clin = clin.loc[ids]
    clin[["age", "stage", "grade"]] = clin[["age", "stage", "grade"]].fillna(clin[["age", "stage", "grade"]].median())
    return clin, gene.loc[ids].to_numpy(np.float64), slide.loc[ids].to_numpy(np.float64)


def cptac_data():
    keep_files = CP.tumour_file_names()
    base = HL.manifest
    HL.manifest = lambda r: base(r).pipe(lambda m: m[m.file.map(lambda p: Path(p).name in keep_files)])
    gene = HL.load_gene(CPTAC / "raw")
    HL.manifest = base
    smap = pd.read_csv(CPTAC / "slide_map.csv").set_index("slide_id").PatientID
    feat = CPTAC / "features_none"
    E = np.load(feat / "slide_embeddings_keep_backbone.npy")
    order = pd.read_csv(feat / "slide_order_keep.csv")["slide_id"].tolist()
    slide = pd.DataFrame(E, index=[smap[s] for s in order]).groupby(level=0).mean()
    clin = pd.read_csv(CPTAC_CLIN, index_col=0)
    ids = [p for p in sorted(set(gene.index) & set(slide.index) & set(clin.dropna(subset=["time"]).index)) if clin.loc[p, "time"] > 0]
    c = clin.loc[ids, ["age", "stage", "time", "event"]].copy()
    c[["age", "stage"]] = c[["age", "stage"]].fillna(c[["age", "stage"]].median())
    return c, gene.loc[ids].to_numpy(np.float64), slide.loc[ids].to_numpy(np.float64)


def retrieval(xa, xb, pools, meta, seeds=(0, 1, 2, 3, 4)):
    rows = []
    for seed in seeds:
        for fold, (tr, te) in enumerate(A.make_splits(np.arange(len(xa)), np.zeros(len(xa)), "random", 5, seed=seed)):
            ra, rb = A.Reducer(64, 2000).fit(xa[tr]), A.Reducer(64, None).fit(xb[tr])
            a_tr, a_te, b_tr, b_te = ra.transform(xa[tr]), ra.transform(xa[te]), rb.transform(xb[tr]), rb.transform(xb[te])
            za, zb = CM.single_views(CM.train_comm([a_tr, b_tr], seed=seed), [a_te, b_te])
            for m, S in (("direct", CC.similarity(a_tr, b_tr, a_te, b_te, "direct", seed)), ("comm", za @ zb.T)):
                for p in pools:
                    rows.append(dict(meta, scheme="random", seed=seed, fold=fold, method=m, **CC.pooled_top5(S, p if p else len(te), seed=seed)))
        print(f"  retrieval {meta['pair']} seed {seed}: done", flush=True)
    return pd.DataFrame(rows)


def main():
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    surv = []
    clin, G, D, F = tcga_data()
    print(f"TCGA-BLCA: {len(clin)} patients, {int(clin.event.sum())} deaths", flush=True)
    surv.append(SV.run(clin, {**three(G, F, "gene_frozen"), **three(G, D, "gene_DX")}, "TCGA-BLCA", "time", "event"))
    safe_io.write_csv(pd.concat(surv, ignore_index=True), out / "comm_survival_folds.csv", index=False)
    ret = [retrieval(G, F, (20, 76), dict(cohort="TCGA-BLCA", pair="gene|slide_frozen"))]
    safe_io.write_csv(pd.concat(ret, ignore_index=True), out / "comm_retrieval_folds.csv", index=False)
    clin_h, Gh, Sh = htmcp_data(out)
    print(f"HTMCP-CC: {len(clin_h)} patients, {int(clin_h.event.sum())} deaths", flush=True)
    surv.append(SV.run(clin_h, three(Gh, Sh, "gene_slide"), "HTMCP-CC", "time", "event"))
    safe_io.write_csv(pd.concat(surv, ignore_index=True), out / "comm_survival_folds.csv", index=False)
    clin_c, Gc, Sc = cptac_data()
    print(f"CPTAC-LUAD: {len(clin_c)} patients, {int(clin_c.event.sum())} deaths", flush=True)
    surv.append(SV.run(clin_c, three(Gc, Sc, "gene_slide"), "CPTAC-LUAD", "time", "event"))
    surv = pd.concat(surv, ignore_index=True)
    safe_io.write_csv(surv, out / "comm_survival_folds.csv", index=False)
    ret.append(retrieval(Gc, Sc, (20, None), dict(cohort="CPTAC-LUAD", pair="gene|slide")))
    ret = pd.concat(ret, ignore_index=True)
    ret["pool"] = ret["pool"].where(ret["pool"] == 20, "large")
    safe_io.write_csv(ret, out / "comm_retrieval_folds.csv", index=False)

    rows = []
    for coh, r in surv.groupby("cohort"):
        g = r.set_index(["rep", "fold", "embedding"]).gain.unstack()
        for e in g.columns:
            if e == "random_control":
                continue
            v = g[e] - g["random_control"]
            row = dict(cohort=coh, embedding=e, plus_embedding=round(r[r.embedding == e].clinical_plus_embedding.mean(), 3),
                       clinical=round(r.clinical.mean(), 3), gain_vs_random=round(v.mean(), 3), share_vs_random=round((v > 0).mean(), 2),
                       adds_signal=bool(v.mean() >= 0.02 and (v > 0).mean() >= 0.8))
            if e.startswith("comm_"):
                d = g[e] - g["aligned_" + e[5:]]
                row.update(comm_minus_aligned=round(d.mean(), 3), share_comm_better=round((d > 0).mean(), 2),
                           comm_beats_aligned=bool(d.mean() >= 0.02 and (d > 0).mean() >= 0.8))
            rows.append(row)
    summ = pd.DataFrame(rows)
    safe_io.write_csv(summ, out / "comm_survival_summary.csv", index=False)
    print(summ.to_string(index=False))
    rs = ret.groupby(["cohort", "pair", "method", "pool"])[["top5", "lift"]].mean().round(3).reset_index()
    safe_io.write_csv(rs, out / "comm_retrieval_summary.csv", index=False)
    print(rs.to_string(index=False))
    for (coh, pair), r in ret.groupby(["cohort", "pair"]):
        print(coh, pair)
        print(CC.verdict(CC.paired_gain(r, "method", "comm", "direct", keys=("seed", "fold", "pool"))).to_string(index=False))


if __name__ == "__main__":
    main()
