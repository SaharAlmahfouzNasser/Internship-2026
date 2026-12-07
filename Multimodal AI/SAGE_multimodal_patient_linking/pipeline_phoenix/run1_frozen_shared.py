"""Run 1 (Nov 25): does the gene-hub shared space improve when its slide is the frozen section instead of the diagnostic one?
Covers the parts of notebooks 07 (retrieval), 17 (patient graph, missing modalities) and 09 (survival) that depend on the slide.

Two arms on the SAME patients and folds; only the slide changes (KEEP backbone): slide_DX, slide_frozen. A patient's slide is used only
if both types exist, so a missing slide cannot differ between arms. Hub gene; spokes slide, methylation, miRNA, RPPA; hospital centering;
PCA 64; 64-d; 300 epochs (joint_space_utils.CFG). The projection into text and the neural survival grid of 07 / 09 are NOT repeated.

Rules, fixed before running:
  R1 retrieval: mean top-5 over the four slide pairs (pool 20) is >= 0.03 higher with frozen, in >= 80% of folds, random AND held-out hospitals
  R2 survival:  mean aligned vector (frozen) beats the random control by >= 0.02 C-index, positive in >= 80% of folds, and the same for
                frozen minus omics-only (the slide must add something to the omics). Alignment fitted on all patients without outcomes, as 3b
  R3 graph:     'all available' graph with frozen recovers >= 2 more of the features than with DX, same-hospital ratio <= 1.5 (descriptive)
Missing modalities (descriptive): slide alone vs the full vector, per arm.

Usage: python run1_frozen_shared.py <out dir> [--smoke]
"""
import os
import pickle
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alignment_utils as A
import comm_run as CR
import crosscohort_utils as CC
import graph_diag_utils as GD
import joint_space_utils as J
import omics_loaders as OL
import region_match_tcga as RM
import safe_io
import survival_crosscohort as SV
import tcga_preproc_check as TP

MIRNA = os.environ.get("SAGE_TCGA_MIRNA", "/path/to/scratch/ice_import/omics_retrain/mirna_log1p_matrix.csv")
HUB, SPOKES, OMICS = "gene", ["slide", "meth", "mirna", "rppa"], ["gene", "meth", "mirna", "rppa"]
MODS5 = [HUB] + SPOKES
TOP_VAR = {"gene": 2000, "meth": 2000}                 # as notebooks 07, 09 and 17
KEY = ["mut: FGFR3", "mut: RB1", "cna: E2F3 amplification", "cna: CDKN2A deletion", "clin: papillary", "immune/stromal: high"]


def load():
    gene, dx = TP.load_gene(True), TP.load_slide("keep_backbone")
    fz, _, _ = RM.frozen_table(SV.FROZEN, "keep_backbone")
    both = sorted(set(dx.index) & set(fz.index))
    mirna = pd.read_csv(MIRNA, index_col=0).rename(index=lambda s: s[:12])
    mods = {"gene": gene, "meth": OL.load_methylation(TP.CBIO_DIR), "mirna": mirna[~mirna.index.duplicated()], "rppa": OL.load_rppa(TP.CBIO_DIR)}
    clin = pd.read_csv(TP.CBIO_DIR / "data_clinical_patient.txt", sep="\t", comment="#", low_memory=False).set_index("PATIENT_ID")
    ids = list(clin.index)
    sites = np.array([p[5:7] for p in ids])
    arms = {}
    for arm, s in (("slide_DX", dx), ("slide_frozen", fz)):
        arr, mask = J.stack_modalities(dict(mods, slide=s.loc[both]), ids)
        arms[arm] = (J.center_by_site(arr, mask, sites), mask)
    print(f"{len(ids)} patients, {len(set(sites))} hospitals; modalities {({m: int(v.sum()) for m, v in arms['slide_DX'][1].items()})}", flush=True)
    return ids, sites, arms, clin, gene


def features(ids, clin, gene):
    """The explicit features of notebook 17 Step 2."""
    def binary(s, pos, neg):
        out = pd.Series(np.nan, index=s.index)
        out[s.isin(pos)], out[s.isin(neg)] = 1.0, 0.0
        return out
    drivers = ["TP53", "ARID1A", "KDM6A", "PIK3CA", "KMT2D", "KMT2C", "RB1", "EP300", "FGFR3", "STAG2", "ERBB2", "ELF3", "CREBBP", "ATM", "NFE2L2",
               "TSC1", "ERCC2", "CDKN1A", "RXRA", "FBXW7", "ERBB3", "FOXQ1", "TXNIP", "RHOB", "CTCF", "ZFP36L1", "KRAS", "HRAS", "PTEN", "BRCA2",
               "FAT1", "SF3B1", "ARID2", "CUL3", "KEAP1", "NF1", "ASXL2", "CDKN2A"]
    f, mut, cna = {}, OL.load_mutations(TP.CBIO_DIR, min_frac=0.03).reindex(ids), OL.load_cna(TP.CBIO_DIR)
    for g in drivers:
        if g in mut.columns:
            f[f"mut: {g}"] = mut[g]
    for g, k in [("CDKN2A", "del"), ("RB1", "del"), ("PTEN", "del"), ("CCND1", "amp"), ("E2F3", "amp"), ("PPARG", "amp"), ("MDM2", "amp"),
                 ("EGFR", "amp"), ("ERBB2", "amp"), ("MYC", "amp")]:
        if g in cna.columns:
            v = cna[g].reindex(ids)
            f[f"cna: {g} {'deletion' if k == 'del' else 'amplification'}"] = ((v <= -1.5) if k == "del" else (v >= 1.5)).astype(float).where(v.notna())
    stage, pt, nn = (clin[c].astype(str).str.strip() for c in ("AJCC_PATHOLOGIC_TUMOR_STAGE", "AJCC_TUMOR_PATHOLOGIC_PT", "AJCC_NODES_PATHOLOGIC_PN"))
    f["clin: papillary"] = binary(clin["HISTOLOGICAL_SUBTYPE"], ["Papillary"], ["Non-Papillary"])
    f["clin: stage III-IV"] = binary(stage, [s for s in stage.unique() if s.startswith(("Stage III", "Stage IV"))], ["Stage I", "Stage II"])
    f["clin: pT3-4"] = binary(pt, [x for x in pt.unique() if x.startswith(("T3", "T4"))], [x for x in pt.unique() if x.startswith("T2")])
    f["clin: positive nodes"] = binary(nn, ["N1", "N2", "N3"], ["N0"])
    mk = [g for g in ["PTPRC", "CD3E", "CD8A", "CD4", "CD68", "COL1A1", "COL1A2", "DCN", "ACTA2", "PDGFRB"] if g in gene.columns]
    score = ((gene[mk] - gene[mk].mean()) / gene[mk].std()).mean(axis=1)
    f["immune/stromal: high"] = binary(pd.qcut(score, 3, labels=["low", "mid", "high"]).astype(str).reindex(ids), ["high"], ["low"])
    F = pd.DataFrame({k: v.reindex(ids) for k, v in f.items()})
    return F[[c for c in F if (F[c] == 1).sum() >= 30 and (F[c] == 0).sum() >= 30]]


def fold_record(arr, mask, tr, te, seed, spokes=SPOKES, shuffle=False):
    R = J.prep_fold(arr, mask, TOP_VAR, tr, te, J.CFG["n_pca"])
    heads = J.train_star(R, HUB, [s for s in spokes if s in R], J.CFG, seed=seed, shuffle=shuffle)
    Z = J.embed_all(heads, R, "te")
    return dict(ite={m: R[m]["ite"] for m in Z}, Zte={m: z.astype(np.float32) for m, z in Z.items()},
                Xte={m: R[m]["Xte"].astype(np.float32) for m in Z})


def retrieval(rec, meta):
    rows = []
    for a, b in combinations(MODS5, 2):
        common = np.intersect1d(rec["ite"][a], rec["ite"][b])
        if len(common) < 20:
            continue
        pick = lambda m: rec["Zte"][m][np.searchsorted(rec["ite"][m], common)]
        S = pick(a) @ pick(b).T
        for pool in (20, None):
            rows.append(dict(meta, pair=f"{a}|{b}", pool=pool or "fold", **{k: v for k, v in CC.pooled_top5(S, pool or len(S), seed=0).items() if k != "pool"}))
    return rows


def run_cached(path, jobs, fn):
    done = pickle.load(open(path, "rb")) if path.exists() else {}
    for j in jobs:
        if j not in done:
            done[j] = fn(*j)
            safe_io.dump_pickle(done, path)
            print(f"  {j} done", flush=True)
    return done


def shared_vectors(arr, mask, n, use):
    """Mean unit vector over the modalities in `use` a patient has; heads fitted on all patients without outcomes."""
    allp = np.arange(n)
    R = J.prep_fold(arr, mask, TOP_VAR, allp, allp, J.CFG["n_pca"])
    Z = J.embed_all(J.train_star(R, HUB, SPOKES, J.CFG, seed=0), R, "te")
    out, cnt = np.zeros((n, J.CFG["dim"])), np.zeros(n)
    for m in use:
        out[R[m]["ite"]] += Z[m]
        cnt[R[m]["ite"]] += 1
    return out / np.clip(cnt, 1, None)[:, None]


def main():
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    smoke = "--smoke" in sys.argv
    split_seeds, n_folds = ((0,), 2) if smoke else ((0, 1, 2, 3, 4), 5)
    ids, sites, arms, clin, gene = load()
    for m in arms["slide_DX"][1]:
        if m != "slide":
            assert np.array_equal(arms["slide_DX"][1][m], arms["slide_frozen"][1][m])
    assert np.array_equal(arms["slide_DX"][1]["slide"], arms["slide_frozen"][1]["slide"])
    folds = {(sc, s): A.make_splits(np.arange(len(ids)), sites, sc, 5, seed=s) for sc in ("random", "site") for s in split_seeds}

    def job(arm, scheme, s, f, train_seed, shuffle):
        arr, mask = arms[arm]
        return fold_record(arr, mask, *folds[scheme, s][f], train_seed, shuffle=shuffle)

    # cross-validated embeddings: retrieval on all split seeds, graph on split seed 0 with two training seeds
    jobs = [(arm, sc, s, f, 0, sh) for sh in (False, True) for arm in arms for sc in ("random", "site") for s in split_seeds for f in range(n_folds)]
    jobs += [(arm, sc, 0, f, 1, False) for arm in arms for sc in ("random", "site") for f in range(n_folds)]
    C = run_cached(out / "embeddings.pkl", jobs, job)
    rows = []
    for (arm, sc, s, f, ts, sh), rec in C.items():
        if ts == 0:
            rows += retrieval(rec, dict(arm=arm, scheme=sc, seed=s, fold=f, method="shuffled" if sh else "star"))
    ret = pd.DataFrame(rows)
    safe_io.write_csv(ret, out / "retrieval_folds.csv")
    print(ret[ret.pool == 20].groupby(["method", "scheme", "pair", "arm"]).lift.mean().unstack("arm").round(2).to_string())
    g = ret[(ret.pool == 20) & (ret.method == "star") & ret.pair.str.contains("slide")]
    g = g.groupby(["arm", "scheme", "seed", "fold"]).top5.mean().unstack("arm")
    d = g.slide_frozen - g.slide_DX
    r1 = d.groupby("scheme").agg(mean="mean", share=lambda x: (x > 0).mean(), n="size")
    r1["passes"] = (r1["mean"] >= 0.03) & (r1["share"] >= 0.8)
    safe_io.write_csv(r1.reset_index(), out / "R1_retrieval.csv")
    print("R1 retrieval, frozen minus DX, four slide pairs:\n", r1.round(3).to_string(), "\nR1 PASS:", bool(r1.passes.all()), flush=True)

    F = features(ids, clin, gene)
    Y, names = F.to_numpy(float), list(F.columns)
    groups = np.array([c.split(":")[0] for c in names])
    print(f"{len(names)} features", flush=True)
    gr, mm = [], []
    for arm in arms:
        get = lambda sc, f, ts=0: C[(arm, sc, 0, f, ts, False)]
        V = {"all available": GD.available_mean, "omics available": lambda r: GD.available_mean(r, OMICS), "gene": lambda r: GD.single_vectors(r, "gene"),
             "slide": lambda r: GD.single_vectors(r, "slide"), "raw slide": lambda r: GD.raw_vectors(r, "slide"), "random": GD.random_vectors}
        for name, fn in V.items():
            st = GD.stability(get, lambda sc, f: get(sc, f, 1), fn, k=5, n_splits=n_folds)
            gr.append(dict(arm=arm, graph=name, stability_site=st["site"], **GD.variant_summary(get, fn, sites, Y, groups, n_splits=n_folds)))
        q = GD.cross_modal_summary(get, "slide", "gene", sites, Y, groups, n_splits=n_folds)
        gr.append(dict(arm=arm, graph="slide -> gene pool", **q))
        mm.append(GD.missing_modality_table(get, sites, Y, names, [k for k in KEY if k in names], MODS5, n_splits=n_folds).assign(arm=arm))
    gr, mm = pd.DataFrame(gr), pd.concat(mm, ignore_index=True)
    safe_io.write_csv(gr, out / "graph_table.csv")
    safe_io.write_csv(mm, out / "missing_modality.csv")
    print(gr[["arm", "graph", "d1_site", "d2_recovered_first", "stability_site"]].round(2).to_string(index=False))
    full = mm[mm["size"] == 5].set_index("arm").auc_key
    sl = mm[mm.subset == "slide"].set_index("arm").auc_key
    print("slide alone, retained signal:", ((sl - 0.5) / (full - 0.5)).round(2).to_dict())
    a = gr[gr.graph == "all available"].set_index("arm")
    print("R3 graph (descriptive):", bool(a.d2_recovered_first.slide_frozen - a.d2_recovered_first.slide_DX >= 2 and a.d1_site.slide_frozen <= 1.5), flush=True)

    cl = CR.tcga_data()[0]
    pos = [ids.index(p) for p in cl.index]
    E = {"omics_shared": shared_vectors(*arms["slide_DX"], len(ids), OMICS)[pos]}
    for arm, (arr, mask) in arms.items():
        E[f"all_shared_{arm}"] = shared_vectors(arr, mask, len(ids), MODS5)[pos]
        E[f"gene_slide_shared_{arm}"] = shared_vectors(arr, mask, len(ids), ["gene", "slide"])[pos]
    E["omics_shared_frozen_space"] = shared_vectors(*arms["slide_frozen"], len(ids), OMICS)[pos]
    res = SV.run(cl, E, "TCGA-BLCA", "time", "event")
    safe_io.write_csv(res, out / "survival_folds.csv")
    t = res.set_index(["rep", "fold", "embedding"]).gain.unstack()
    rows = []
    for e in E:
        v = t[e] - t["random_control"]
        rows.append(dict(contrast=f"{e} minus random", mean=v.mean(), share=(v > 0).mean()))
    for x, y in (("all_shared_slide_frozen", "all_shared_slide_DX"), ("all_shared_slide_frozen", "omics_shared"),
                 ("all_shared_slide_frozen", "omics_shared_frozen_space"), ("all_shared_slide_DX", "omics_shared"),
                 ("gene_slide_shared_slide_frozen", "gene_slide_shared_slide_DX")):
        v = t[x] - t[y]
        rows.append(dict(contrast=f"{x} minus {y}", mean=v.mean(), share=(v > 0).mean()))
    r2 = pd.DataFrame(rows)
    r2["passes"] = (r2["mean"] >= 0.02) & (r2["share"] >= 0.8)
    safe_io.write_csv(r2, out / "R2_survival.csv")
    need = r2.set_index("contrast").passes
    print(r2.round(3).to_string(index=False))
    print("R2 PASS:", bool(need["all_shared_slide_frozen minus random"] and need["all_shared_slide_frozen minus omics_shared_frozen_space"]))
    print("RUN 1 COMPLETE" + (" (SMOKE: do not read against the rules)" if smoke else ""))


if __name__ == "__main__":
    main()
