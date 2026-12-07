"""TCGA-KIRC frozen slides (option A, Nov 25): does the gene-hub shared space replicate in a second cancer?
Same pipeline as run 1, frozen arm only: hub gene; spokes frozen slide, methylation, miRNA, RPPA; hospital centering; PCA 64; 64-d;
300 epochs (joint_space_utils.CFG); five folds x five split seeds; random and held-out hospitals.

Rules (kirc_frozen_test_plan.md, K1 approved Nov 25 before any analysis run):
  K1 (primary): gene <-> frozen slide top-5 at pool 20 beats the shuffled-pairs control by >= 0.03 in >= 80% of folds,
                random AND held-out hospitals.
  K2 (secondary): aligned vector (all modalities, fitted without outcomes) beats the random control by >= 0.02 C-index, positive in
                >= 80% of folds, and the same against omics only in the same space. About 175 deaths: a fail is likely underpowered.
  Descriptive: lift for every modality pair; tiles per slide (reported first, before any score).

Usage: python run_kirc_k1.py <out dir> [--smoke]
"""
import os
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alignment_utils as A
import crosscohort_utils as CC
import joint_space_utils as J
import region_match_tcga as RM
import safe_io
import survival_crosscohort as SV
from run1_frozen_shared import fold_record, run_cached, shared_vectors

K = Path(os.environ.get("SAGE_KIRC", os.path.expanduser("~/scratch/TCGA-KIRC")))
HUB, SPOKES, OMICS = "gene", ["slide", "meth", "mirna", "rppa"], ["gene", "meth", "mirna", "rppa"]
MODS5 = [HUB] + SPOKES


def tiles_report():
    import h5py
    d = K / "features_none" / "features" / "keep"
    n = []
    for p in sorted(d.glob("*.h5")):
        with h5py.File(p, "r") as f:
            n.append((p.stem, len(f["coords"])))
    t = pd.DataFrame(n, columns=["slide_id", "tiles"])
    print(f"tiles per slide (KEEP): n={len(t)}, min {t.tiles.min()}, 5th pct {t.tiles.quantile(.05):.0f}, median {t.tiles.median():.0f}, "
          f"max {t.tiles.max()}; slides < 100 tiles: {(t.tiles < 100).sum()}", flush=True)
    return t


def mat(name):
    return pd.read_csv(K / "matrices" / f"{name}.csv", index_col=0)


def load():
    fz, n_tum, n_drop = RM.frozen_table(K / "features_none", "keep_backbone")
    mods = {m: mat(m) for m in OMICS}
    mods["slide"] = fz
    ids = sorted(set(mods["gene"].index) & set(fz.index))           # patients with RNA and a frozen slide
    sites = np.array([p[5:7] for p in ids])
    arr, mask = J.stack_modalities(mods, ids)
    arr = J.center_by_site(arr, mask, sites)
    print(f"{len(ids)} patients, {len(set(sites))} hospitals; frozen tumour slides {n_tum} (excluded {n_drop}); "
          f"modalities {({m: int(v.sum()) for m, v in mask.items()})}", flush=True)
    return ids, sites, arr, mask


def clinical(ids):
    c = mat("clinical")
    na = ["[Not Available]", "[Not Applicable]", "[Unknown]", "[Not Evaluated]", "[Discrepancy]"]
    pat = pd.read_csv(K / "raw" / "Clinical_Supplement" / "nationwidechildrens.org_clinical_patient_kirc.txt", sep="\t",
                      skiprows=[1, 2], na_values=na).set_index("bcr_patient_barcode")
    cl = pd.DataFrame({
        "age": pd.to_numeric(pat["age_at_initial_pathologic_diagnosis"], errors="coerce"),
        "stage": c["stage"].astype(str).str.strip().map({"Stage I": 1, "Stage II": 2, "Stage III": 3, "Stage IV": 4}),
        "grade": c["grade"].astype(str).str.extract(r"G(\d)")[0].astype(float),
        "male": (pat["gender"].astype(str).str.upper() == "MALE").astype(float),
        "time": c["os_time"] / 30.44, "event": c["os_event"].astype(float)}).reindex(ids).dropna(subset=["time"])
    cols = ["age", "stage", "grade", "male"]
    cl[cols] = cl[cols].fillna(cl[cols].median())
    return cl


def main():
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    smoke = "--smoke" in sys.argv
    split_seeds, n_folds = ((0,), 2) if smoke else ((0, 1, 2, 3, 4), 5)
    safe_io.write_csv(tiles_report(), out / "tiles_per_slide.csv")
    ids, sites, arr, mask = load()
    folds = {(sc, s): A.make_splits(np.arange(len(ids)), sites, sc, 5, seed=s) for sc in ("random", "site") for s in split_seeds}
    jobs = [(sc, s, f, sh) for sh in (False, True) for sc in ("random", "site") for s in split_seeds for f in range(n_folds)]
    C = run_cached(out / "embeddings.pkl", jobs, lambda sc, s, f, sh: fold_record(arr, mask, *folds[sc, s][f], 0, shuffle=sh))

    rows = []
    for (sc, s, f, sh), rec in C.items():
        for a, b in combinations(MODS5, 2):
            common = np.intersect1d(rec["ite"][a], rec["ite"][b])
            if len(common) < 20:
                continue
            pick = lambda m: rec["Zte"][m][np.searchsorted(rec["ite"][m], common)]
            r = CC.pooled_top5(pick(a) @ pick(b).T, 20, seed=0)
            rows.append(dict(scheme=sc, seed=s, fold=f, method="shuffled" if sh else "star", pair=f"{a}|{b}", n=len(common),
                             **{k: v for k, v in r.items() if k != "pool"}))
    ret = pd.DataFrame(rows)
    safe_io.write_csv(ret, out / "retrieval_folds.csv")
    print("lift at pool 20 (chance 1, max 4):\n", ret.groupby(["pair", "scheme", "method"]).lift.mean().unstack(["scheme", "method"]).round(2).to_string())

    g = ret[ret.pair == "gene|slide"].pivot_table(index=["scheme", "seed", "fold"], columns="method", values="top5")
    d = g.star - g.shuffled
    k1 = d.groupby("scheme").agg(mean="mean", share=lambda x: (x > 0).mean(), share_over_003=lambda x: (x >= 0.03).mean(), n="size")
    k1["passes"] = (k1["mean"] >= 0.03) & (k1["share"] >= 0.8)          # same reading as run 1 R1: mean gain and share positive
    safe_io.write_csv(k1.reset_index(), out / "K1_retrieval.csv")
    print("K1 gene <-> frozen slide, star minus shuffled (top-5, pool 20):\n", k1.round(3).to_string(),
          "\nK1 PASS:", bool(k1.passes.all() and set(k1.index) == {"random", "site"}), flush=True)

    cl = clinical(ids)
    pos = [ids.index(p) for p in cl.index]
    print(f"survival: {len(cl)} patients, {int(cl.event.sum())} deaths", flush=True)
    E = {"all_shared_frozen": shared_vectors(arr, mask, len(ids), MODS5)[pos],
         "omics_shared": shared_vectors(arr, mask, len(ids), OMICS)[pos],
         "gene_slide_shared": shared_vectors(arr, mask, len(ids), ["gene", "slide"])[pos]}
    res = SV.run(cl, E, "TCGA-KIRC", "time", "event")
    safe_io.write_csv(res, out / "survival_folds.csv")
    t = res.set_index(["rep", "fold", "embedding"]).gain.unstack()
    r2 = []
    for x, y in (("all_shared_frozen", "random_control"), ("all_shared_frozen", "omics_shared"), ("gene_slide_shared", "random_control"),
                 ("omics_shared", "random_control")):
        v = t[x] - t[y]
        r2.append(dict(contrast=f"{x} minus {y}", mean=v.mean(), share=(v > 0).mean()))
    r2 = pd.DataFrame(r2)
    r2["passes"] = (r2["mean"] >= 0.02) & (r2["share"] >= 0.8)
    safe_io.write_csv(r2, out / "K2_survival.csv")
    print(r2.round(3).to_string(index=False))
    print("K2 PASS:", bool(r2.passes.iloc[0] and r2.passes.iloc[1]))
    print("KIRC K1 RUN COMPLETE" + (" (SMOKE: do not read against the rules)" if smoke else ""))


if __name__ == "__main__":
    main()
