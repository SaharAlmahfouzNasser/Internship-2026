"""Run 26 Part A, reported-only items (rules: run26_chimera_gx_plan.md, Final version, Part A "Reported, no tests"; Stage).

1. Stage hint: within-TCGA-BLCA cross-validated gene<->diagnostic-slide retrieval (KEEP backbone, 5 folds x 5 seeds, random splits,
   PCA 64, direct, hospital centering as Part A), per-patient top-5 hit rate at pool 20 (both directions, 50 random pools per patient
   inside its test fold), reported as lift for pathologic T1/T2 vs T3/T4. TCGA has almost no T1 (3 patients), so this is the only stage hint.
2. Frozen training arm: TCGA frozen-slide KEEP backbone training -> CHIMERA new KEEP, same harmonization, genes and saved pools as Part A.
Usage: python run26_partA_extra.py --partA <Part A out dir> --out <dir> --pc_genes <file>
"""
import argparse, json, sys
from pathlib import Path
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
for k in ("partA", "out", "pc_genes"):
    ap.add_argument(f"--{k}", required=True)
ap.add_argument("--code", default=str(Path.home() / "multimodal_ai_sage"))
ap.add_argument("--chimera", default="/path/to/scratch/chimera_task3")
a = ap.parse_args()
sys.path.insert(0, a.code)
import alignment_utils as A, chimera_utils as CU, tcga_preproc_check as TP, tuning_utils as TU, region_match_tcga as RM, safe_io
import survival_crosscohort as SV
OUT = Path(a.out); OUT.mkdir(parents=True, exist_ok=True)
K, POOL, SEEDS = 5, 20, (0, 1, 2, 3, 4)
res = {}

gene_t = TP.load_gene(True); dx = TP.load_slide("keep_backbone")
fz = RM.frozen_table(SV.FROZEN, "keep_backbone")[0]
rna_c = pd.read_csv(Path(a.code) / "chimera_prepared/chimera_rna.csv", index_col=0)
pc = set(open(a.pc_genes).read().split())

# ---- 1. stage hint (TCGA only) ----
clin = pd.read_csv(TP.CBIO_DIR / "data_clinical_patient.txt", sep="\t", comment="#").set_index("PATIENT_ID")
pt = clin["AJCC_TUMOR_PATHOLOGIC_PT"].astype(str)
grp = pt.map(lambda s: "T1/T2" if s[:2] in ("T1", "T2") else "T3/T4" if s[:2] in ("T3", "T4") else None)
ids = sorted(set(gene_t.index) & set(dx.index))
sites = np.array([p[5:7] for p in ids])
v = gene_t.loc[ids].var(axis=0).sort_values(ascending=False)
genes = v.index[:2000].tolist()
G = TU.site_center(gene_t.loc[ids, genes].to_numpy(float), sites); S = TU.site_center(dx.loc[ids].to_numpy(float), sites)
hits = np.zeros(len(ids)); cnt = np.zeros(len(ids))
for s in SEEDS:
    for tr, te in A.make_splits(np.arange(len(ids)), sites, "random", 5, seed=s):
        rg, rs = A.Reducer(64, None).fit(G[tr]), A.Reducer(64, None).fit(S[tr])
        hg, hs = A.train_direct(rg.transform(G[tr]), rs.transform(S[tr]), dim=64, seed=s)
        Sm = A.embed(hg, rg.transform(G[te])) @ A.embed(hs, rs.transform(S[te])).T; own = np.diag(Sm); m = len(te)
        r = np.random.default_rng(s)
        for i in range(m):
            h = 0.0
            for _ in range(50):
                d = r.choice(np.delete(np.arange(m), i), POOL - 1, replace=False)
                h += ((Sm[i, d] > own[i]).sum() < K) * 0.5 + ((Sm[d, i] > own[i]).sum() < K) * 0.5
            hits[te[i]] += h / 50; cnt[te[i]] += 1
hr = pd.Series(hits / cnt, index=ids)
g = grp.reindex(ids)
B = np.random.default_rng(7)
def lift_ci(x):
    x = x.to_numpy(); bs = x[B.integers(0, len(x), (2000, len(x)))].mean(1)
    return [round(float(x.mean() / (K / POOL)), 3), round(float(np.percentile(bs, 2.5) / (K / POOL)), 3), round(float(np.percentile(bs, 97.5) / (K / POOL)), 3), int(len(x))]
def diff_ci(x):
    x = x.to_numpy(); bs = x[B.integers(0, len(x), (2000, len(x)))].mean(1)
    return [round(float(x.mean() / (K / POOL)), 3), round(float(np.percentile(bs, 2.5) / (K / POOL)), 3), round(float(np.percentile(bs, 97.5) / (K / POOL)), 3)]
res["stage_hint_within_tcga_dx_keep"] = {k: lift_ci(hr[g == k]) for k in ("T1/T2", "T3/T4")}
res["stage_hint_within_tcga_dx_keep"]["all"] = lift_ci(hr)
res["tcga_pathologic_T_counts"] = pt.value_counts().to_dict()

# ---- 2. frozen training arm -> CHIMERA (same genes rule and pools as Part A) ----
import h5py, glob
rows = {}
for f in sorted(glob.glob(f"{a.chimera}/ours/features_none/features/keep/*.h5")):
    with h5py.File(f, "r") as h:
        rows[Path(f).stem.replace("_HE", "")] = h["features_backbone"][:].mean(0)
new_keep = pd.DataFrame.from_dict(rows, orient="index")
# Part A saved per-patient rates without the index (safe_io default index=False); rows are in Part A's order:
# sorted(RNA & old UNI & new UNI & new KEEP patients). Rebuild that list exactly and check the row count.
P = pd.read_csv(Path(a.partA) / "per_patient_hit_rates.csv")
old_uni = pd.read_csv(Path(a.code) / "chimera_prepared/chimera_uni_mean.csv", index_col=0)
rows_u = {}
for f in sorted(glob.glob(f"{a.chimera}/ours/features_none/features/uni/*.h5")):
    rows_u[Path(f).stem.replace("_HE", "")] = 1
ids_c = sorted(set(rna_c.index) & set(old_uni.index) & set(rows_u) & set(new_keep.index))
assert len(ids_c) == len(P), (len(ids_c), len(P))
P.index = ids_c; P.index.name = "patient"
safe_io.write_csv(P, OUT / "per_patient_hit_rates_with_ids.csv", index=True)
groups_c = np.array([i[:2] for i in ids_c]); n = len(ids_c)
pools = np.load(Path(a.partA) / "pools.npy")
ids_t = sorted(set(gene_t.index) & set(fz.index)); sites_t = np.array([p[5:7] for p in ids_t])
shared = [x for x in gene_t.columns if x in set(rna_c.columns) and x in pc]
vv = gene_t.loc[ids_t, shared].var(axis=0).to_numpy(); genes2 = [shared[i] for i in sorted(np.argsort(-vv)[:2000])]
sg, ss, tg, ts = CU.harmonize(gene_t.loc[ids_t, genes2].to_numpy(float), fz.loc[ids_t].to_numpy(float), sites_t,
                              rna_c.loc[ids_c, genes2].to_numpy(float), new_keep.loc[ids_c].to_numpy(float),
                              target_centering="cohort", tgt_groups=groups_c)
hrs = []
for s in SEEDS:
    rg, rs = A.Reducer(64, None).fit(sg), A.Reducer(64, None).fit(ss)
    hg, hs = A.train_direct(rg.transform(sg), rs.transform(ss), dim=64, seed=s)
    Sm = A.embed(hg, rg.transform(tg)) @ A.embed(hs, rs.transform(ts)).T; own = np.diag(Sm)
    g2s = (Sm[np.arange(n)[:, None, None], pools] > own[:, None, None]).sum(2) < K
    s2g = (Sm.T[np.arange(n)[:, None, None], pools] > own[:, None, None]).sum(2) < K
    hrs.append((g2s.mean(1) + s2g.mean(1)) / 2)
fr = pd.Series(np.mean(hrs, 0), index=ids_c)
res["frozen_training_arm_to_chimera_new_keep"] = dict(tcga_patients=len(ids_t), lift=lift_ci(fr),
                                                      diagnostic_arm_for_reference=lift_ci(P["new_keep"]),
                                                      frozen_minus_diagnostic_lift=diff_ci(fr - P["new_keep"]))
safe_io.dump_json(res, OUT / "partA_extra_summary.json", indent=1, default=str)
print(json.dumps(res, indent=1, default=str))
