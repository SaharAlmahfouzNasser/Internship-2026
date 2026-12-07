"""Step 14 of notebook 17 on PACE-ICE (CPU), built from the notebook cells by build_step14_ice.py. Run: python -u step14_ice.py"""

import os, sys, json, time, pickle
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")

ROOT = Path("/path/to/ice_home/scratch/stain_ice")
sys.path.insert(0, str(ROOT / "code"))
import alignment_utils as A
import omics_loaders as OL
import graph_diag_utils as GD
import safe_io as SIO

CBIO_DIR = Path("/path/to/ice_home/scratch/TCGA-BLCA") / "blca_tcga_pub_2017"
OUT = ROOT / "nb17_out"; OUT.mkdir(parents=True, exist_ok=True)
CACHE = ROOT / "nb17" / "graph_diag_cache.pkl"
assert CACHE.exists(), "the notebook 17 cache is missing"
assert (CBIO_DIR / "data_clinical_patient.txt").exists(), "the cBioPortal export is missing"

SEEDS = (0, 1)                         # as notebook 17 (cell 1)
R1_RAND, R1_SITE = 0.60, 0.58          # as notebook 17 (cell 1)
SCHEMES, N_SPLITS, CENTERINGS = ["random", "site"], 5, (True, False)


clin = pd.read_csv(CBIO_DIR / "data_clinical_patient.txt", sep="\t", comment="#", low_memory=False).set_index("PATIENT_ID")
PATIENTS = list(clin.index)

mrna = pd.read_csv(CBIO_DIR / "data_mrna_seq_v2_rsem.txt", sep="\t", comment="#", low_memory=False)
mrna = mrna.drop(columns=["Entrez_Gene_Id"]).dropna(subset=["Hugo_Symbol"]).drop_duplicates("Hugo_Symbol").set_index("Hugo_Symbol")
gene = np.log1p(mrna.astype(float)).T
gene.index = gene.index.str[:12]

sites = np.array([p[5:7] for p in PATIENTS])
print(len(PATIENTS), "patients,", len(set(sites)), "sites")


def binary(series, pos, neg):
    out = pd.Series(np.nan, index=series.index)
    out[series.isin(pos)] = 1.0
    out[series.isin(neg)] = 0.0
    return out
MIN_POS = 30
feats = {}
DRIVERS = ["TP53", "ARID1A", "KDM6A", "PIK3CA", "KMT2D", "KMT2C", "RB1", "EP300", "FGFR3", "STAG2", "ERBB2", "ELF3", "CREBBP", "ATM", "NFE2L2",
           "TSC1", "ERCC2", "CDKN1A", "RXRA", "FBXW7", "ERBB3", "FOXQ1", "TXNIP", "RHOB", "CTCF", "ZFP36L1", "KRAS", "HRAS", "PTEN", "BRCA2",
           "FAT1", "SF3B1", "ARID2", "CUL3", "KEAP1", "NF1", "ASXL2", "CDKN2A"]       # known bladder-cancer drivers (the list of notebooks 08 and 13)
mut = OL.load_mutations(CBIO_DIR, min_frac=0.03).reindex(PATIENTS)
for g in DRIVERS:
    if g in mut.columns:
        feats[f"mut: {g}"] = mut[g]
cna = OL.load_cna(CBIO_DIR)
EVENTS = [("CDKN2A", "del"), ("RB1", "del"), ("PTEN", "del"), ("CCND1", "amp"), ("E2F3", "amp"), ("PPARG", "amp"), ("MDM2", "amp"),
          ("EGFR", "amp"), ("ERBB2", "amp"), ("MYC", "amp")]
for g, kind in EVENTS:
    if g in cna.columns:
        v = cna[g].reindex(PATIENTS)
        feats[f"cna: {g} {'deletion' if kind == 'del' else 'amplification'}"] = (v <= -1.5).astype(float).where(v.notna()) if kind == "del" else (v >= 1.5).astype(float).where(v.notna())
stage = clin["AJCC_PATHOLOGIC_TUMOR_STAGE"].astype(str).str.strip()
pt = clin["AJCC_TUMOR_PATHOLOGIC_PT"].astype(str).str.strip()
nn = clin["AJCC_NODES_PATHOLOGIC_PN"].astype(str).str.strip()
feats["clin: papillary"] = binary(clin["HISTOLOGICAL_SUBTYPE"], ["Papillary"], ["Non-Papillary"])
feats["clin: stage III-IV"] = binary(stage, [s for s in stage.unique() if s.startswith(("Stage III", "Stage IV"))], ["Stage I", "Stage II"])
feats["clin: pT3-4"] = binary(pt, [x for x in pt.unique() if x.startswith(("T3", "T4"))], [x for x in pt.unique() if x.startswith("T2")])
feats["clin: positive nodes"] = binary(nn, ["N1", "N2", "N3"], ["N0"])
MARKERS = ["PTPRC", "CD3E", "CD8A", "CD4", "CD68", "COL1A1", "COL1A2", "DCN", "ACTA2", "PDGFRB"]
have = [g for g in MARKERS if g in gene.columns]
score = ((gene[have] - gene[have].mean()) / gene[have].std()).mean(axis=1)
tert = pd.qcut(score, 3, labels=["low", "mid", "high"]).astype(str)
feats["immune/stromal: high (partly circular for gene expression)"] = binary(tert.reindex(PATIENTS), ["high"], ["low"])
FEATS = pd.DataFrame({k: v.reindex(PATIENTS) for k, v in feats.items()})
keep = [c for c in FEATS.columns if (FEATS[c] == 1).sum() >= MIN_POS and (FEATS[c] == 0).sum() >= MIN_POS]
print("dropped (fewer than", MIN_POS, "patients in a class):", [c for c in FEATS.columns if c not in keep])
FEATS = FEATS[keep]
GROUP = {c: c.split(":")[0] for c in FEATS.columns}
print(FEATS.shape[1], "features;", {g: sum(1 for v in GROUP.values() if v == g) for g in sorted(set(GROUP.values()))})
print(pd.DataFrame({"positives": (FEATS == 1).sum(), "negatives": (FEATS == 0).sum()}).to_string())

CACHED = pickle.load(open(CACHE, "rb"))
JOBS = [(c, s, f, sd) for c in CENTERINGS for s in SCHEMES for f in range(N_SPLITS) for sd in (SEEDS if c else SEEDS[:1])]
missing = [j for j in JOBS if j not in CACHED]
assert not missing, f"{len(missing)} of {len(JOBS)} cached fold embeddings are missing, e.g. {missing[:3]}: this script does not train"
print(len(CACHED), "cached fold embeddings;", len(JOBS), "needed")


get = lambda center, seed=0: (lambda scheme, f: CACHED[(center, scheme, f, seed)])      # as in Step 9, so that this step runs without it
Y_ALL = FEATS.to_numpy(float)
ALL5 = ["gene", "meth", "mirna", "rppa", "slide"]
KEY_FEATS = [f for f in ["mut: FGFR3", "mut: RB1", "cna: E2F3 amplification", "cna: CDKN2A deletion", "clin: papillary",
                         "immune/stromal: high (partly circular for gene expression)"] if f in FEATS.columns]
assert len(KEY_FEATS) >= 4, f"key features missing: {KEY_FEATS}"
W_REL = dict(gene=16.3, meth=16.3, mirna=15.2, rppa=10.3, slide=6.6)
PRIORITY = ["gene", "meth", "mirna", "rppa", "slide"]
FEAT_NAMES = list(FEATS.columns)
t0 = time.time()
parts = []
for seed in SEEDS:
    t = GD.missing_modality_table(get(True, seed), sites, Y_ALL, FEAT_NAMES, KEY_FEATS, ALL5, options=("mean", "weighted", "priority"),
                                  weights=W_REL, priority=PRIORITY, k=5, bar=(R1_RAND, R1_SITE))
    ref = t[(t.option == "mean") & (t["size"] == 5)].iloc[0]
    t["seed"] = seed
    t["retained"] = (t.auc_key - 0.5) / (ref.auc_key - 0.5)
    parts.append(t)
T14 = pd.concat(parts, ignore_index=True)
SIO.write_csv(T14, OUT / "graph_missing_modality_table.csv")
t0s = T14[(T14.seed == SEEDS[0])]
ref = t0s[(t0s.option == "mean") & (t0s["size"] == 5)].iloc[0]
print(f"Step 14. Full five-modality query ({int(ref.n_queries)} queries over the 5 held-out-hospital folds): key-feature AUC {ref.auc_key:.3f}, all-feature AUC {ref.auc_all:.3f}, "
      f"features recovered {int(ref.recovered)} of {len(FEAT_NAMES)}, D1 {ref.d1:.2f}")
mean0 = t0s[t0s.option == "mean"]
ladder = mean0.groupby("size").agg(subsets=("subset", "count"), cosine=("cosine", "mean"), retained_mean=("retained", "mean"), retained_min=("retained", "min"), retained_max=("retained", "max"),
                                    recovered=("recovered", "mean"), overlap=("overlap", "mean"), d1=("d1", "mean")).round(2)
rep = T14[(T14.seed == SEEDS[1]) & (T14.option == "mean")].groupby("size").retained.mean().round(2)
ladder["retained_mean (seed %d)" % SEEDS[1]] = rep
print("\nBy number of modalities kept (equal-weight mean; mean and range over the subsets of that size):")
print(ladder.to_string())
NAMED = ["gene", "meth", "mirna", "rppa", "slide", "gene+meth", "gene+slide", "meth+slide", "meth+mirna+rppa+slide", "gene+meth+mirna+rppa", "gene+meth+mirna+rppa+slide"]
nm = mean0.set_index("subset").loc[[n for n in NAMED if n in set(mean0.subset)]]
cols = ["retained", "recovered", "overlap", "d1", "auc_key"] + [f"auc: {f}" for f in KEY_FEATS]
print("\nNamed scenarios (equal-weight mean), held-out hospitals; auc columns are the six key features:")
print(nm[cols].round(2).rename(columns=lambda c: c.replace("auc: ", "")).to_string())
usable = mean0[(mean0.retained >= 0.70) & (mean0.d1 <= 1.5)]
print(f"\nRULE 1: usable subsets (retained >= 0.70 and D1 <= 1.5): {len(usable)} of {len(mean0)}; by size: " + ", ".join(f"{s}: {int((usable['size'] == s).sum())}/{int((mean0['size'] == s).sum())}" for s in range(1, 6)))
print("Single modalities that are usable:", [s for s in usable[usable['size'] == 1].subset] or "none", "| pairs that are usable:", int((usable['size'] == 2).sum()), "of", int((mean0['size'] == 2).sum()))
op = t0s[t0s["size"].isin([2, 3])].groupby("option")[["retained", "d1", "overlap"]].mean().round(3)
print("\nOptions, averaged over the subsets of two and three modalities:"); print(op.to_string())
gain = {o: float(op.loc[o, "retained"] - op.loc["mean", "retained"]) for o in ("weighted", "priority")}
for o, g in gain.items():
    print(f"RULE 2: {o} against mean: retained {g:+.3f} -> replaces the mean: {bool(g >= 0.05 and op.loc[o, 'd1'] <= 1.5)}")
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 3, figsize=(16, 4.2))
# panel 0 (added Nov 4): the cosine between the subset vector and the full five-modality vector, which is easier to read than retained signal
for s, grp in mean0.groupby("size"):
    ax[0].scatter(np.full(len(grp), s) + np.random.default_rng(0).uniform(-0.12, 0.12, len(grp)), grp.cosine, s=18, color="0.6", zorder=2)
cm = mean0.groupby("size").cosine.mean(); ax[0].plot(cm.index, cm.values, color="tab:blue", lw=2, marker="o", zorder=3, label="mean over subsets")
for name, color in (("slide", "tab:red"), ("gene", "tab:green")):
    r = mean0[mean0.subset == name]
    if len(r):
        ax[0].scatter([1], r.cosine, s=70, color=color, zorder=4, label=f"{name} only")
ax[0].set_xlabel("modalities kept (of 5)"); ax[0].set_ylabel("cosine with the full five-modality vector (1 = identical)"); ax[0].set_title("How close the vector stays to the full one"); ax[0].legend(frameon=False, fontsize=8)
for s, grp in mean0.groupby("size"):
    ax[1].scatter(np.full(len(grp), s) + np.random.default_rng(0).uniform(-0.12, 0.12, len(grp)), grp.retained, s=18, color="0.6", zorder=2)
mm = mean0.groupby("size").retained.mean(); ax[1].plot(mm.index, mm.values, color="tab:blue", lw=2, marker="o", zorder=3, label="mean over subsets")
for name, color in (("slide", "tab:red"), ("gene", "tab:green")):
    r = mean0[mean0.subset == name]
    if len(r):
        ax[1].scatter([1], r.retained, s=70, color=color, zorder=4, label=f"{name} only")
ax[1].axhline(0.70, color="k", ls="--", lw=1); ax[1].text(5.05, 0.71, "usable bar", fontsize=8, ha="right")
ax[1].set_xlabel("modalities kept (of 5)"); ax[1].set_ylabel("retained signal (key features)"); ax[1].set_title("Cohort quality as modalities are removed"); ax[1].legend(frameon=False, fontsize=8)
dd = mean0.groupby("size").d1.mean(); ax[2].plot(dd.index, dd.values, marker="o", color="tab:orange"); ax[2].axhline(1.5, color="k", ls="--", lw=1)
ov = mean0.groupby("size").overlap.mean(); ax2 = ax[2].twinx(); ax2.plot(ov.index, ov.values, marker="s", color="tab:purple"); ax2.set_ylim(0, 1)
ax[2].set_xlabel("modalities kept (of 5)"); ax[2].set_ylabel("D1, same-hospital share / chance (orange)"); ax2.set_ylabel("overlap with the full query's cohort (purple)"); ax[2].set_title("Hospital pattern and neighbor overlap")
fig.tight_layout(); fig.savefig(OUT / "missing_modality_degradation.png", dpi=150, bbox_inches="tight")
print(f"\n{(time.time() - t0) / 60:.1f} min; figure saved to {OUT / 'missing_modality_degradation.png'}")
