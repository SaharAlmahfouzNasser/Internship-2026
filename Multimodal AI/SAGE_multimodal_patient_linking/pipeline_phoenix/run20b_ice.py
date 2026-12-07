"""Notebook 20b on PACE-ICE (CPU), built from the notebook cells by build_20b_ice.py. Run: python -u run20b_ice.py"""

# --- Setup ---
import os, sys, json, time, pickle
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("/path/to/ice_home/scratch/stain_ice")
sys.path.insert(0, str(ROOT / "code"))
import alignment_utils as A
import omics_loaders as OL
import site_signal_utils as SS
import safe_io as SIO

S = Path("/path/to/ice_home/scratch/TCGA-BLCA")
CBIO_DIR = S / "blca_tcga_pub_2017"
WSI_ROOT = ROOT
STUDY = ROOT / "score_out"       # holds invariance_scores.npz from notebook 20 (written by score_ice.py)
PROPS_CSV = ROOT / "slide_properties.csv"
SCORES = STUDY / "invariance_scores.npz"
assert SCORES.exists(), "run notebook 20 first (Step 6 saves the dimension scores)"
assert PROPS_CSV.exists(), "slide_properties.csv is missing: the scanner results would silently change"
CACHE = STUDY / "invariance_filter_cache.pkl"

STAIN = "none"                  # preprocessing_decision.json on Phoenix says "none" (checked Nov 5)
WSI_DIR = ROOT / "wsi_none"      # copy of features_none: slide embeddings and slide order of UNI and KEEP
assert (WSI_DIR / "slide_embeddings_uni.npy").exists() and (WSI_DIR / "slide_order_keep.csv").exists(), "slide embeddings are missing"

ENCODERS = ["keep_backbone", "uni"]
QS = (0.25, 0.50, 0.75)
N_RAND = 5
MIN_SITE = 5
N_PCA, K, N_SPLITS, SEEDS = 64, 5, 5, (0, 1, 2)

# ---- rule, written before the run ----
PROBE_TOL, D1_BAR, MAX_BIO_DROP, BEAT_RANDOM = 0.05, 1.5, 0.02, 0.05
print("slide features:", WSI_DIR, "| stain decision:", STAIN)

clin = pd.read_csv(CBIO_DIR / "data_clinical_patient.txt", sep="\t", comment="#", low_memory=False).set_index("PATIENT_ID")
mrna = pd.read_csv(CBIO_DIR / "data_mrna_seq_v2_rsem.txt", sep="\t", comment="#", low_memory=False)
mrna = mrna.drop(columns=["Entrez_Gene_Id"]).dropna(subset=["Hugo_Symbol"]).drop_duplicates("Hugo_Symbol").set_index("Hugo_Symbol")
gene = np.log1p(mrna.astype(float)).T
gene.index = gene.index.str[:12]
gene = gene[~gene.index.duplicated()].dropna(axis=1)

def load_slides(variant):
    enc = variant.replace("_backbone", "")
    E = np.load(WSI_DIR / f"slide_embeddings_{variant}.npy").astype(np.float64)
    order = pd.read_csv(WSI_DIR / f"slide_order_{enc}.csv")["slide_id"].tolist()
    return pd.DataFrame(E, index=order).dropna()

SL = {v: load_slides(v) for v in ENCODERS}
PAT_EMB = {v: SL[v].groupby(SL[v].index.str[:12]).mean() for v in ENCODERS}
common = set(gene.index) & set(clin.index)
for v in ENCODERS:
    common &= set(PAT_EMB[v].index)
cand = sorted(common)
cs = np.array([p[5:7] for p in cand]); vals, cnt = np.unique(cs, return_counts=True)
big = set(vals[cnt >= MIN_SITE])
PATS = [p for p in cand if p[5:7] in big]
sites = np.array([p[5:7] for p in PATS])
X = {v: PAT_EMB[v].loc[PATS].to_numpy() for v in ENCODERS}
G = gene.loc[PATS].to_numpy()

if PROPS_CSV.exists():
    props = pd.read_csv(PROPS_CSV, dtype=str).set_index("slide_id")
    ref = SL[ENCODERS[0]].index
    sl = SS.clean_labels(props["scanscope_id"].reindex(ref).values, MIN_SITE)
    tmp = pd.DataFrame({"p": [s[:12] for s in ref], "sc": sl}).dropna()
    modal = tmp.groupby("p").sc.agg(lambda x: x.value_counts().index[0])
    scanner = SS.clean_labels(modal.reindex(PATS).values, MIN_SITE)
else:
    scanner = np.array([None] * len(PATS), dtype=object)
print(f"{len(PATS)} patients, {len(set(sites))} hospitals (at least {MIN_SITE} patients), "
      f"{len({v for v in scanner if v is not None})} scanners, {int(sum(v is not None for v in scanner))} patients with a scanner label")

z = np.load(SCORES)
STAB = {v: z[f"stability_{v}"] for v in ENCODERS}
for v in ENCODERS:
    assert len(STAB[v]) == X[v].shape[1], f"{v}: scores have {len(STAB[v])} dimensions, embeddings {X[v].shape[1]}"
print("dimension scores from", int(z["n_slides"]), "pilot slides; median stability:", {v: round(float(np.median(STAB[v])), 3) for v in ENCODERS})

def binary(series, pos, neg):
    out = pd.Series(np.nan, index=series.index)
    out[series.isin(pos)] = 1.0
    out[series.isin(neg)] = 0.0
    return out

feats = {}
mut = OL.load_mutations(CBIO_DIR, min_frac=0.03).reindex(PATS)
for g in ["TP53", "FGFR3", "RB1", "KDM6A", "ARID1A", "PIK3CA"]:
    if g in mut.columns:
        feats[f"mut: {g}"] = mut[g]
cna = OL.load_cna(CBIO_DIR)
for g, kind in [("CDKN2A", "del"), ("E2F3", "amp"), ("PPARG", "amp")]:
    if g in cna.columns:
        v = cna[g].reindex(PATS)
        feats[f"cna: {g} {'deletion' if kind == 'del' else 'amplification'}"] = ((v <= -1.5) if kind == "del" else (v >= 1.5)).astype(float).where(v.notna())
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
feats["immune/stromal: high"] = binary(pd.qcut(score, 3, labels=["low", "mid", "high"]).astype(str), ["high"], ["low"])
FEATS = pd.DataFrame({k: v.reindex(PATS) for k, v in feats.items()})
FEATS = FEATS[[c for c in FEATS.columns if (FEATS[c] == 1).sum() >= 30 and (FEATS[c] == 0).sum() >= 30]]
FEAT_NAMES, Y = list(FEATS.columns), FEATS.to_numpy(float)
print(len(FEAT_NAMES), "features")

from sklearn.model_selection import StratifiedKFold

def masks_for(enc):
    d = len(STAB[enc])
    order = np.argsort(-STAB[enc])                       # most stable first
    out = {}
    for q in QS:
        n = int(round(q * d))
        tag = f"{int(q * 100)}"
        out[f"inv{tag}"] = np.sort(order[:n])
        out[f"anti{tag}"] = np.sort(order[::-1][:n])
        for j in range(N_RAND):
            out[f"rand{tag}_{j}"] = np.sort(np.random.default_rng(1000 + j).choice(d, n, replace=False))
    return out

def plan(enc):
    m = masks_for(enc)
    jobs = [("raw", None, "raw", SEEDS), ("center", None, "center", SEEDS)]
    for q in QS:
        t = f"{int(q * 100)}"
        jobs += [(f"inv{t}", m[f"inv{t}"], "raw", SEEDS), (f"inv{t}+center", m[f"inv{t}"], "center", SEEDS), (f"anti{t}", m[f"anti{t}"], "raw", SEEDS)]
        jobs += [(f"rand{t}_{j}", m[f"rand{t}_{j}"], "raw", (0,)) for j in range(N_RAND)]
        jobs += [(f"rand{t}c_{j}", m[f"rand{t}_{j}"], "center", (0,)) for j in range(N_RAND)]
    return jobs

CACHED = pickle.load(open(CACHE, "rb")) if CACHE.exists() else {}
n_all, t0 = len(PATS), time.time()
for enc in ENCODERS:
    for name, cols, post, seeds in plan(enc):
        for seed in seeds:
            key = (enc, name, seed)
            if key in CACHED:
                continue
            Xm = X[enc] if cols is None else X[enc][:, cols]
            folds_p = list(StratifiedKFold(N_SPLITS, shuffle=True, random_state=seed).split(np.zeros(n_all), sites))
            folds_h = A.make_splits(np.arange(n_all), sites, "site", N_SPLITS, seed=seed)
            fn = SS.make_arm(post, Xm, sites, n_pca=N_PCA)
            reps_p, reps_h = SS.fold_representations(fn, folds_p), SS.fold_representations(fn, folds_h)
            pb, ps = SS.probe_balanced_accuracy(reps_p, sites), SS.probe_balanced_accuracy(reps_p, scanner)
            auc = SS.biology_auc(reps_h, Y, FEAT_NAMES)
            CACHED[key] = dict(encoder=enc, arm=name, seed=seed, n_dims=int(Xm.shape[1]),
                               hosp_probe=pb["balanced_acc"], hosp_chance=pb["chance"], scan_probe=ps["balanced_acc"], scan_chance=ps["chance"],
                               top5_ratio_random=SS.topk_same_label(reps_p, sites, K)["ratio"],
                               top5_ratio_site=SS.topk_same_label(reps_h, sites, K)["ratio"], bio_auc_mean=float(auc.mean()))
            SIO.dump_pickle(CACHED, CACHE)
            print(f"  {enc} {name} seed {seed} done ({(time.time() - t0) / 60:.1f} min)", flush=True)
print(len(CACHED), "results ready")

RES = pd.DataFrame(list(CACHED.values()))
RES["group"] = RES.arm.str.replace(r"_\d+$", "", regex=True)          # the five random draws of one size are averaged together
num = [c for c in RES.columns if c not in ("encoder", "arm", "seed", "group")]
mean = RES.groupby(["encoder", "group"])[num].mean()
sd = RES.groupby(["encoder", "group"])[num].std()
SIO.write_csv(mean.reset_index(), STUDY / "invariance_filter_results_mean.csv")
order = ["raw", "center"] + [f"{k}{int(q * 100)}{s}" for q in QS for k, s in [("inv", ""), ("inv", "+center"), ("anti", ""), ("rand", ""), ("rand", "c")]]
show = ["n_dims", "hosp_probe", "hosp_chance", "top5_ratio_random", "top5_ratio_site", "scan_probe", "bio_auc_mean"]
for enc in ENCODERS:
    print(f"\n=== {enc} (mean over seeds; rand = mean of {N_RAND} random subsets) ===")
    print(mean.loc[enc].reindex([o for o in order if o in mean.loc[enc].index])[show].round(3).to_string())

rows = []
for enc in ENCODERS:
    for q in QS:
        t = f"{int(q * 100)}"
        for suffix, base in [("", "raw"), ("+center", "center")]:
            name = f"inv{t}{suffix}"
            m, b, rnd = mean.loc[(enc, name)], mean.loc[(enc, base)], mean.loc[(enc, f"rand{t}" + ("c" if suffix else ""))]
            rem = (m.hosp_probe <= m.hosp_chance + PROBE_TOL) and (m.top5_ratio_site <= D1_BAR)
            keeps = (b.bio_auc_mean - m.bio_auc_mean) <= MAX_BIO_DROP
            beats = (rnd.hosp_probe - m.hosp_probe) >= BEAT_RANDOM
            rows.append(dict(encoder=enc, arm=name, dims=int(m.n_dims), hospital_probe=round(m.hosp_probe, 3), random_subset_probe=round(rnd.hosp_probe, 3),
                             anti_probe=round(mean.loc[(enc, f"anti{t}")].hosp_probe, 3) if suffix == "" else np.nan, top5_hosp_site=round(m.top5_ratio_site, 2),
                             bio_auc=round(m.bio_auc_mean, 3), bio_drop_vs_base=round(b.bio_auc_mean - m.bio_auc_mean, 3),
                             removes_hospital=bool(rem), keeps_biology=bool(keeps), beats_random=bool(beats),
                             works=(bool(rem and keeps and beats) if not suffix else "descriptive"),   # amendment Nov 5: +center arms are descriptive (centered probe at its floor)
                             scanner_probe=round(m.scan_probe, 3), scanner_probe_base=round(b.scan_probe, 3), scanner_chance=round(m.scan_chance, 3)))
DECISION = pd.DataFrame(rows)
SIO.write_csv(DECISION, STUDY / "invariance_filter_decision.csv")
print("\nDecision (removes: probe within", PROBE_TOL, "of chance AND top-5 ratio <=", D1_BAR, "| keeps: AUC drop <=", MAX_BIO_DROP,
      "| beats random: probe lower than random subsets of the same size by >=", BEAT_RANDOM, "):")
print(DECISION.to_string(index=False))
print("\nNOTE (amendment of Nov 5, written before this run): the +center arms are descriptive. Their 'beats random' bar asks for a hospital probe at least "
      f"{BEAT_RANDOM} below that of random subsets, but centered probes sit at their floor (about 0.01 in notebook 20), so it cannot be met by construction. "
      "'works' is not scored for them; read them through the scanner probe columns (scanner_probe against scanner_probe_base) and the top-5 ratios. "
      "The rule for the arms without centering is unchanged.")


fig, ax = plt.subplots(1, 3, figsize=(17, 4.6))
groups = ["raw", "center"] + [f"{k}{int(q * 100)}" for q in QS for k in ("inv", "anti", "rand")]
w = 0.38
for a_, (col, title, ch) in zip(ax, [("hosp_probe", "Hospital probe, balanced accuracy\n(lower = less hospital signal)", float(mean.hosp_chance.mean())),
                                      ("top5_ratio_site", "Top-5 same-hospital ratio, whole held-out hospitals", 1.0),
                                      ("bio_auc_mean", "Mean cross-hospital AUC of 14 features\n(should not drop)", 0.5)]):
    for i, enc in enumerate(ENCODERS):
        a_.bar(np.arange(len(groups)) + (i - 0.5) * w, [mean.loc[(enc, g), col] for g in groups], w, label=enc)
    a_.axhline(ch, color="k", ls=":")
    if col == "top5_ratio_site":
        a_.axhline(D1_BAR, color="r", ls="--")
    if col == "bio_auc_mean":
        a_.set_ylim(0.45, None)
    a_.set_title(title, fontsize=10); a_.set_xticks(np.arange(len(groups))); a_.set_xticklabels(groups, rotation=50, ha="right", fontsize=8)
ax[0].legend(fontsize=8)
plt.tight_layout(); fig.savefig(STUDY / "invariance_filter_arms.png", dpi=150); plt.close('all')
print("saved", STUDY / "invariance_filter_arms.png")
