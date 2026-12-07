"""Steps 1, 5, 5b and 6 of notebook 20 on PACE-ICE (CPU). Built from the notebook cells by build_score_ice.py.
Run:  python -u score_ice.py   (in the stain_enc_v100 environment). Results: ~/scratch/stain_ice/score_out/"""

# --- Setup ---
import os, sys, json, time, pickle
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from tqdm.auto import tqdm

ROOT = Path("/path/to/ice_home/scratch/stain_ice")
sys.path.insert(0, str(ROOT / "code"))
import wsi_utils as W
import stain_utils as SU
import site_signal_utils as SS
import alignment_utils as A
import omics_loaders as OL
import safe_io as SIO

S = Path("/path/to/ice_home/scratch/TCGA-BLCA")
CBIO_DIR = S / "blca_tcga_pub_2017"
WSI_ROOT = ROOT
OUT = ROOT / "score_out"; OUT.mkdir(parents=True, exist_ok=True)
ARM_DIR = ROOT / "arms_all"   # the 198 arm files, copied from Phoenix stain_study/arms/
PILOT_CSV = ROOT / "pilot_slides.csv"
PROPS_CSV = ROOT / "slide_properties.csv"    # written by notebook 19 (scanner IDs)
REINHARD_JSON = WSI_ROOT / "reinhard_target.json"                                                    # frozen in notebook 01
COORD_DIRS = [WSI_ROOT / "trident" / "20x_256px_0px_overlap" / "patches",
              WSI_ROOT / "pilot" / "trident" / "20x_256px_0px_overlap" / "patches"]
assert PILOT_CSV.exists(), "the pilot slide list of notebook 01 is missing"
assert PROPS_CSV.exists(), "slide_properties.csv (scanner labels) is missing: the scanner results would silently change"
assert (CBIO_DIR / "data_clinical_patient.txt").exists(), "the cBioPortal export is missing"

import torch
DEVICE = "cuda" if torch.cuda.is_available() else "cpu"
print("device:", DEVICE, torch.cuda.get_device_name(0) if DEVICE == "cuda" else "(no GPU -- fine for Steps 0-3 and 5-6, not for Step 4)")

SEED, MAX_TILES, FIT_TILES = 0, 1000, 48
ARM_IDS = ["A", "B", "M", "V"]                      # none, Reinhard, Macenko, Vahadane
ENC_KEYS = {"uni": "features", "keep": "features_backbone"}
EMB_NAME = {"uni": "uni", "keep": "keep_backbone"}  # the names notebook 19 uses
ENCS = list(EMB_NAME.values())

# ---- rule, written before the run ----
PROBE_TOL, D1_BAR, MAX_BIO_DROP, MIN_GAIN = 0.05, 1.5, 0.02, 0.05
COLOUR_RATIO = 0.5
MIN_SITE, MIN_CLASS_PILOT, N_PCA_PILOT, K, N_SPLITS, SEEDS = 5, 20, 32, 5, 5, (0, 1, 2)

pilot = pd.read_csv(PILOT_CSV)
pilot["slide_id"] = pilot["slide_id"].astype(str)
pilot["patient"] = pilot.slide_id.str[:12]
pilot["site"] = pilot.patient.str[5:7]
if PROPS_CSV.exists():
    props = pd.read_csv(PROPS_CSV, dtype=str).set_index("slide_id")
    pilot["scanner"] = props["scanscope_id"].reindex(pilot.slide_id).values
else:
    pilot["scanner"] = None
    print("slide_properties.csv not found: the scanner probe is skipped")

pilot = pilot.reset_index(drop=True)
assert len(pilot) == 198, f"expected 198 pilot slides, found {len(pilot)}"
n_arm_files = sum((ARM_DIR / f"{s}.npz").exists() for s in pilot.slide_id)
assert n_arm_files == 198, f"only {n_arm_files} of 198 arm files in {ARM_DIR}"
print(f"{len(pilot)} pilot slides, {pilot.patient.nunique()} patients, {pilot.site.nunique()} hospitals, "
      f"{pilot.scanner.nunique()} scanners; {n_arm_files} arm files")


from sklearn.model_selection import StratifiedKFold
ids = [s for s in pilot.slide_id if (ARM_DIR / f"{s}.npz").exists()]
print(len(ids), "of", len(pilot), "slides encoded")
assert len(ids) >= 100, "encode more slides in Step 4 (LIMIT = None) before scoring"
SLIDE = {}
for sid in ids:
    z = np.load(ARM_DIR / f"{sid}.npz")
    for enc in ENCS:
        for a in ARM_IDS:
            SLIDE.setdefault((enc, a), []).append(z[f"{enc}__{a}"].astype(np.float64))
SLIDE = {k: np.stack(v) for k, v in SLIDE.items()}
meta = pilot.set_index("slide_id").loc[ids]
pat_of = meta.patient.values

pids = None; PX = {}
for k, M in SLIDE.items():
    p, E = W.patient_level(M, pat_of)
    pids = p if pids is None else pids
    PX[k] = E
site_p = np.array([p[5:7] for p in pids])
modal = pd.DataFrame({"p": pat_of, "sc": SS.clean_labels(meta.scanner.values, 1)}).dropna().groupby("p").sc.agg(lambda x: x.value_counts().index[0])
scan_p = SS.clean_labels(modal.reindex(pids).values, MIN_SITE)
site_ok = SS.clean_labels(site_p, MIN_SITE)
keep = np.array([v is not None for v in site_ok])
pids, site_p, scan_p = pids[keep], site_p[keep], scan_p[keep]
PX = {k: v[keep] for k, v in PX.items()}
print(f"{len(pids)} patients in {len(set(site_p))} hospitals, {len({v for v in scan_p if v is not None})} scanners with at least {MIN_SITE} patients")

# explicit features (the 14 of notebook 19), kept when each class has at least MIN_CLASS_PILOT patients here
clin = pd.read_csv(CBIO_DIR / "data_clinical_patient.txt", sep="\t", comment="#", low_memory=False).set_index("PATIENT_ID")
mrna = pd.read_csv(CBIO_DIR / "data_mrna_seq_v2_rsem.txt", sep="\t", comment="#", low_memory=False)
mrna = mrna.drop(columns=["Entrez_Gene_Id"]).dropna(subset=["Hugo_Symbol"]).drop_duplicates("Hugo_Symbol").set_index("Hugo_Symbol")
gene = np.log1p(mrna.astype(float)).T
gene.index = gene.index.str[:12]
gene = gene[~gene.index.duplicated()].dropna(axis=1)

def binary(series, pos, neg):
    out = pd.Series(np.nan, index=series.index)
    out[series.isin(pos)] = 1.0
    out[series.isin(neg)] = 0.0
    return out
feats = {}
mut = OL.load_mutations(CBIO_DIR, min_frac=0.03).reindex(pids)
for g in ["TP53", "FGFR3", "RB1", "KDM6A", "ARID1A", "PIK3CA"]:
    if g in mut.columns:
        feats[f"mut: {g}"] = mut[g]
cna = OL.load_cna(CBIO_DIR)
for g, kind in [("CDKN2A", "del"), ("E2F3", "amp"), ("PPARG", "amp")]:
    if g in cna.columns:
        v = cna[g].reindex(pids)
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
FEATS = pd.DataFrame({k: v.reindex(pids) for k, v in feats.items()})
FEATS = FEATS[[c for c in FEATS.columns if (FEATS[c] == 1).sum() >= MIN_CLASS_PILOT and (FEATS[c] == 0).sum() >= MIN_CLASS_PILOT]]
FEAT_NAMES, Y = list(FEATS.columns), FEATS.to_numpy(float)
print(len(FEAT_NAMES), "features with at least", MIN_CLASS_PILOT, "patients per class:", FEAT_NAMES)

import hashlib
# the cache name carries the slide set, so results scored on a partial set are never reused for the full one
CACHE = OUT / f"stain_study_cache_{len(ids)}slides_{hashlib.md5(','.join(sorted(ids)).encode()).hexdigest()[:8]}.pkl"
CACHED = pickle.load(open(CACHE, "rb")) if CACHE.exists() else {}
n_all, t0 = len(pids), time.time()
POSTS = ["raw", "center"]
for enc in ENCS:
    for a in ARM_IDS:
        for post in POSTS:
            for seed in SEEDS:
                key = (enc, a, post, seed)
                if key in CACHED:
                    continue
                folds_p = list(StratifiedKFold(N_SPLITS, shuffle=True, random_state=seed).split(np.zeros(n_all), site_p))
                folds_h = A.make_splits(np.arange(n_all), site_p, "site", N_SPLITS, seed=seed)
                fn = SS.make_arm(post, PX[(enc, a)], site_p, n_pca=N_PCA_PILOT)
                reps_p, reps_h = SS.fold_representations(fn, folds_p), SS.fold_representations(fn, folds_h)
                pb, ps = SS.probe_balanced_accuracy(reps_p, site_p), SS.probe_balanced_accuracy(reps_p, scan_p)
                auc = SS.biology_auc(reps_h, Y, FEAT_NAMES) if FEAT_NAMES else pd.Series(dtype=float)
                CACHED[key] = dict(encoder=enc, arm=a, post=post, seed=seed, hosp_probe=pb["balanced_acc"], hosp_chance=pb["chance"],
                                   scan_probe=ps["balanced_acc"], scan_chance=ps["chance"],
                                   top5_ratio_random=SS.topk_same_label(reps_p, site_p, K)["ratio"],
                                   top5_ratio_site=SS.topk_same_label(reps_h, site_p, K)["ratio"],
                                   bio_auc_mean=float(auc.mean()) if len(auc) else np.nan, bio_auc_by_feature=auc.to_dict())
                SIO.dump_pickle(CACHED, CACHE)
        print(f"  {enc} arm {a} done ({(time.time() - t0) / 60:.1f} min)", flush=True)
print(len(CACHED), "results ready")

RES = pd.DataFrame([{k: v for k, v in r.items() if k != "bio_auc_by_feature"} for r in CACHED.values()])
num = [c for c in RES.columns if c not in ("encoder", "arm", "post", "seed")]
mean, sd = RES.groupby(["encoder", "arm", "post"])[num].mean(), RES.groupby(["encoder", "arm", "post"])[num].std()
SIO.write_csv(mean.reset_index(), OUT / "stain_study_results_mean.csv")
show = ["hosp_probe", "hosp_chance", "top5_ratio_random", "top5_ratio_site", "scan_probe", "scan_chance", "bio_auc_mean"]
print("Mean over", len(SEEDS), "seeds (arms: A none, B Reinhard, M Macenko, V Vahadane):"); print(mean[show].round(3).to_string())
print("\nSpread (sd over seeds):"); print(sd[show].round(3).to_string())

rows = []
for enc in ENCS:
    for a in ARM_IDS:
        r, c = mean.loc[(enc, a, "raw")], mean.loc[(enc, a, "center")]
        r0, c0 = mean.loc[(enc, "A", "raw")], mean.loc[(enc, "A", "center")]
        R1 = (r.hosp_probe <= r.hosp_chance + PROBE_TOL) and (r.top5_ratio_site <= D1_BAR) and ((r0.bio_auc_mean - r.bio_auc_mean) <= MAX_BIO_DROP)
        R2 = (a != "A") and ((c0.hosp_probe - c.hosp_probe) >= MIN_GAIN) and (c.top5_ratio_site <= c0.top5_ratio_site) and ((c0.bio_auc_mean - c.bio_auc_mean) <= MAX_BIO_DROP)
        rows.append(dict(encoder=enc, arm=a, probe_raw=round(r.hosp_probe, 3), top5_site_raw=round(r.top5_ratio_site, 2),
                         probe_centered=round(c.hosp_probe, 3), top5_site_centered=round(c.top5_ratio_site, 2),
                         gain_vs_A_centered=round(c0.hosp_probe - c.hosp_probe, 3), bio_centered=round(c.bio_auc_mean, 3),
                         R1_removes_by_itself=bool(R1), R2_worth_adding=bool(R2)))
DECISION = pd.DataFrame(rows)
SIO.write_csv(DECISION, OUT / "stain_study_decision.csv")
print("\nDecision (R1: probe within", PROBE_TOL, "of chance AND top-5 ratio <=", D1_BAR, "AND AUC drop <=", MAX_BIO_DROP,
      "| R2: centered probe lower than centered A by >=", MIN_GAIN, ", top-5 ratio not higher, AUC drop <=", MAX_BIO_DROP, "):")
print(DECISION.to_string(index=False))
print("\nThe chance level of the hospital probe is", round(float(mean.hosp_chance.mean()), 3), "; with about 6 patients per hospital the probe is noisy: compare the gaps with the spread above.")

fig, ax = plt.subplots(1, 4, figsize=(20, 4.6))
panels = [("hosp_probe", "Hospital probe, balanced accuracy\n(lower = less hospital signal)", float(mean.hosp_chance.mean())),
          ("scan_probe", "Scanner probe, balanced accuracy", float(mean.scan_chance.mean())),
          ("top5_ratio_site", "Top-5 same-hospital ratio,\nwhole held-out hospitals", 1.0),
          ("bio_auc_mean", "Mean cross-hospital AUC of the features\n(should not drop)", 0.5)]
w, labels = 0.2, []
for a_, (col, title, ch) in zip(ax, panels):
    for i, (enc, post) in enumerate([(e, p) for e in ENCS for p in POSTS]):
        xs = np.arange(len(ARM_IDS)) + (i - 1.5) * w
        a_.bar(xs, [mean.loc[(enc, a, post), col] for a in ARM_IDS], w, yerr=[sd.loc[(enc, a, post), col] for a in ARM_IDS],
               label=f"{enc}, {post}", alpha=1.0 if post == "raw" else 0.55)
    a_.axhline(ch, color="k", ls=":")
    if col == "top5_ratio_site":
        a_.axhline(D1_BAR, color="r", ls="--")
    if col == "bio_auc_mean":
        a_.set_ylim(0.45, None)
    a_.set_title(title, fontsize=10); a_.set_xticks(np.arange(len(ARM_IDS))); a_.set_xticklabels(["A none", "B Reinhard", "M Macenko", "V Vahadane"], fontsize=8)
ax[0].legend(fontsize=7)
plt.tight_layout(); fig.savefig(OUT / "stain_study_arms.png", dpi=150); plt.close('all')
print("saved", OUT / "stain_study_arms.png")

from scipy.stats import spearmanr
site_s = meta.site.values
scan_s = meta.scanner.fillna("NA").values
stab, eta_h, eta_s = {}, {}, {}
for enc in ENCS:
    stab[enc] = SU.dimension_stability([SLIDE[(enc, a)] for a in ARM_IDS])
    eta_h[enc] = SU.hospital_share_per_dimension(SLIDE[(enc, "A")], site_s)
    eta_s[enc] = SU.hospital_share_per_dimension(SLIDE[(enc, "A")], scan_s)
np.savez(OUT / "invariance_scores.npz", **{f"stability_{e}": stab[e] for e in ENCS}, **{f"hospital_share_{e}": eta_h[e] for e in ENCS},
         n_slides=len(ids), arms=np.array(ARM_IDS))
rows = []
for enc in ENCS:
    r, eh, es = stab[enc], eta_h[enc], eta_s[enc]
    lo, hi = r <= np.quantile(r, 0.25), r >= np.quantile(r, 0.75)
    rows.append(dict(encoder=enc, dims=len(r), stability_median=np.median(r), stability_q10=np.quantile(r, 0.1), stability_q90=np.quantile(r, 0.9),
                     rho_stability_vs_hospital_share=spearmanr(r, eh)[0], rho_stability_vs_scanner_share=spearmanr(r, es)[0],
                     hospital_share_least_stable_quarter=eh[lo].mean(), hospital_share_most_stable_quarter=eh[hi].mean(),
                     hospital_share_chance=(len(set(site_s)) - 1) / (len(site_s) - 1)))
DIAG = pd.DataFrame(rows).set_index("encoder")
SIO.write_csv(DIAG.reset_index(), OUT / "invariance_diagnostic.csv")
print(DIAG.round(3).T.to_string())
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for a_, enc in zip(ax, ENCS):
    a_.scatter(stab[enc], eta_h[enc], s=6, alpha=0.5)
    a_.set_xlabel("stability across the four arms (mean pairwise correlation)"); a_.set_ylabel("hospital share of the dimension (unnormalized)")
    a_.set_title(f"{enc}: rho = {DIAG.loc[enc, 'rho_stability_vs_hospital_share']:.2f}")
plt.tight_layout(); fig.savefig(OUT / "invariance_scatter.png", dpi=130); plt.close('all')
print("saved", OUT / "invariance_scores.npz", "-- upload nothing; notebook 20b reads it from the same folder.")
