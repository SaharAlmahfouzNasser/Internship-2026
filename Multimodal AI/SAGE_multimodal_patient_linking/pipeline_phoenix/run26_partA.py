"""Run 26 Part A: TCGA-BLCA -> CHIMERA gene<->slide transfer (rules: run26_chimera_gx_plan.md, Final version, Part A).

Settings are fixed from TCGA only and written to lock.json (with this script's md5) BEFORE any CHIMERA score is computed.
Arms (same CHIMERA patients, same saved pools, TCGA training fixed per encoder):
  old_uni  : CHIMERA-shipped UNI features (chimera_prepared/chimera_uni_mean.csv), TCGA diagnostic UNI training
  new_uni  : our pipeline's UNI (ours/features_none/features/uni), same TCGA UNI training
  new_keep : our pipeline's KEEP backbone (ours/.../keep, features_backbone), TCGA diagnostic KEEP-backbone training  <- primary arm
Primary: new_keep minus old_uni, per-patient top-5 hit rate at pool 20 (both directions, 200 saved pools, 5 seeds), paired patient
bootstrap. Floor: new_keep lift >= 2.0 with lower bound > 1.5. Shuffled control: 20 permutations of TCGA pairs, own training each.

  python run26_partA.py --out <dir> [--smoke]      # --smoke: TCGA-only checks and CHIMERA shapes; computes NO CHIMERA score
"""
import argparse, glob, hashlib, json, os, sys, time
from pathlib import Path
import numpy as np, pandas as pd

ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True); ap.add_argument("--smoke", action="store_true")
ap.add_argument("--code", default=str(Path.home() / "multimodal_ai_sage"))
ap.add_argument("--chimera", default="/path/to/scratch/chimera_task3")
ap.add_argument("--pc_genes", required=True)
a = ap.parse_args()
sys.path.insert(0, a.code)
import alignment_utils as A
import chimera_utils as CU
import tcga_preproc_check as TP
import tuning_utils as TU
import safe_io

OUT = Path(a.out); OUT.mkdir(parents=True, exist_ok=True)
SEEDS, POOL, NDRAW, K, NPERM, NBOOT = (0, 1, 2, 3, 4), 20, 200, 5, 20, 2000
t0 = time.time()

# ---------- TCGA (source) ----------
gene_t = TP.load_gene(True)                                    # cBioPortal RSEM, log1p (as the earlier transfer)
slides_t = {"uni": TP.load_slide("uni"), "keep_backbone": TP.load_slide("keep_backbone")}
# ---------- CHIMERA (target) ----------
CP = Path(a.code) / "chimera_prepared"
rna_c = pd.read_csv(CP / "chimera_rna.csv", index_col=0)
old_uni = pd.read_csv(CP / "chimera_uni_mean.csv", index_col=0)
clin_c = pd.read_csv(CP / "chimera_clinical.csv", index_col=0) if (CP / "chimera_clinical.csv").exists() else None


def pooled_h5(enc, key):
    import h5py
    rows = {}
    for f in sorted(glob.glob(f"{a.chimera}/ours/features_none/features/{enc}/*.h5")):
        with h5py.File(f, "r") as h:
            rows[Path(f).stem.replace("_HE", "")] = h[key][:].mean(0)
    return pd.DataFrame.from_dict(rows, orient="index")


new_uni, new_keep = pooled_h5("uni", "features"), pooled_h5("keep", "features_backbone")
pc = set(open(a.pc_genes).read().split())
for nm, d in (("tcga_uni", slides_t["uni"]), ("tcga_keep", slides_t["keep_backbone"]), ("old_uni", old_uni), ("new_uni", new_uni), ("new_keep", new_keep)):
    print(nm, d.shape, flush=True)
assert slides_t["uni"].shape[1] == old_uni.shape[1] == new_uni.shape[1], "UNI dims differ"
assert slides_t["keep_backbone"].shape[1] == new_keep.shape[1], "KEEP dims differ"

ids_c = sorted(set(rna_c.index) & set(old_uni.index) & set(new_uni.index) & set(new_keep.index))
groups_c = np.array([i[:2] for i in ids_c])                      # 3A / 3B
ids_t = sorted(set(gene_t.index) & set(slides_t["uni"].index) & set(slides_t["keep_backbone"].index))
sites_t = np.array([p[5:7] for p in ids_t])

# ---------- settings from TCGA only (genes: shared, protein-coding, top 2000 by TCGA variance) ----------
shared = [g for g in gene_t.columns if g in set(rna_c.columns) and g in pc]
v = gene_t.loc[ids_t, shared].var(axis=0).to_numpy()
genes = [shared[i] for i in sorted(np.argsort(-v)[:2000])]
units = rna_c.loc[ids_c].T.describe().T[["min", "50%", "max"]].describe().round(3).to_dict()
lock = dict(script_md5=hashlib.md5(open(__file__, "rb").read()).hexdigest(), written=time.strftime("%Y-%m-%d %H:%M:%S"),
            tcga_patients=len(ids_t), tcga_hospitals=int(len(set(sites_t))), chimera_patients=len(ids_c),
            chimera_groups={g: int((groups_c == g).sum()) for g in sorted(set(groups_c))},
            genes=dict(tcga_rsem_genes=gene_t.shape[1], chimera_genes=rna_c.shape[1], shared_protein_coding=len(shared), used=len(genes)),
            chimera_rna_units_note="log2 scale with floor; per-sample min/median/max summarized below", chimera_rna_units=units,
            settings=dict(tcga_centering="hospital (TU.site_center, min 5) then z-score", chimera_centering="within 3A and 3B then z-score (transductive)",
                          pca=64, pca_fit="TCGA only", heads="direct contrastive (A.train_direct, dim 64)", seeds=list(SEEDS), pool=POOL,
                          draws=NDRAW, k=K, permutations=NPERM, bootstrap=NBOOT, primary="new_keep - old_uni, diagnostic arm, both directions"),
            gene_list_md5=hashlib.md5(",".join(genes).encode()).hexdigest())
if not (OUT / "lock.json").exists():
    safe_io.dump_json(lock, OUT / "lock.json", indent=1)
else:
    old = json.load(open(OUT / "lock.json"))
    assert old["script_md5"] == lock["script_md5"] and old["gene_list_md5"] == lock["gene_list_md5"], "script or genes changed after lock"
print(json.dumps({k: lock[k] for k in ("tcga_patients", "chimera_patients", "chimera_groups", "genes")}), flush=True)

Gt = gene_t.loc[ids_t, genes].to_numpy(np.float64); Gc = rna_c.loc[ids_c, genes].to_numpy(np.float64)


def harm(St, Sc):
    return CU.harmonize(Gt, St, sites_t, Gc, Sc, target_centering="cohort", tgt_groups=groups_c)


def fit_embed(sg, ss, tg, ts, seed, perm=None):
    rg, rs = A.Reducer(64, None).fit(sg), A.Reducer(64, None).fit(ss)
    ssx = ss[perm] if perm is not None else ss
    hg, hs = A.train_direct(rg.transform(sg), rs.transform(ssx), dim=64, seed=seed)
    return A.embed(hg, rg.transform(tg)), A.embed(hs, rs.transform(ts))


if a.smoke:   # TCGA-only internal check on one split; no CHIMERA score is computed
    sg, ss, _, _ = harm(slides_t["keep_backbone"].loc[ids_t].to_numpy(np.float64), new_keep.loc[ids_c].to_numpy(np.float64))
    tr, te = A.make_splits(np.arange(len(ids_t)), sites_t, "random", 5, seed=0)[0]
    Zg, Zs = fit_embed(sg[tr], ss[tr], sg[te], ss[te], 0)
    S = Zg @ Zs.T; r = (S >= np.diag(S)[:, None]).sum(1)
    print("SMOKE tcga internal: test n", len(te), "mean rank of true slide", float(r.mean()), "of", len(te), "| seconds", round(time.time() - t0))
    sys.exit()

# ---------- saved pools ----------
n = len(ids_c); rng = np.random.default_rng(20261130)
pools = np.stack([np.stack([rng.choice(np.delete(np.arange(n), i), POOL - 1, replace=False) for _ in range(NDRAW)]) for i in range(n)])
np.save(OUT / "pools.npy", pools)
pools76 = np.stack([np.stack([rng.choice(np.delete(np.arange(n), i), 75, replace=False) for _ in range(NDRAW)]) for i in range(n)])


def hit_rates(Zg, Zs, pool_idx=pools, k=K):
    """Per-patient top-k hit rate in saved pools, averaged over both directions."""
    S = Zg @ Zs.T
    own = np.diag(S)
    g2s = (S[np.arange(n)[:, None, None], pool_idx] > own[:, None, None]).sum(2) < k          # gene query vs distractor slides
    s2g = (S.T[np.arange(n)[:, None, None], pool_idx] > own[:, None, None]).sum(2) < k        # slide query vs distractor genes
    return (g2s.mean(1) + s2g.mean(1)) / 2


def whole_cohort(Zg, Zs, k=K):
    S = Zg @ Zs.T; own = np.diag(S)
    return (((S > own[:, None]).sum(1) < k).astype(float) + ((S.T > own[:, None]).sum(1) < k)) / 2


ARMS = {"old_uni": ("uni", old_uni), "new_uni": ("uni", new_uni), "new_keep": ("keep_backbone", new_keep)}
per, perm_rows, extra = {}, [], {}
for arm, (enc, cdf) in ARMS.items():
    sg, ss, tg, ts = harm(slides_t[enc].loc[ids_t].to_numpy(np.float64), cdf.loc[ids_c].to_numpy(np.float64))
    hr, whole = [], []
    for s in SEEDS:
        Zg, Zs = fit_embed(sg, ss, tg, ts, s)
        hr.append(hit_rates(Zg, Zs)); whole.append(whole_cohort(Zg, Zs))
    per[arm] = np.mean(hr, 0); extra[arm] = dict(whole_cohort_hit=float(np.mean(whole)), whole_cohort_lift=float(np.mean(whole) / (K / n)))
    h76 = np.mean([hit_rates(*fit_embed(sg, ss, tg, ts, s), pool_idx=pools76) for s in SEEDS], 0)
    extra[arm]["pool76_lift"] = float(h76.mean() / (K / 76))
    if arm == "new_keep":   # within-CHIMERA cross-validated ceiling (5 folds x 5 seeds, pool 20 inside each test fold), reported only
        cl = []
        for s in SEEDS:
            for tr, te in A.make_splits(np.arange(n), groups_c, "random", 5, seed=s):
                Zg, Zs = fit_embed(tg[tr], ts[tr], tg[te], ts[te], s)
                S_ = Zg @ Zs.T; own = np.diag(S_); m = len(te); r2 = np.random.default_rng(s)
                for i in range(m):
                    for _ in range(50):
                        d = r2.choice(np.delete(np.arange(m), i), min(POOL - 1, m - 1), replace=False)
                        cl.append(((S_[i, d] > own[i]).sum() < K) * 0.5 + ((S_[d, i] > own[i]).sum() < K) * 0.5)
        extra[arm]["within_chimera_ceiling_lift"] = float(np.mean(cl) / (K / POOL))
        extra[arm]["transfer_over_ceiling"] = float((per[arm].mean() / (K / POOL)) / extra[arm]["within_chimera_ceiling_lift"])
    sh = []
    for p in range(NPERM):
        perm = np.random.default_rng(1000 + p).permutation(len(ids_t))
        Zg, Zs = fit_embed(sg, ss, tg, ts, p, perm=perm)
        sh.append(hit_rates(Zg, Zs)); perm_rows.append(dict(arm=arm, perm=p, lift=float(sh[-1].mean() / (K / POOL))))
    per[arm + "_shuffled"] = np.mean(sh, 0)
    print(arm, "lift", round(per[arm].mean() / (K / POOL), 3), "shuffled", round(per[arm + "_shuffled"].mean() / (K / POOL), 3),
          "| min", round((time.time() - t0) / 60, 1), flush=True)

P = pd.DataFrame(per, index=ids_c); P.index.name = "patient"
safe_io.write_csv(P, OUT / "per_patient_hit_rates.csv"); safe_io.write_csv(pd.DataFrame(perm_rows), OUT / "permutations.csv", index=False)
chance = K / POOL
brs = np.random.default_rng(7)
B = brs.integers(0, n, (NBOOT, n))


def ci(x):
    m = x[B].mean(1); return [float(x.mean()), float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))]


lift = {arm: [v / chance for v in ci(P[arm].to_numpy())] for arm in ARMS}
diff = ci(P["new_keep"].to_numpy() - P["old_uni"].to_numpy())
pipe = ci(P["new_uni"].to_numpy() - P["old_uni"].to_numpy()); enc_d = ci(P["new_keep"].to_numpy() - P["new_uni"].to_numpy())
pr = pd.DataFrame(perm_rows)
ctrl = {}
for arm in ARMS:
    real_minus = ci(P[arm].to_numpy() - P[arm + "_shuffled"].to_numpy())
    ctrl[arm] = dict(real_lift=lift[arm][0], perm95=float(np.percentile(pr[pr.arm == arm].lift, 95)),
                     real_minus_shuffled_hit=real_minus, passes=bool(lift[arm][0] > np.percentile(pr[pr.arm == arm].lift, 95) and real_minus[1] > 0))
summ = dict(n_chimera=n, chance=chance, lift_pool20=lift,
            PRIMARY_new_keep_minus_old_uni_hit=dict(mean=diff[0], lo=diff[1], hi=diff[2], lift_units=[d / chance for d in diff],
                                                    reading="positive and interval above 0 = the matched pipeline transfers better"),
            pipeline_only_new_uni_minus_old_uni=[d / chance for d in pipe], encoder_only_new_keep_minus_new_uni=[d / chance for d in enc_d],
            FLOOR_new_keep=dict(rule="lift >= 2.0 and lower bound > 1.5", passes=bool(lift["new_keep"][0] >= 2.0 and lift["new_keep"][1] > 1.5)),
            shuffled_control=ctrl, whole_cohort=extra,
            by_group={arm: {g: float(P.loc[[i for i in ids_c if i[:2] == g], arm].mean() / chance) for g in sorted(set(groups_c))} for arm in ARMS},
            earlier_reference="earlier transfer (old pipeline): development half 3.12, reserved half 1.83 (control 0.83), all ~2.5; 2.68 at pool 76",
            minutes=round((time.time() - t0) / 60, 1))
if clin_c is not None and "BRS" in clin_c.columns:
    summ["by_BRS_new_keep"] = {str(b): float(P.loc[[i for i in ids_c if clin_c.loc[i, "BRS"] == b], "new_keep"].mean() / chance)
                               for b in sorted(clin_c.loc[ids_c, "BRS"].dropna().unique())}
safe_io.dump_json(summ, OUT / "partA_summary.json", indent=1)
print(json.dumps(summ, indent=1))
