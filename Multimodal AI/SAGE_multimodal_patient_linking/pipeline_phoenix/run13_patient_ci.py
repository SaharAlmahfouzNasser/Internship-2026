"""Run 13 (Nov 27): patient-level uncertainty for the headline retrieval claims, and PTRC with one slide per patient.
Plan and rules: run13_robustness_plan.md (reviewed by three judges before running). Descriptive: no new pass rule.

For every held-out patient, in every seed: its own top-5 hit rate and reciprocal rank inside random pools of 20 (100 pools per fold,
both retrieval directions; the SAME pools for both arms of a paired comparison). Patients are averaged over seeds, then bootstrapped
(2,000; percentile intervals). Held-out-hospital splits: hospitals are bootstrapped (cluster bootstrap); PTRC (3 sites): per-site values.
Intervals are conditional on the trained fold models (training variance not included); fold-level spread is reported next to them.

Parts:
  blca  gene <-> frozen vs gene <-> diagnostic slide (same patients, folds, pools), KEEP backbone, hospital centering, PCA 64, direct
  kirc  gene <-> frozen slide vs shuffled pairs (direct pairwise, same settings)
  ptrc  protein <-> slide: mean of two slides vs one random slide per patient (training and testing on single slides), plus how alike
        each patient's two slides are; not centered (as the headline) and site-centered
Usage: python run13_patient_ci.py <out dir> <part> [--smoke]
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alignment_utils as A
import crosscohort_utils as CC
import region_match_tcga as RM
import safe_io
import survival_crosscohort as SV
import tcga_preproc_check as TP
import tuning_utils as TU

POOL, NPOOL = 20, 100


def pools_for(n, seed, fold):
    rng = np.random.default_rng(100000 + 1000 * seed + fold)
    return [rng.choice(n, POOL, replace=False) for _ in range(NPOOL)] if n > POOL else [np.arange(n)]


def patient_scores(S, pools):
    """Per test patient: mean top-5 hit and reciprocal rank over the pools that contain it, both directions averaged."""
    n = len(S)
    hit, rr, cnt = np.zeros(n), np.zeros(n), np.zeros(n)
    for p in pools:
        for M in (S[np.ix_(p, p)], S[np.ix_(p, p)].T):
            r = (M > np.diag(M)[:, None]).sum(1) + 1          # rank of the true match
            hit[p] += (r <= 5) / 2; rr[p] += (1 / r) / 2
        cnt[p] += 1
    ok = cnt > 0
    return np.where(ok, hit / np.maximum(cnt, 1), np.nan), np.where(ok, rr / np.maximum(cnt, 1), np.nan)


def resid(x, cov, tr):
    """Remove the linear effect of covariates (fitted on training rows) from every column."""
    C = np.column_stack([np.ones(len(cov)), cov])
    beta, *_ = np.linalg.lstsq(C[tr], x[tr], rcond=None)
    return x - C @ beta


def run_pairs(name, ids, sites, xa, arms, schemes, seeds, n_splits, out, top_a=2000, center=True, adjust=None):
    """arms: dict arm -> (xb matrix, shuffle flag). Returns long per-patient table."""
    rows = []
    xa_c = TU.site_center(xa, sites) if center else xa
    for scheme in schemes:
        for s in seeds:
            k = min(n_splits, len(set(sites))) if scheme == "site" else n_splits
            for f, (tr, te) in enumerate(A.make_splits(np.arange(len(ids)), sites, scheme, k, seed=s)):
                xa_f = resid(xa_c, adjust, tr) if adjust is not None else xa_c
                ra = A.Reducer(64, top_a).fit(xa_f[tr])
                pl = pools_for(len(te), s, f)
                for arm, (xb, shuffle) in arms.items():
                    xb_c = TU.site_center(xb, sites) if center else xb
                    xb_c = resid(xb_c, adjust, tr) if adjust is not None else xb_c
                    rb = A.Reducer(64, None).fit(xb_c[tr])
                    S = CC.similarity(ra.transform(xa_f[tr]), rb.transform(xb_c[tr]), ra.transform(xa_f[te]), rb.transform(xb_c[te]),
                                      "shuffled" if shuffle else "direct", s)
                    h, r = patient_scores(S, pl)
                    rows.append(pd.DataFrame(dict(part=name, scheme=scheme, seed=s, fold=f, arm=arm, patient=np.array(ids)[te],
                                                  site=sites[te], hit5=h, rr=r)))
            safe_io.write_csv(pd.concat(rows, ignore_index=True), out / f"{name}_patients.csv")
            print(f"  {name} {scheme} seed {s} done", flush=True)
    return pd.concat(rows, ignore_index=True)


def boot(v, n=2000, seed=0, groups=None):
    v = np.asarray(v, float); rng = np.random.default_rng(seed)
    if groups is None:
        m = [np.nanmean(v[rng.integers(0, len(v), len(v))]) for _ in range(n)]
    else:
        g = np.asarray(groups); u = np.unique(g); idx = {k: np.where(g == k)[0] for k in u}
        m = [np.nanmean(v[np.concatenate([idx[k] for k in rng.choice(u, len(u))])]) for _ in range(n)]
    return np.percentile(m, [2.5, 97.5])


def summarise(P, pairs, out, name, per_site=False):
    rows = []
    for scheme, d in P.groupby("scheme"):
        fold_spread = d.groupby(["arm", "seed", "fold"]).hit5.mean().groupby("arm").agg(["mean", "std", "min", "max"])
        pt = d.groupby(["arm", "patient"]).agg(hit5=("hit5", "mean"), rr=("rr", "mean"), site=("site", "first")).reset_index()
        for arm, g in pt.groupby("arm"):
            for metric in ("hit5", "rr"):
                cl = g.site if scheme == "site" and not per_site else None
                lo, hi = boot(g[metric], groups=cl)
                rows.append(dict(part=name, scheme=scheme, quantity=f"{arm} {metric}", value=g[metric].mean(), lo=lo, hi=hi, n_patients=len(g),
                                 n_clusters=g.site.nunique(), interval="hospital cluster" if cl is not None else "patient",
                                 fold_mean=fold_spread.loc[arm, "mean"] if metric == "hit5" else np.nan,
                                 fold_sd=fold_spread.loc[arm, "std"] if metric == "hit5" else np.nan,
                                 lift=g[metric].mean() / 0.25 if metric == "hit5" else np.nan, lift_lo=lo / 0.25 if metric == "hit5" else np.nan,
                                 lift_hi=hi / 0.25 if metric == "hit5" else np.nan))
        w = pt.pivot(index="patient", columns="arm", values=["hit5", "rr"])
        site = pt.groupby("patient").site.first().reindex(w.index)
        for a, b in pairs:
            for metric in ("hit5", "rr"):
                dlt = (w[metric][a] - w[metric][b]).dropna()
                cl = site.loc[dlt.index] if scheme == "site" and not per_site else None
                lo, hi = boot(dlt, groups=cl)
                rows.append(dict(part=name, scheme=scheme, quantity=f"{a} minus {b} {metric}", value=dlt.mean(), lo=lo, hi=hi, n_patients=len(dlt),
                                 n_clusters=site.loc[dlt.index].nunique(), interval="hospital cluster" if cl is not None else "patient",
                                 share_patients_positive=(dlt > 0).mean()))
        if per_site:
            for (arm, st), g in pt.groupby(["arm", "site"]):
                rows.append(dict(part=name, scheme=scheme, quantity=f"{arm} hit5 site {st}", value=g.hit5.mean(), n_patients=len(g), lift=g.hit5.mean() / 0.25))
    R = pd.DataFrame(rows)
    safe_io.write_csv(R, out / f"{name}_summary.csv")
    with pd.option_context("display.width", 200):
        print(R.round(3).to_string(index=False))


def blca(out, seeds):
    gene, dx = TP.load_gene(True), TP.load_slide("keep_backbone")
    fz = RM.frozen_table(SV.FROZEN, "keep_backbone")[0]
    ids = sorted(set(gene.index) & set(dx.index) & set(fz.index))
    sites = np.array([p[5:7] for p in ids])
    print(f"blca: {len(ids)} patients, {len(set(sites))} hospitals", flush=True)
    xa = gene.loc[ids].to_numpy(np.float64)
    P = run_pairs("blca", ids, sites, xa, {"frozen": (fz.loc[ids].to_numpy(np.float64), False), "diagnostic": (dx.loc[ids].to_numpy(np.float64), False),
                                         "frozen_shuffled": (fz.loc[ids].to_numpy(np.float64), True)}, ("random", "site"), seeds, 5, out)
    summarise(P, [("frozen", "diagnostic"), ("frozen", "frozen_shuffled")], out, "blca")


def blca_purity(out, seeds):
    """Part C (rule fixed in run13_robustness_plan.md): purity explains the frozen gain if, after regressing ABSOLUTE purity out of gene
    expression and both slide vectors inside training folds, the gain falls by >= 50% AND its interval includes 0."""
    from scipy.stats import spearmanr
    pur = pd.read_csv(Path(os.environ.get("SAGE_PURITY", os.path.expanduser("~/scratch/purity/abs_tables.txt"))), sep="\t")
    pur = pur[(pur["call status"] == "called") & pur.array.str.endswith("-01")].assign(patient=lambda d: d.array.str[:12])
    pur = pur.drop_duplicates("patient").set_index("patient").purity
    gene, dx = TP.load_gene(True), TP.load_slide("keep_backbone")
    fz = RM.frozen_table(SV.FROZEN, "keep_backbone")[0]
    all_ids = sorted(set(gene.index) & set(dx.index) & set(fz.index))
    ids = [p for p in all_ids if p in pur.index]
    sites = np.array([p[5:7] for p in ids])
    print(f"blca purity: {len(ids)} of {len(all_ids)} patients have ABSOLUTE purity (missing {len(all_ids) - len(ids)}); "
          f"purity median {pur.loc[ids].median():.2f}", flush=True)
    xa = gene.loc[ids].to_numpy(np.float64)
    arms = {"frozen": (fz.loc[ids].to_numpy(np.float64), False), "diagnostic": (dx.loc[ids].to_numpy(np.float64), False)}
    cov = pur.loc[ids].to_numpy(float)[:, None]
    P0 = run_pairs("blca_purity_unadjusted", ids, sites, xa, arms, ("random", "site"), seeds, 5, out)
    P1 = run_pairs("blca_purity_adjusted", ids, sites, xa, arms, ("random", "site"), seeds, 5, out, adjust=cov)
    rows = []
    for scheme in ("random", "site"):
        g = {}
        for name, P in (("unadjusted", P0), ("adjusted", P1)):
            w = P[P.scheme == scheme].groupby(["arm", "patient"]).hit5.mean().unstack(0)
            d = (w.frozen - w.diagnostic).dropna()
            cl = pd.Series([p[5:7] for p in d.index], index=d.index) if scheme == "site" else None
            lo, hi = boot(d, groups=cl)
            g[name] = d
            rows.append(dict(scheme=scheme, version=name, gain=d.mean(), lo=lo, hi=hi, n=len(d)))
        rho, p = spearmanr(g["unadjusted"].values, pur.loc[g["unadjusted"].index].values)
        X = np.column_stack([np.ones(len(g["unadjusted"])), pur.loc[g["unadjusted"].index].values - 0.5])
        beta = np.linalg.lstsq(X, g["unadjusted"].values, rcond=None)[0]
        rows.append(dict(scheme=scheme, version="gain vs purity", spearman=rho, p=p, intercept_at_purity_0_5=beta[0], slope=beta[1]))
        u, a = rows[-3], rows[-2]
        drop = 1 - a["gain"] / u["gain"]
        rows.append(dict(scheme=scheme, version="RULE", fall=drop, explained=bool(drop >= 0.5 and a["lo"] <= 0 <= a["hi"])))
    R = pd.DataFrame(rows)
    safe_io.write_csv(R, out / "blca_purity_summary.csv")
    print(R.round(3).to_string(index=False))


def kirc(out, seeds):
    K = Path(os.environ.get("SAGE_KIRC", os.path.expanduser("~/scratch/TCGA-KIRC")))
    fz = RM.frozen_table(K / "features_none", "keep_backbone")[0]
    gene = pd.read_csv(K / "matrices" / "gene.csv", index_col=0)
    ids = sorted(set(gene.index) & set(fz.index))
    sites = np.array([p[5:7] for p in ids])
    print(f"kirc: {len(ids)} patients, {len(set(sites))} hospitals", flush=True)
    xb = fz.loc[ids].to_numpy(np.float64)
    P = run_pairs("kirc", ids, sites, gene.loc[ids].to_numpy(np.float64), {"frozen": (xb, False), "frozen_shuffled": (xb, True)},
                  ("random", "site"), seeds, 5, out)
    summarise(P, [("frozen", "frozen_shuffled")], out, "kirc")


def ptrc(out, seeds):
    import ptrc_replication as PR
    D = Path(os.environ.get("SAGE_PTRC", os.path.expanduser("~/scratch/PTRC-HGSOC")))
    sheet = pd.read_csv(D / "ptrc_slides.csv", dtype=str)
    feat = Path(os.environ.get("SAGE_PTRC_FEAT", str(D / "features_none")))
    Pm = PR.load_proteome(D / "PDC000360.json", sheet)
    E = np.load(feat / "slide_embeddings_keep_backbone.npy")
    order = pd.read_csv(feat / "slide_order_keep.csv")["slide_id"].astype(str).tolist()
    pat = sheet.set_index("File Name")["Patient ID"].astype(str)
    per = pd.DataFrame(E, index=order).assign(patient=[pat[s] for s in order])
    site_of = sheet.groupby("Patient ID")["Sample Source"].agg(lambda s: s.mode()[0])
    ids = sorted(set(Pm.index) & set(per.patient))
    sites = site_of.loc[ids].to_numpy()
    mean2 = per.groupby("patient").mean().loc[ids].to_numpy(np.float64)
    n_sl = per.groupby("patient").size().loc[ids]
    print(f"ptrc: {len(ids)} patients; slides per patient {n_sl.value_counts().to_dict()}; sites {pd.Series(sites).value_counts().to_dict()}", flush=True)
    # how alike are a patient's slides: slide-to-slide retrieval among patients with >= 2 slides (centered by site)
    two = [p for p in ids if n_sl[p] >= 2]
    a = np.stack([per[per.patient == p].iloc[0, :-1].to_numpy(float) for p in two]); b = np.stack([per[per.patient == p].iloc[1, :-1].to_numpy(float) for p in two])
    st2 = site_of.loc[two].to_numpy()
    a, b = TU.site_center(a, st2), TU.site_center(b, st2)
    a, b = a / np.linalg.norm(a, axis=1, keepdims=True), b / np.linalg.norm(b, axis=1, keepdims=True)
    S = a @ b.T
    print(f"two slides of the same patient: cosine {np.diag(S).mean():.3f} vs other patients {S[~np.eye(len(S), dtype=bool)].mean():.3f}; "
          f"slide-to-slide top-1 {np.mean(S.argmax(1) == np.arange(len(S))):.3f}, top-5 {np.mean((S > np.diag(S)[:, None]).sum(1) < 5):.3f} (of {len(S)})", flush=True)
    xa = Pm.loc[ids].to_numpy(np.float64)
    allP = []
    for s in seeds:
        rng = np.random.default_rng(500 + s)
        one = np.stack([per[per.patient == p].iloc[rng.integers(n_sl[p]), :-1].to_numpy(float) for p in ids])
        for center in (False, True):
            arms = {"two_slide_mean": (mean2, False), "one_random_slide": (one, False), "shuffled": (mean2, True)}
            P = run_pairs(f"ptrc_{'site' if center else 'none'}_s{s}", ids, sites, xa, arms, ("random", "site"), (s,), 5, out, center=center)
            allP.append(P.assign(centering="site" if center else "none"))
    P = pd.concat(allP, ignore_index=True)
    safe_io.write_csv(P, out / "ptrc_patients.csv")
    for c in ("none", "site"):
        summarise(P[P.centering == c].assign(part="ptrc"), [("two_slide_mean", "one_random_slide"), ("two_slide_mean", "shuffled"),
                                                           ("one_random_slide", "shuffled")], out, f"ptrc_{c}", per_site=True)


if __name__ == "__main__":
    o = Path(sys.argv[1]); o.mkdir(parents=True, exist_ok=True)
    seeds = (0,) if "--smoke" in sys.argv else (0, 1, 2, 3, 4)
    {"blca": blca, "kirc": kirc, "ptrc": ptrc, "blca_purity": blca_purity}[sys.argv[2]](o, seeds)
