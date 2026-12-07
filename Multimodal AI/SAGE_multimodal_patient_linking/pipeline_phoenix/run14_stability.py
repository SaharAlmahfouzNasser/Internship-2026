"""Run 14 (Nov 27): stability tests asked for by the lab lead (Nov 12). Plan and rules: run14_stability_plan.md (fixed before running,
reviewed by three judges). TCGA-BLCA, frozen-slide shared space of run 1 (gene hub; slide, methylation, miRNA, protein), patient vector =
mean of the modality vectors present; hospital centering; Cox = clinical (age, stage, high grade, sex) + 10 components of the patient
vector, penalizer 1.0. Patients with gene expression, a frozen slide and survival time > 0 (the -2.1-month patient is excluded).

S1 drop one modality at test (Cox trained on full training vectors); controls: clinical only, random embedding, each modality replaced by
   another test patient's (swapped).
S2 Gaussian noise on one modality's PCA inputs at test (sigma 0, 0.25, 0.5, 1, 2 x training SD per component), each modality; endpoint
   = swapped modality. Outcomes: gene<->slide lift (pool 20), C-index, movement.
S3 spread: 5 training seeds on split seed 0, and 10 subsamples of 80% of the training patients, vs the fold-to-fold spread.
S4 movement of a patient's vector when one modality is dropped: (1 - cos(drop, full)) / (1 - cos(full, nearest other patient's full));
   share whose drop-one vector stays closest to its own full vector (chance 1/n); swapped control; split by number of modalities.
Usage: python run14_stability.py <out dir> <part: main|spread|summary> [--smoke]
"""
import os
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alignment_utils as A
import crosscohort_utils as CC
import joint_space_utils as J
import run1_frozen_shared as R1
import safe_io
import tcga_preproc_check as TP

MODS = R1.MODS5
SIGMAS = (0.0, 0.25, 0.5, 1.0, 2.0)


def unit(x):
    return x / np.clip(np.linalg.norm(x, axis=-1, keepdims=True), 1e-8, None)


def data():
    ids, sites, arms, clin, gene = R1.load()
    arr, mask = arms["slide_frozen"]
    c = clin
    cl = pd.DataFrame({
        "age": pd.to_numeric(c["AGE"], errors="coerce"),
        "stage": c["AJCC_PATHOLOGIC_TUMOR_STAGE"].astype(str).str.strip().map({"Stage I": 1, "Stage II": 2, "Stage III": 3, "Stage IV": 4}),
        "high_grade": (c["GRADE"] == "High Grade").astype(float), "male": (c["SEX"].astype(str).str.lower() == "male").astype(float),
        "time": pd.to_numeric(c["OS_MONTHS"], errors="coerce"), "event": c["OS_STATUS"].astype(str).str.startswith("1").astype(float)}).reindex(ids)
    keep = np.where(mask["gene"] & mask["slide"] & (cl.time > 0).to_numpy())[0]
    cl[["age", "stage"]] = cl[["age", "stage"]].fillna(cl.iloc[keep][["age", "stage"]].median())
    print(f"{len(keep)} survival patients, {int(cl.event.iloc[keep].sum())} deaths; per modality {({m: int(mask[m][keep].sum()) for m in MODS})}", flush=True)
    return ids, sites, arr, mask, cl, keep


def vectors(Z, ite, n, drop=None, swap=None, rng=None):
    """Mean of present modality vectors for every test patient (rows = positions 0..n-1). drop: modality left out; swap: modality whose
    vectors are permuted among the test patients that have it."""
    out, cnt = np.zeros((n, Z[MODS[0]].shape[1])), np.zeros(n)
    for m in MODS:
        if m == drop or m not in Z:
            continue
        z = Z[m]
        if m == swap:
            z = z[rng.permutation(len(z))]
        out[ite[m]] += z; cnt[ite[m]] += 1
    return out / np.clip(cnt, 1, None)[:, None], cnt


def cox_fit(Xc, P, y):
    from lifelines import CoxPHFitter
    cols = [f"x{i}" for i in range(Xc.shape[1] + P.shape[1])]
    df = pd.DataFrame(np.hstack([Xc, P]), columns=cols); df["T"], df["E"] = y
    return CoxPHFitter(penalizer=1.0).fit(df, duration_col="T", event_col="E"), cols


def c_and_boot(m, cols, Xc, P, y, B=200, seed=0):
    from lifelines.utils import concordance_index
    risk = m.predict_partial_hazard(pd.DataFrame(np.hstack([Xc, P]), columns=cols)).to_numpy()
    rng = np.random.default_rng(seed)
    bs = [rng.integers(0, len(risk), len(risk)) for _ in range(B)]
    ci = lambda r, i: concordance_index(y[0][i], -r[i], y[1][i])
    return ci(risk, np.arange(len(risk))), np.array([ci(risk, i) for i in bs]), risk


def fold_eval(arr, mask, cl, keep, tr_all, te_all, seed, sub=None, noise=True):
    from sklearn.decomposition import PCA
    if sub is not None:
        tr_all = np.sort(np.random.default_rng(sub).choice(tr_all, int(0.8 * len(tr_all)), replace=False))
    tr = np.intersect1d(tr_all, keep); te = np.intersect1d(te_all, keep)
    R = J.prep_fold(arr, mask, R1.TOP_VAR, tr_all, te, J.CFG["n_pca"])
    heads = J.train_star(R, R1.HUB, R1.SPOKES, J.CFG, seed=seed)
    Ztr, Zte = J.embed_all(heads, R, "tr"), J.embed_all(heads, R, "te")
    pos_te = {p: i for i, p in enumerate(te)}
    ite = {m: np.array([pos_te[p] for p in R[m]["ite"]]) for m in Zte}
    # training full vectors for the Cox model (survival training patients only)
    pos_tr = {p: i for i, p in enumerate(tr)}
    itr = {m: np.array([pos_tr[p] for p in R[m]["itr"] if p in pos_tr]) for m in Ztr}
    Ztr_s = {m: Ztr[m][[k for k, p in enumerate(R[m]["itr"]) if p in pos_tr]] for m in Ztr}
    Vtr, _ = vectors(Ztr_s, itr, len(tr))
    cov = ["age", "stage", "high_grade", "male"]
    X = cl[cov].to_numpy(float)
    mu, sd = X[tr].mean(0), np.clip(X[tr].std(0), 1e-8, None)
    Xtr, Xte = (X[tr] - mu) / sd, (X[te] - mu) / sd
    ytr = (cl.time.to_numpy(float)[tr], cl.event.to_numpy(float)[tr]); yte = (cl.time.to_numpy(float)[te], cl.event.to_numpy(float)[te])
    pca = PCA(n_components=10, random_state=0).fit(Vtr)
    s10 = np.clip(pca.transform(Vtr).std(0), 1e-8, None)
    proj = lambda V: pca.transform(V) / s10
    m_full, cols = cox_fit(Xtr, proj(Vtr), ytr)
    from lifelines import CoxPHFitter
    dfc = pd.DataFrame(Xtr, columns=cov); dfc["T"], dfc["E"] = ytr
    m_clin = CoxPHFitter(penalizer=1.0).fit(dfc, duration_col="T", event_col="E")
    bseed = 1000 * seed + len(te)
    out = {}
    Vfull, cnt = vectors(Zte, ite, len(te))
    c, b, _ = c_and_boot(m_full, cols, Xte, proj(Vfull), yte, seed=bseed); out["full"] = (c, b)
    from lifelines.utils import concordance_index
    rc = m_clin.predict_partial_hazard(pd.DataFrame(Xte, columns=cov)).to_numpy()
    rng = np.random.default_rng(bseed)
    bs = [rng.integers(0, len(rc), len(rc)) for _ in range(200)]
    out["clinical"] = (concordance_index(yte[0], -rc, yte[1]), np.array([concordance_index(yte[0][i], -rc[i], yte[1][i]) for i in bs]))
    rnd = np.random.default_rng(seed + 3).normal(size=(len(tr) + len(te), 64))
    pr = PCA(n_components=10, random_state=0).fit(rnd[:len(tr)]); sr = np.clip(pr.transform(rnd[:len(tr)]).std(0), 1e-8, None)
    m_r, cr = cox_fit(Xtr, pr.transform(rnd[:len(tr)]) / sr, ytr)
    out["random_embedding"] = c_and_boot(m_r, cr, Xte, pr.transform(rnd[len(tr):]) / sr, yte, seed=bseed)[:2]
    mov = []
    others = unit(Vfull)
    G = others @ others.T
    np.fill_diagonal(G, -np.inf)
    nearest = G.max(1)
    for m in MODS:
        for kind, kw in (("drop", dict(drop=m)), ("swap", dict(swap=m, rng=np.random.default_rng(seed + 17)))):
            V, cnt_d = vectors(Zte, ite, len(te), **kw)
            out[f"{kind} {m}"] = c_and_boot(m_full, cols, Xte, proj(V), yte, seed=bseed)[:2]
            has = np.zeros(len(te), bool); has[ite[m]] = True
            ok = has & (cnt >= 2)
            u = unit(V)
            selfsim = (u * others).sum(1)
            S = u @ others.T
            closest_own = S.argmax(1) == np.arange(len(te))
            ratio = (1 - selfsim) / np.clip(1 - nearest, 1e-8, None)
            for k in np.where(ok)[0]:
                mov.append(dict(kind=kind, modality=m, n_mods=int(cnt[k]), ratio=ratio[k], closest_own=bool(closest_own[k]), n_pool=len(te)))
    # S2 noise on one modality's inputs at test; gene<->slide retrieval and C-index
    noise_rows = []
    if noise:
        for m in MODS:
            if m not in R:
                continue
            sdm = R[m]["Xtr"].std(0)
            for sg in SIGMAS:
                Xn = R[m]["Xte"] + np.random.default_rng(seed + int(sg * 100)).normal(size=R[m]["Xte"].shape) * sdm * sg
                Zn = dict(Zte); Zn[m] = heads[m](A._tensor(Xn)).detach().numpy()
                V, _ = vectors(Zn, ite, len(te))
                c = c_and_boot(m_full, cols, Xte, proj(V), yte, B=1, seed=bseed)[0]
                common = np.intersect1d(R["gene"]["ite"], R["slide"]["ite"])
                pick = lambda Z, mm: Z[mm][np.searchsorted(R[mm]["ite"], common)]
                lift = CC.pooled_top5(pick(Zn, "gene") @ pick(Zn, "slide").T, 20, seed=seed)["lift"]
                selfsim = float(np.mean((unit(V) * others).sum(1)[cnt >= 1]))
                noise_rows.append(dict(modality=m, sigma=sg, c_index=c, lift_gene_slide=lift, cos_to_full=selfsim))
            Zs = dict(Zte); Zs[m] = Zte[m][np.random.default_rng(seed + 29).permutation(len(Zte[m]))]
            V, _ = vectors(Zs, ite, len(te))
            common = np.intersect1d(R["gene"]["ite"], R["slide"]["ite"])
            pick = lambda Z, mm: Z[mm][np.searchsorted(R[mm]["ite"], common)]
            noise_rows.append(dict(modality=m, sigma="swapped", c_index=c_and_boot(m_full, cols, Xte, proj(V), yte, B=1, seed=bseed)[0],
                                   lift_gene_slide=CC.pooled_top5(pick(Zs, "gene") @ pick(Zs, "slide").T, 20, seed=seed)["lift"],
                                   cos_to_full=float(np.mean((unit(V) * others).sum(1)[cnt >= 1]))))
    common = np.intersect1d(R["gene"]["ite"], R["slide"]["ite"])
    pick = lambda Z, mm: Z[mm][np.searchsorted(R[mm]["ite"], common)]
    lift0 = CC.pooled_top5(pick(Zte, "gene") @ pick(Zte, "slide").T, 20, seed=seed)["lift"]
    return out, mov, noise_rows, lift0, {m: int(len(ite[m])) for m in ite}


def main_part(out, smoke):
    ids, sites, arr, mask, cl, keep = data()
    cache = out / ("main_smoke.pkl" if smoke else "main.pkl")
    done = pickle.load(open(cache, "rb")) if cache.exists() else {}
    for scheme in ("site", "random"):
        for s in ((0,) if smoke else range(5)):
            for f, (tr, te) in enumerate(A.make_splits(np.arange(len(ids)), sites, scheme, 5, seed=s)):
                if (scheme, s, f) in done or (smoke and f):
                    continue
                done[scheme, s, f] = fold_eval(arr, mask, cl, keep, tr, te, 0)
                safe_io.dump_pickle(done, cache)
            print(f"  {scheme} seed {s} done", flush=True)
    print("RUN 14 main COMPLETE" + (" (SMOKE)" if smoke else ""))


def spread_part(out, smoke):
    ids, sites, arr, mask, cl, keep = data()
    cache = out / "spread.pkl"
    done = pickle.load(open(cache, "rb")) if cache.exists() else {}
    folds = A.make_splits(np.arange(len(ids)), sites, "random", 5, seed=0)
    jobs = [("train_seed", k) for k in range(5)] + [("subsample_80", k) for k in range(10)]
    for kind, k in (jobs[:2] if smoke else jobs):
        if (kind, k) in done:
            continue
        res = []
        for f, (tr, te) in enumerate(folds):
            o, _, _, lift0, _ = fold_eval(arr, mask, cl, keep, tr, te, k if kind == "train_seed" else 0, sub=(100 + k) if kind == "subsample_80" else None, noise=False)
            res.append(dict(fold=f, c_full=o["full"][0], c_clinical=o["clinical"][0], lift=lift0))
        done[kind, k] = res
        safe_io.dump_pickle(done, cache)
        print(f"  {kind} {k} done", flush=True)
    print("RUN 14 spread COMPLETE")


def summary(out):
    D = pickle.load(open(out / "main.pkl", "rb"))
    rows, mov, noise = [], [], []
    for (scheme, s, f), (o, mv, nz, lift0, nmod) in D.items():
        gain = o["full"][0] - o["clinical"][0]
        for k, (c, b) in o.items():
            rows.append(dict(scheme=scheme, seed=s, fold=f, arm=k, c=c, boot=b, c_full=o["full"][0], b_full=o["full"][1], c_clin=o["clinical"][0],
                             b_clin=o["clinical"][1]))
        mov += [dict(r, scheme=scheme) for r in mv]
        noise += [dict(r, scheme=scheme, seed=s, fold=f, lift0=lift0) for r in nz]
    T = pd.DataFrame(rows)
    res = []
    for (scheme, arm), g in T.groupby(["scheme", "arm"]):
        # paired bootstrap over test patients within each fold, averaged over folds and seeds
        d_full = np.mean([b - bf for b, bf in zip(g.boot, g.b_full)], axis=0)
        kept = np.mean([(b - bc) for b, bc in zip(g.boot, g.b_clin)], axis=0) / np.mean([(bf - bc) for bf, bc in zip(g.b_full, g.b_clin)], axis=0)
        gain_full = (g.c_full - g.c_clin).mean()
        res.append(dict(scheme=scheme, arm=arm, c=g.c.mean(), minus_full=(g.c - g.c_full).mean(), lo=np.percentile(d_full, 2.5), hi=np.percentile(d_full, 97.5),
                        share_of_gain_kept=(g.c - g.c_clin).mean() / gain_full if gain_full else np.nan,
                        kept_lo=np.percentile(kept, 2.5), kept_hi=np.percentile(kept, 97.5)))
    R = pd.DataFrame(res)
    safe_io.write_csv(R, out / "S1_drop_one.csv")
    print(R.round(3).to_string(index=False))
    for scheme in ("site", "random"):
        x = R[(R.scheme == scheme) & R.arm.str.startswith("drop")]
        worst = x.share_of_gain_kept.min()
        print(f"S1 {scheme}: worst single drop keeps {worst:.2f} of the gain ({x.loc[x.share_of_gain_kept.idxmin(), 'arm']}); "
              f"rule 'keeps >= 0.50': {bool(worst >= 0.5)}; strict 'loses <= 25%': {bool(worst >= 0.75)}")
    M = pd.DataFrame(mov)
    m4 = M.groupby(["scheme", "kind", "modality"]).agg(median_ratio=("ratio", "median"), closest_own=("closest_own", "mean"), n=("ratio", "size"),
                                                       chance=("n_pool", lambda v: float(np.mean(1 / v)))).reset_index()
    m4b = M.groupby(["scheme", "kind", "n_mods"]).agg(median_ratio=("ratio", "median"), closest_own=("closest_own", "mean"), n=("ratio", "size")).reset_index()
    safe_io.write_csv(m4, out / "S4_movement.csv"); safe_io.write_csv(m4b, out / "S4_movement_by_count.csv")
    print(m4.round(3).to_string(index=False)); print(m4b.round(3).to_string(index=False))
    N = pd.DataFrame(noise)
    n2 = N.groupby(["scheme", "modality", "sigma"]).agg(c_index=("c_index", "mean"), lift=("lift_gene_slide", "mean"), lift0=("lift0", "mean"),
                                                        cos_to_full=("cos_to_full", "mean")).reset_index()
    safe_io.write_csv(n2, out / "S2_noise.csv")
    print(n2.round(3).to_string(index=False))
    sp = out / "spread.pkl"
    if sp.exists():
        Sx = pickle.load(open(sp, "rb"))
        fold_sd = T[(T.scheme == "random") & (T.arm == "full")].groupby(["seed"]).c.std().mean()
        lift_fold_sd = pd.DataFrame([dict(seed=s, fold=f, l=v[3]) for (sc, s, f), v in D.items() if sc == "random"]).groupby("seed").l.std().mean()
        out_rows = []
        for kind in ("train_seed", "subsample_80"):
            r = pd.DataFrame([dict(k=k, **x) for (kd, k), v in Sx.items() if kd == kind for x in v])
            sd_c = r.groupby("fold").c_full.std().mean(); sd_l = r.groupby("fold").lift.std().mean()
            out_rows.append(dict(kind=kind, runs=r.k.nunique(), sd_c=sd_c, sd_lift=sd_l, fold_sd_c=fold_sd, fold_sd_lift=lift_fold_sd,
                                 stable=bool(sd_c < 0.5 * fold_sd and sd_l < 0.5 * lift_fold_sd)))
        S3 = pd.DataFrame(out_rows)
        safe_io.write_csv(S3, out / "S3_spread.csv")
        print(S3.round(4).to_string(index=False))


if __name__ == "__main__":
    o = Path(sys.argv[1]); o.mkdir(parents=True, exist_ok=True)
    part, smoke = sys.argv[2], "--smoke" in sys.argv
    {"main": main_part, "spread": spread_part, "summary": lambda o, s: summary(o)}[part](o, smoke)
