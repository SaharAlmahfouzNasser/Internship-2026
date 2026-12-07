"""Run 8 (Nov 25): pair-consistency score, Test A v3 (HEST-1k), rules signed off before any score was read; see confidence_score_test_plan.md.

Can ONE RNA-image pair be judged: is the image half from the same half of the section as the RNA, or from the other half?
Organs with >= 15 patient groups (bowel, kidney, brain), four folds stratified by organ, whole patient groups held out, five seeds. The aligner
is trained on all other halves (other organs included in training only). Score of (RNA i, image j): cosine, z-scored against the image halves
(and RNA halves) of OTHER patients of the same organ in the same fold and seed, both directions averaged, then averaged over seeds.
Positives: same half (2 per section). Negatives: other half of the same section (2 per section). Every image half and RNA half appears once as
positive and once as negative, so any score of the image alone or the RNA alone (tile count, typicality) has AUC exactly 0.5 by design.

Primary (KEEP, direct): AUC >= 0.62; patient-group bootstrap (2,000) lower bound > 0.55; permutation p < 0.05 (200 shuffled trainings, seed 0);
  baseline rule: bootstrap interval of (direct - raw PCA + CCA) excludes 0. Reported by study; without blank patient IDs if >= 40 groups.
--smoke trains on shuffled pairs only, so no real score is seen.

Usage: python run8_pair_score.py <out dir> [--smoke]
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alignment_utils as A
import hest_region as HR
import safe_io

H = Path(os.environ.get("SAGE_HEST", str(Path.home() / "scratch/HEST")))
ORGANS, N_FOLDS, MIN_FOLD = ("Bowel", "Kidney", "Brain"), 4, 5


def load():
    meta = pd.read_csv(H / "HEST_v1_3_0.csv").set_index("id")
    units, info = {}, []
    for f in sorted((H / "features").glob("*.h5")):
        sid, st = f.stem, H / "data/st" / f"{f.stem}.h5ad"
        h = HR.section_halves(st, f) if st.exists() else None
        if h is None:
            continue
        m = meta.loc[sid]
        named = isinstance(m["patient"], str) and m["patient"].strip()
        for k, d in h.items():
            units[f"{sid}|{k}"] = d
            info.append(dict(unit=f"{sid}|{k}", section=sid, half=k, group=f"{m['dataset_title']}|{m['patient']}" if named else f"section:{sid}",
                             blank=not named, organ=m["organ"], study=m["dataset_title"], prep=str(m["preservation_method"])))
    I = pd.DataFrame(info).sort_values("unit").reset_index(drop=True)
    rna = pd.DataFrame({k: units[k]["rna"] for k in I.unit}).T
    rna = rna.loc[:, rna.notna().mean() >= 0.9].fillna(0.0)
    rna = rna.loc[:, rna.std() > 0]
    im = {e: np.vstack([units[u][e] for u in I.unit]).astype(float) for e in ("keep_features_backbone", "uni_features")}
    return I, rna.to_numpy(float), im


def folds(I, seed):
    """Test sets: four stratified-by-organ folds of patient groups among the three organs. None if an organ has < MIN_FOLD groups in a fold."""
    t = I[I.organ.isin(ORGANS)].groupby("group").organ.first()
    out = [np.where(I.group.isin(t.index[b]) & I.organ.isin(ORGANS))[0]
           for _, b in StratifiedKFold(N_FOLDS, shuffle=True, random_state=seed).split(t.index, t.values)]
    small = min(I.iloc[te][I.iloc[te].organ == o].group.nunique() for te in out for o in ORGANS)
    return out, small


def zpair(S, organ, group):
    """z of every (row, col) pair against other-patient pairs of the same organ, by row and by column, averaged."""
    ref = (organ[:, None] == organ[None, :]) & (group[:, None] != group[None, :])
    M = np.where(ref, S, np.nan)
    with np.errstate(all="ignore"):
        zr = (S - np.nanmean(M, 1, keepdims=True)) / np.nanstd(M, 1, keepdims=True)
        zc = (S - np.nanmean(M, 0, keepdims=True)) / np.nanstd(M, 0, keepdims=True)
    return 0.5 * (zr + zc)


def run_seed(I, G, X, seed, fl, shuffle=None, methods=("direct", "cca")):
    """Long table: unit, kind (same / other_half / other_patient), one z per unit and method."""
    rows = []
    for te in fl:
        tr = np.setdiff1d(np.arange(len(I)), te)
        tr = tr[~I.group.iloc[tr].isin(set(I.group.iloc[te])).to_numpy()]
        k = 64 if len(tr) > 80 else 32
        ra, rb = A.Reducer(k, 2000).fit(G[tr]), A.Reducer(k, None).fit(X[tr])
        a_tr, b_tr, a_te, b_te = ra.transform(G[tr]), rb.transform(X[tr]), ra.transform(G[te]), rb.transform(X[te])
        if shuffle is not None:
            b_tr = b_tr[np.random.default_rng(shuffle).permutation(len(b_tr))]
        J = I.iloc[te].reset_index(drop=True)
        pos = {u: i for i, u in enumerate(J.unit)}
        mate = np.array([pos[f"{s}|{'R' if h == 'L' else 'L'}"] for s, h in zip(J.section, J.half)])
        o, g = J.organ.to_numpy(), J.group.to_numpy()
        for m in methods:
            if m == "direct":
                ha, hb = A.train_direct(a_tr, b_tr, dim=64, seed=seed)
                S = A.embed(ha, a_te) @ A.embed(hb, b_te).T
            else:
                S = A.cca_similarity(a_tr, b_tr, a_te, b_te, 16)
            Z, n = zpair(S, o, g), np.arange(len(J))
            for kind, v in (("same", Z[n, n]), ("other_half", Z[n, mate])):
                rows.append(pd.DataFrame(dict(unit=J.unit, kind=kind, method=m, z=v)))
            op = [Z[i, (o == o[i]) & (g != g[i])] for i in n]
            rows.append(pd.DataFrame(dict(unit=J.unit, kind="other_patient", method=m, z=[np.random.default_rng(i).choice(x) for i, x in enumerate(op)])))
    return pd.concat(rows, ignore_index=True).assign(seed=seed)


def auc(p, n):
    return roc_auc_score(np.r_[np.ones(len(p)), np.zeros(len(n))], np.r_[p, n])


def wide(d, I):
    w = d.groupby(["method", "unit", "kind"]).z.mean().unstack("kind").reset_index()
    return w.merge(I[["unit", "section", "group", "blank", "organ", "study", "prep"]], on="unit")


def boot(w, key, n=2000, methods=("direct",)):
    """Cluster bootstrap of AUC(same vs other half): first method, and first minus second if two are given."""
    W = {m: w[w.method == m].set_index("unit") for m in methods}
    base = W[methods[0]]
    cl = [g.index.to_numpy() for _, g in base.groupby(key)]
    rng, out = np.random.default_rng(0), []
    P = {m: (x.same.to_dict(), x.other_half.to_dict()) for m, x in W.items()}
    for _ in range(n):
        u = np.concatenate([cl[i] for i in rng.integers(len(cl), size=len(cl))])
        a = [auc(np.array([P[m][0][i] for i in u]), np.array([P[m][1][i] for i in u])) for m in methods]
        out.append(a[0] if len(a) == 1 else a[0] - a[1])
    return np.percentile(out, [2.5, 97.5]), len(cl)


def main():
    out, smoke = Path(sys.argv[1]), "--smoke" in sys.argv
    out.mkdir(parents=True, exist_ok=True)
    I, G, IM = load()
    T = I[I.organ.isin(ORGANS)]
    print(f"{I.section.nunique()} sections; test organs: {T.groupby('organ').group.nunique().to_dict()} groups, {T.group.nunique()} in all, {T.section.nunique()} sections, "
          f"blank-ID groups {T[T.blank].group.nunique()}, genes {G.shape[1]}", flush=True)
    seeds = (0, 1) if smoke else (0, 1, 2, 3, 4)
    FL = {}
    for s in seeds:
        fl, small = folds(I, s)
        print(f"seed {s}: smallest organ count in a fold = {small}", flush=True)
        assert small >= MIN_FOLD, "gate: an organ has too few groups in a fold; stop and redesign"
        FL[s] = fl
    if smoke:
        d = run_seed(I, G, IM["keep_features_backbone"], 0, FL[0], shuffle=1)
        w = wide(d, I)
        print("shuffled-only AUC:", round(auc(w.same, w.other_half), 3), "rows", len(w), "nan", int(w[["same", "other_half"]].isna().sum().sum()))
        print(boot(w, "group", 20, ("direct", "cca")))
        print("RUN 8 SMOKE OK (shuffled training only)")
        return
    res = {}
    for enc, X in IM.items():
        d = pd.concat([run_seed(I, G, X, s, FL[s]) for s in seeds], ignore_index=True)
        safe_io.write_csv(d, out / f"scores_{enc}.csv")
        res[enc] = (d, wide(d, I))
        print(f"{enc}: scored", flush=True)
    null_path = out / "permutation_auc.csv"
    null = list(pd.read_csv(null_path).auc) if null_path.exists() else []
    for p in range(len(null), 200):
        w = wide(run_seed(I, G, IM["keep_features_backbone"], 0, FL[0], shuffle=1000 + p, methods=("direct",)), I)
        null.append(auc(w.same, w.other_half))
        if p % 20 == 19:
            safe_io.write_csv(pd.DataFrame(dict(auc=null)), null_path)
            print(f"permutation {p + 1}", flush=True)
    d, w = res["keep_features_backbone"]
    D, Cc = w[w.method == "direct"], w[w.method == "cca"]
    obs = auc(D.same, D.other_half)
    d0 = wide(d[d.seed == 0], I)
    d0 = d0[d0.method == "direct"]
    obs0 = auc(d0.same, d0.other_half)
    pv = (1 + np.sum(np.array(null) >= obs0)) / (1 + len(null))
    ci, n = boot(w, "group")
    cb, _ = boot(w, "group", methods=("direct", "cca"))
    ok = dict(auc=obs >= 0.62, lower=ci[0] > 0.55, permutation=pv < 0.05, beats_cca=cb[0] > 0)
    rows = [dict(test="PRIMARY KEEP direct", auc=obs, lo=ci[0], hi=ci[1], groups=n)]
    print(f"\nPRIMARY single-pair AUC (same vs other half): {obs:.3f} [{ci[0]:.3f}, {ci[1]:.3f}], {n} groups; CCA {auc(Cc.same, Cc.other_half):.3f}; direct - CCA CI [{cb[0]:+.3f}, {cb[1]:+.3f}]")
    print(f"permutation (seed 0): observed {obs0:.3f}, null mean {np.mean(null):.3f}, 95th {np.percentile(null, 95):.3f}, p = {pv:.3f}")
    print("CONDITIONS:", {k: bool(v) for k, v in ok.items()}, "\nTEST A PASS:", bool(all(ok.values())))
    cs, ns = boot(w, "study")
    rows.append(dict(test="bootstrap by study", auc=obs, lo=cs[0], hi=cs[1], groups=ns))
    subs = {"without blank IDs": ~w.blank, "bowel FFPE": (w.organ == "Bowel") & (w.prep == "FFPE"), **{f"organ {o}": w.organ == o for o in ORGANS}}
    for name, sel in subs.items():
        x = w[sel]
        y = x[x.method == "direct"]
        if y.group.nunique() >= (40 if name == "without blank IDs" else 10):
            c, k = boot(x, "group")
            rows.append(dict(test=name, auc=auc(y.same, y.other_half), lo=c[0], hi=c[1], groups=k))
        else:
            rows.append(dict(test=name + " (too few groups)", auc=np.nan, lo=np.nan, hi=np.nan, groups=y.group.nunique()))
    wu = res["uni_features"][1]
    c, k = boot(wu, "group")
    u = wu[wu.method == "direct"]
    rows.append(dict(test="UNI direct", auc=auc(u.same, u.other_half), lo=c[0], hi=c[1], groups=k))
    rows.append(dict(test="CCA (KEEP)", auc=auc(Cc.same, Cc.other_half), lo=np.nan, hi=np.nan, groups=n))
    rows.append(dict(test="same half vs other patient, same organ (secondary)", auc=auc(D.same, D.other_patient), lo=np.nan, hi=np.nan, groups=n))
    rows.append(dict(test="other half vs other patient (secondary)", auc=auc(D.other_half, D.other_patient), lo=np.nan, hi=np.nan, groups=n))
    sec = (D.same - D.other_half).groupby(D.section).mean()
    rows.append(dict(test="paired per section, share correct (already known)", auc=(sec > 0).mean(), lo=np.nan, hi=np.nan, groups=len(sec)))
    one = (D.same > D.other_half)
    rows.append(dict(test="one RNA half, two image halves: share correct (secondary)", auc=one.mean(), lo=np.nan, hi=np.nan, groups=n))
    T = pd.DataFrame(rows)
    safe_io.write_csv(T, out / "test_a_results.csv")
    print(T.round(3).to_string(index=False))
    print("RUN 8 COMPLETE")


if __name__ == "__main__":
    main()
