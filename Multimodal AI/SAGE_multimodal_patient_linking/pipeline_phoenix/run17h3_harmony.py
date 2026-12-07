"""Run 17, H3 arm: Harmony on the PCs of both modalities (batch = cohort) vs the same PCs without Harmony (H1p).
Rules fixed in run17_crosscohort_plan.md, section "H3: Harmony", before running. Reuses run 17's loaders, labels and metrics.

usage: python run17h3_harmony.py <out dir> [--smoke]
"""
import pickle
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

import alignment_utils as A
import crosscohort_data as CD
import crosscohort_utils as CC
import safe_io
from run10_missing_modality import auc_fast
from run17_crosscohort import K_NB, MARKERS, labels, rna_harmonize, scores, slide_harmonize

warnings.filterwarnings("ignore")
HARMONY = dict(theta=2.0, sigma=0.1, max_iter_harmony=20)


def pcs_and_harmony(cond, Gh, Sh, coh, tr, seed):
    """PCA (64) per modality fitted on the rows `tr` only, all rows projected; H3 then runs Harmony on all rows, batch = cohort."""
    rg, rs = A.Reducer(64, 2000).fit(Gh[tr]), A.Reducer(64, None).fit(Sh[tr])
    Pg, Ps = rg.transform(Gh), rs.transform(Sh)
    if cond == "H3":
        import logging
        import harmonypy as hm
        logging.getLogger("harmonypy").setLevel(logging.WARNING)
        meta = pd.DataFrame({"cohort": coh})
        Pg = np.asarray(hm.run_harmony(Pg, meta, ["cohort"], random_state=seed, verbose=False, **HARMONY).Z_corr).T
        Ps = np.asarray(hm.run_harmony(Ps, meta, ["cohort"], random_state=seed, verbose=False, **HARMONY).Z_corr).T
    return Pg, Ps


def main():
    out, smoke = Path(sys.argv[1]), "--smoke" in sys.argv
    out.mkdir(parents=True, exist_ok=True)
    data, _ = CD.load_all()
    cohorts = list(data)
    genes = sorted(set.intersection(*[set(g.columns) for g, _ in data.values()]))
    held = sorted({x for v in MARKERS.values() for x in v})
    lab = pd.concat([labels(data[c][0][genes]) for c in cohorts])
    cont = pd.concat([scores(data[c][0][genes]) for c in cohorts])
    inp = [x for x in genes if x not in held]
    ids = [p for c in cohorts for p in data[c][0].index]
    coh = np.array([c for c in cohorts for _ in data[c][0].index])
    hosp = np.array([f"{c}:{p[5:7] if c.startswith('TCGA') else c}" for c in cohorts for p in data[c][0].index])
    G = np.vstack([data[c][0][inp].to_numpy(np.float64) for c in cohorts])
    Sl = np.vstack([data[c][1].to_numpy(np.float64) for c in cohorts])
    Y = lab.loc[ids].to_numpy(float); Yc = cont.loc[ids].to_numpy(float)
    Gh, Sh = rna_harmonize("H1", G, coh, hosp, None), slide_harmonize("H1", Sl, coh, hosp)
    seeds = (0,) if smoke else range(5)
    cache = out / ("cache_smoke.pkl" if smoke else "cache.pkl")
    done = pickle.load(open(cache, "rb")) if cache.exists() else {}
    rng = np.random.default_rng(0)
    print(f"{len(ids)} patients; Harmony settings {HARMONY}", flush=True)

    # ---- leave one cohort out (as run 17)
    for cond in ("H1p", "H3"):
        for held_c in cohorts:
            te = np.where(coh == held_c)[0]; tr = np.where(coh != held_c)[0]
            for s in seeds:
                need = [sh for sh in (False, True) if (cond, held_c, s, sh) not in done]
                if not need:
                    continue
                Pg, Ps = pcs_and_harmony(cond, Gh, Sh, coh, tr, s)
                for shuffle in need:
                    str_ = Ps[tr][rng.permutation(len(tr))] if shuffle else Ps[tr]
                    hg, hs = A.train_direct(Pg[tr], str_, dim=64, seed=s)
                    Zg_tr, Zs_tr, Zg_te, Zs_te = A.embed(hg, Pg[tr]), A.embed(hs, Ps[tr]), A.embed(hg, Pg[te]), A.embed(hs, Ps[te])
                    rec = {}
                    for qname, Q, P in (("slide", Zs_te, Zs_tr), ("gene", Zg_te, Zs_tr), ("mean", (Zg_te + Zs_te) / 2, (Zg_tr + Zs_tr) / 2)):
                        nb = np.argsort(-(Q @ P.T), axis=1)[:, :K_NB]
                        with np.errstate(all="ignore"):
                            rec[f"agree_{qname}"] = np.nanmean(Y[tr][nb], axis=1)
                    rec["nb_cohorts"] = coh[tr][np.argsort(-(Zs_te @ Zs_tr.T), axis=1)[:, :K_NB]]
                    rec["loco_lift"] = CC.pooled_top5(Zg_te @ Zs_te.T, 20, seed=s)["lift"]
                    rec["te"] = te
                    done[(cond, held_c, s, shuffle)] = rec
                safe_io.dump_pickle(done, cache)
            print(f"  {cond} held out {held_c} done", flush=True)

    rows = []
    for (cond, held_c, s, sh), rec in done.items():
        for q in ("slide", "gene", "mean"):
            M, yq = rec[f"agree_{q}"], Y[rec["te"]]
            aucs = [auc_fast(M[:, j], yq[:, j]) for j in range(Y.shape[1])]
            rows.append(dict(cond=cond, held_out=held_c, seed=s, shuffled=sh, query=q, auc=np.nanmean(aucs), **{f"auc_{k}": a for k, a in zip(MARKERS, aucs)}))
    R = pd.DataFrame(rows); safe_io.write_csv(R, out / "agreement_h3.csv")
    print(R.groupby(["cond", "shuffled", "query", "held_out"]).auc.mean().unstack("held_out").round(3).to_string())
    L = pd.DataFrame([dict(cond=k[0], held_out=k[1], seed=k[2], shuffled=k[3], loco_lift=v["loco_lift"]) for k, v in done.items()])
    safe_io.write_csv(L, out / "loco_retrieval_h3.csv")
    print(L[~L.shuffled].groupby(["cond", "held_out"]).loco_lift.mean().unstack().round(2).to_string())

    # ---- primary: H3 minus H1p, slide query; seed SD of the difference; sign in >= 3 of 4 held-out cohorts
    Yd = pd.DataFrame(Y, index=ids, columns=list(MARKERS))

    def per_patient(cond, seed_list):
        vals = []
        for held_c in cohorts:
            recs = [done[(cond, held_c, s, False)] for s in seed_list]
            vals.append(pd.DataFrame(np.mean([r["agree_slide"] for r in recs], axis=0), index=np.array(ids)[recs[0]["te"]], columns=list(MARKERS)))
        return pd.concat(vals)

    def auc_of(P, idx):
        return np.nanmean([auc_fast(P[m].to_numpy()[idx], Yd.loc[P.index, m].to_numpy()[idx]) for m in MARKERS])

    P3, Pp = per_patient("H3", seeds), per_patient("H1p", seeds)
    n = len(P3); base = np.arange(n)
    diff = auc_of(P3, base) - auc_of(Pp, base)
    bs = [auc_of(P3, b) - auc_of(Pp, b) for b in (rng.integers(0, n, n) for _ in range(1000))]
    lo, hi = np.percentile(bs, [2.5, 97.5])
    seed_d = [auc_of(per_patient("H3", [s]), base) - auc_of(per_patient("H1p", [s]), base) for s in seeds]
    sd = float(np.std(seed_d, ddof=1)) if len(seeds) > 1 else 0.0
    coh_of = pd.Series(coh, index=ids).loc[P3.index].to_numpy()
    per_c = {c: auc_of(P3, np.where(coh_of == c)[0]) - auc_of(Pp, np.where(coh_of == c)[0]) for c in cohorts}
    same_sign = int(sum(np.sign(v) == np.sign(diff) for v in per_c.values()))
    prim = dict(contrast="H3 minus H1p (slide query, agreement AUC)", diff=diff, lo=lo, hi=hi, seed_sd_of_diff=sd, cohorts_same_sign=same_sign,
                **{f"diff_{c}": v for c, v in per_c.items()}, primary_passes=bool(lo > 0 and diff > 2 * sd and same_sign >= 3))

    # ---- preservation / guardrails (5-fold over all patients; PCA on the training fold, Harmony on all rows for H3)
    from scipy.stats import spearmanr
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import silhouette_score
    from sklearn.model_selection import StratifiedKFold
    pres = []
    for cond in ("H1p", "H3"):
        for s in seeds:
            acc, own, lt, sil_c, sil_b, dc = [], [], [], [], [], []
            for tr, te in StratifiedKFold(5, shuffle=True, random_state=s).split(Sl, coh):
                Pg, Ps = pcs_and_harmony(cond, Gh, Sh, coh, tr, s)
                hg, hs = A.train_direct(Pg[tr], Ps[tr], dim=64, seed=s)
                Ztr = (A.embed(hg, Pg[tr]) + A.embed(hs, Ps[tr])) / 2; Zte = (A.embed(hg, Pg[te]) + A.embed(hs, Ps[te])) / 2
                acc.append((LogisticRegression(max_iter=2000).fit(Ztr, coh[tr]).predict(Zte) == coh[te]).mean())
                Sim = Zte @ Ztr.T
                own.append((coh[tr][np.argsort(-Sim, axis=1)[:, :K_NB]] == coh[te][:, None]).mean())
                nbx = np.argsort(-np.where(coh[tr][None, :] != coh[te][:, None], Sim, -np.inf), axis=1)[:, :K_NB]
                with np.errstate(all="ignore"):
                    Mx = np.nanmean(Y[tr][nbx], axis=1)
                lt.append(np.nanmean([auc_fast(Mx[:, j], Y[te][:, j]) for j in range(Y.shape[1])]))
                sil_c.append(silhouette_score(Zte, coh[te], metric="cosine"))
                yi = Y[te][:, 0]; ok = np.isfinite(yi)
                sil_b.append(silhouette_score(Zte[ok], yi[ok], metric="cosine"))
                rr = np.random.default_rng(s); a_, b_ = rr.integers(0, len(te), 5000), rr.integers(0, len(te), 5000)
                cross = coh[te][a_] != coh[te][b_]
                dc.append(spearmanr((1 - (Zte[a_] * Zte[b_]).sum(1))[cross], np.abs(Yc[te][a_] - Yc[te][b_]).mean(1)[cross])[0])
            pres.append(dict(cond=cond, seed=s, cohort_acc_mean_vector=np.mean(acc), own_cohort_neighbours=np.mean(own),
                             label_transfer_other_cohorts_auc=np.mean(lt), silhouette_cohort=np.mean(sil_c), silhouette_immune=np.mean(sil_b),
                             distance_vs_biology_spearman_cross_cohort=np.mean(dc)))
        print(f"  preservation {cond} done", flush=True)
    PR = pd.DataFrame(pres); safe_io.write_csv(PR, out / "preservation_h3.csv")
    m = PR.groupby("cond").mean(numeric_only=True); print(m.round(3).to_string())
    lift = L[~L.shuffled].groupby("cond").loco_lift.mean()
    guards = dict(label_transfer=m.loc["H3", "label_transfer_other_cohorts_auc"] - m.loc["H1p", "label_transfer_other_cohorts_auc"] >= -0.02,
                  silhouette_immune=m.loc["H3", "silhouette_immune"] - m.loc["H1p", "silhouette_immune"] >= -0.02,
                  distance_spearman=m.loc["H3", "distance_vs_biology_spearman_cross_cohort"] - m.loc["H1p", "distance_vs_biology_spearman_cross_cohort"] >= -0.02,
                  loco_lift=lift["H3"] - lift["H1p"] >= -0.2)
    prim.update({f"guard_{k}": bool(v) for k, v in guards.items()})
    prim["harmony_helps"] = bool(prim["primary_passes"] and all(guards.values()))
    safe_io.write_csv(pd.DataFrame([prim]), out / "primary_h3.csv")
    print("PRIMARY:", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in prim.items()}, flush=True)
    print("RUN 17 H3 COMPLETE" + (" (SMOKE)" if smoke else ""))


if __name__ == "__main__":
    main()
