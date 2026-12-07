"""Other alignment methods vs ours, on the same features, folds, pools and controls (Nov 18 plan).

E1, within TCGA-BLCA: gene <-> slide (KEEP backbone) and gene <-> methylation; hospital centering, top 2,000 genes, PCA 64; random splits
   and whole hospitals held out; 5 folds x 3 seeds; top-5 lift in pools of 20 and 76. Methods: direct (ours), cca, sotalign (alpha 0.001,
   their default; and 0.1), temi_style, shuffled control. SOTAlign's unpaired data here = TCGA patients that have only one of the two
   modalities (few), passed through the fold's reducers.
E2, transfer TCGA -> CHIMERA (gene <-> slide, UNI, as in notebook 15): harmonized as before (shared top-2,000 TCGA genes, TCGA centered
   by hospital, CHIMERA by cohort A/B, each z-scored). CHIMERA is split in half (3 seeds): one half gives UNPAIRED gene vectors and slide
   vectors (pairing never used) for SOTAlign; the other half's pairs are scored. Methods: direct trained on TCGA only, sotalign
   (TCGA pairs + CHIMERA unpaired, alpha 0.001 and 0.1), temi_style (TCGA only), shuffled control. PCA 64 and 32.

Rules, fixed before running:
  E1: a method replaces direct only if mean top-5 gain >= 0.03 and positive in >= 80% of folds (pool 20), in both pairs and both schemes.
  E2: a method improves transfer only if its pool-76 lift beats direct's by >= 0.5 in all 3 seeds, with its shuffled control near chance.

Usage: python alt_align_run.py <out dir> [E1] [E2]
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alignment_utils as A
import alt_aligners as AA
import chimera_utils as CH
import crosscohort_utils as CC
import omics_loaders as OL
import safe_io
import tcga_preproc_check as TP
import tuning_utils as TU

CHIMERA_PREP = Path(os.environ.get("SAGE_CHIMERA_PREP", Path.home() / "multimodal_ai_sage" / "chimera_prepared"))
METHODS = ("direct", "cca", "shuffled", "sotalign", "sotalign_a0.1", "temi_style")


def sim(method, a_tr, b_tr, a_te, b_te, seed, a_unp=None, b_unp=None):
    if method in ("direct", "cca", "shuffled"):
        return CC.similarity(a_tr, b_tr, a_te, b_te, method, seed)
    if method == "sotalign_a0.1":
        return AA.similarity("sotalign", a_tr, b_tr, a_te, b_te, seed, a_unp, b_unp, alpha=0.1)
    if method == "sotalign":
        return AA.similarity("sotalign", a_tr, b_tr, a_te, b_te, seed, a_unp, b_unp, alpha=0.001)
    return AA.similarity(method, a_tr, b_tr, a_te, b_te, seed)


def e1(out):
    gene = TP.load_gene(True)
    partners = {"slide": TP.load_slide("keep_backbone"), "meth": OL.load_methylation(TP.CBIO_DIR)}
    rows, fpath = [], out / "e1_folds.csv"
    for pname, other in partners.items():
        ids = sorted(set(gene.index) & set(other.index))
        only_a = sorted(set(gene.index) - set(other.index))
        only_b = sorted(set(other.index) - set(gene.index))
        sites = np.array([p[5:7] for p in ids])
        xa = TU.site_center(gene.loc[ids].to_numpy(np.float64), sites)
        xb = TU.site_center(other.loc[ids].to_numpy(np.float64), sites)
        # single-modality patients: centered with their own hospital's mean where possible (unsupervised, label only)
        ua = TU.site_center(gene.loc[only_a].to_numpy(np.float64), np.array([p[5:7] for p in only_a])) if only_a else None
        ub = TU.site_center(other.loc[only_b].to_numpy(np.float64), np.array([p[5:7] for p in only_b])) if only_b else None
        print(f"E1 gene|{pname}: {len(ids)} paired, unpaired gene-only {len(only_a)}, {pname}-only {len(only_b)}", flush=True)
        for scheme in ("random", "site"):
            for seed in (0, 1, 2):
                for fold, (tr, te) in enumerate(A.make_splits(np.arange(len(ids)), sites, scheme, 5, seed=seed)):
                    ra, rb = A.Reducer(64, 2000).fit(xa[tr]), A.Reducer(64, None).fit(xb[tr])
                    a_tr, a_te, b_tr, b_te = ra.transform(xa[tr]), ra.transform(xa[te]), rb.transform(xb[tr]), rb.transform(xb[te])
                    a_u = ra.transform(ua) if ua is not None and len(ua) > 1 else None
                    b_u = rb.transform(ub) if ub is not None and len(ub) > 1 else None
                    for m in METHODS:
                        S = sim(m, a_tr, b_tr, a_te, b_te, seed, a_u, b_u)
                        for p in (20, 76):
                            rows.append(dict(exp="E1", pair=f"gene|{pname}", scheme=scheme, seed=seed, fold=fold, method=m,
                                             n_test=len(te), **CC.pooled_top5(S, p, seed=seed)))
                safe_io.write_csv(pd.DataFrame(rows), fpath, index=False)
                print(f"  {pname} {scheme} seed {seed}: done", flush=True)
    res = pd.DataFrame(rows)
    ver = []
    for pair in res.pair.unique():
        r = res[res.pair == pair]
        for m in METHODS:
            if m != "direct":
                ver.append(CC.verdict(CC.paired_gain(r, "method", m, "direct", keys=("scheme", "seed", "fold", "pool"))).assign(pair=pair))
    ver = pd.concat(ver, ignore_index=True)
    safe_io.write_csv(ver, out / "e1_verdict.csv", index=False)
    summ = res.groupby(["pair", "scheme", "method", "pool"])[["top5", "lift"]].mean().round(3).reset_index()
    safe_io.write_csv(summ, out / "e1_summary.csv", index=False)
    print(summ[summ.pool == 20].to_string(index=False))
    d = ver[ver.pool == 20]
    print(d[["pair", "arm", "scheme", "mean", "share_pos", "passes"]].to_string(index=False))


def e2(out):
    src_gene = TP.load_gene(True)
    src_slide = TP.load_slide("uni")
    ids = sorted(set(src_gene.index) & set(src_slide.index))
    sites = np.array([p[5:7] for p in ids])
    tg = pd.read_csv(CHIMERA_PREP / "chimera_rna.csv", index_col=0)
    ts = pd.read_csv(CHIMERA_PREP / "chimera_uni_mean.csv", index_col=0)
    clin = pd.read_csv(CHIMERA_PREP / "chimera_clinical.csv", index_col=0)
    tid = sorted(set(tg.index) & set(ts.index))
    genes = CH.shared_top_genes(src_gene.loc[ids], tg.loc[tid], 2000)
    SG, SS, TG, TS = CH.harmonize(src_gene.loc[ids, genes].to_numpy(), src_slide.loc[ids].to_numpy(), sites,
                                  tg.loc[tid, genes].to_numpy(), ts.loc[tid].to_numpy(), tgt_groups=clin.loc[tid, "cohort"].to_numpy())
    print(f"E2: TCGA {len(ids)} pairs, CHIMERA {len(tid)} patients, {len(genes)} shared genes", flush=True)
    rows = []
    for n_pca in (64, 32):
        ra, rb = A.Reducer(n_pca, None).fit(SG), A.Reducer(n_pca, None).fit(SS)
        a_src, b_src = ra.transform(SG), rb.transform(SS)
        for seed in (0, 1, 2):
            rng = np.random.default_rng(seed)
            perm = rng.permutation(len(tid))
            unp, ev = perm[: len(tid) // 2], perm[len(tid) // 2:]
            a_u = ra.transform(TG[rng.permutation(unp)])          # gene vectors and slide vectors of the unpaired half,
            b_u = rb.transform(TS[rng.permutation(unp)])          # each in its own random order: pairing is never used
            a_ev, b_ev = ra.transform(TG[ev]), rb.transform(TS[ev])
            for m in METHODS:
                if m == "cca":
                    S = A.cca_similarity(a_src, b_src, a_ev, b_ev, CC.CFG["cca_comp"])
                else:
                    S = sim(m, a_src, b_src, a_ev, b_ev, seed, a_u, b_u)
                for p in (20, 76):
                    rows.append(dict(exp="E2", n_pca=n_pca, seed=seed, method=m, n_eval=len(ev), **CC.pooled_top5(S, p, seed=seed)))
            safe_io.write_csv(pd.DataFrame(rows), out / "e2_rows.csv", index=False)
            print(f"  PCA {n_pca} seed {seed}: done", flush=True)
    res = pd.DataFrame(rows)
    summ = res.groupby(["n_pca", "method", "pool"])[["top5", "lift"]].agg(["mean", "min", "max"]).round(3)
    safe_io.write_csv(summ.reset_index(), out / "e2_summary.csv", index=False)
    print(summ.to_string())
    r76 = res[res.pool == 76].pivot_table(index=["n_pca", "seed"], columns="method", values="lift")
    for m in METHODS:
        if m not in ("direct", "shuffled"):
            ok = bool(((r76[m] - r76["direct"]) >= 0.5).all())
            print(f"E2 {m} improves transfer over direct (>= 0.5 lift at pool 76 in every seed and PCA size): {ok}")


def main():
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    which = sys.argv[2:] or ["E1", "E2"]
    if "E2" in which:
        e2(out)
    if "E1" in which:
        e1(out)


if __name__ == "__main__":
    main()
