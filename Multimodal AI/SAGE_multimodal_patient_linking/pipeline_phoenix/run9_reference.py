"""Run 9 (Nov 25): one reference table for alignment. The final pipeline and the alternatives tried over the project, all on the SAME patients,
folds, pools and metric, changing ONE thing at a time. TCGA-BLCA patients with gene, both slide types, methylation and miRNA.
Pairs: gene with frozen slide, diagnostic slide, methylation, miRNA. Random and held-out hospitals, 5 folds x 5 seeds, pools of 20 and 76.

Reference: KEEP backbone, hospital centering, log top 2,000 genes, PCA 64, linear heads, direct contrastive.
Groups: method (CCA, SOTAlign, TEMI-style, CoMM, shuffled), PCA size, centering, gene filter, slide encoder, head, unreduced (no alignment:
cosine of PCA features is undefined across modalities, so 'orthogonal map' = Procrustes is the no-contrastive baseline).
Not included: text-anchored (text embeddings are not on ICE), stain, pooling and hub (need other inputs; see notebooks 07, 12, 20).

Rule, fixed before running: a variant replaces the reference if its top-5 gain is >= 0.03, positive in >= 80% of folds, pool 20, random AND
held-out hospitals, on gene-frozen, AND it does not lose >= 0.03 on gene-methylation. About 20 variants are compared, so a winner needs a
fresh-split confirmation before it is adopted. Encoder rows on diagnostic slides are judged on gene-DX.

Usage: python run9_reference.py <out dir> <pair: slide_frozen|slide_DX|meth|mirna|summary> [--smoke]
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alignment_utils as A
import alt_aligners as AA
import comm_port as CM
import crosscohort_utils as CC
import omics_loaders as OL
import region_match_tcga as RM
import safe_io
import survival_crosscohort as SV
import tcga_preproc_check as TP
import tuning_utils as TU

MIRNA = os.environ.get("SAGE_TCGA_MIRNA", "")
REF = dict(enc="keep_backbone", center=True, top=2000, pca=64, hidden=None, method="direct")


def variants(pair):
    v = [("reference", "reference", {})]
    v += [("method", m, dict(method=m)) for m in ("cca", "sotalign", "temi_style", "comm", "procrustes", "shuffled")]
    v += [("pca", f"PCA {k}", dict(pca=k)) for k in (16, 32, 128)]
    v += [("centering", "no centering", dict(center=False))]
    v += [("genes", f"top {t or 'all'}", dict(top=t)) for t in (1000, 5000, None)]
    v += [("head", "one hidden layer, 128", dict(hidden=128))]
    encs = {"slide_frozen": ["keep", "uni"], "slide_DX": ["keep", "uni", "uni2h", "conch", "conch_backbone"]}.get(pair, [])
    return v + [("encoder", e, dict(enc=e)) for e in encs]


def slide(pair, enc):
    return TP.load_slide(enc) if pair == "slide_DX" else RM.frozen_table(SV.FROZEN, enc)[0]


def similarity(c, a_tr, b_tr, a_te, b_te, seed):
    m = c["method"]
    if m in ("sotalign", "temi_style"):
        return AA.similarity(m, a_tr, b_tr, a_te, b_te, seed)
    if m == "comm":
        za, zb = CM.single_views(CM.train_comm([a_tr, b_tr], seed=seed), [a_te, b_te])
        return za @ zb.T
    if m == "procrustes":
        n = lambda x: x / np.clip(np.linalg.norm(x, axis=1, keepdims=True), 1e-8, None)
        u, _, vt = np.linalg.svd(n(a_tr).T @ n(b_tr))
        return n(a_te) @ (u @ np.eye(u.shape[1], vt.shape[0]) @ vt) @ n(b_te).T
    if m == "direct" and c["hidden"]:
        ha, hb = A.train_direct(a_tr, b_tr, dim=64, hidden=c["hidden"], seed=seed)
        return A.embed(ha, a_te) @ A.embed(hb, b_te).T
    return CC.similarity(a_tr, b_tr, a_te, b_te, m, seed)


def run(pair, out, smoke):
    gene, fz, dx = TP.load_gene(True), slide("slide_frozen", "keep_backbone"), slide("slide_DX", "keep_backbone")
    meth = OL.load_methylation(TP.CBIO_DIR)
    mirna = pd.read_csv(MIRNA, index_col=0).rename(index=lambda s: s[:12])
    mirna = mirna[~mirna.index.duplicated()]
    ids = sorted(set(gene.index) & set(fz.index) & set(dx.index) & set(meth.index) & set(mirna.index))
    sites = np.array([p[5:7] for p in ids])
    print(f"{pair}: {len(ids)} patients, {len(set(sites))} hospitals", flush=True)
    fixed = {"meth": meth, "mirna": mirna}
    path = out / f"{pair}_folds.csv"
    old = pd.read_csv(path) if path.exists() else pd.DataFrame()
    parts, done = ([old] if len(old) else []), set(zip(old.variant, old.scheme, old.seed)) if len(old) else set()
    for group, name, ch in variants(pair):
        c = dict(REF, **ch)
        P = fixed[pair] if pair in fixed else slide(pair, c["enc"])
        xa, xb = gene.loc[ids].to_numpy(np.float64), P.loc[ids].to_numpy(np.float64)
        if c["center"]:
            xa, xb = TU.site_center(xa, sites), TU.site_center(xb, sites)
        for scheme in ("random", "site"):
            for seed in ((0,) if smoke else range(5)):
                if (name, scheme, seed) in done:
                    continue
                rows = []
                for fold, (tr, te) in enumerate(A.make_splits(np.arange(len(ids)), sites, scheme, 5, seed=seed)):
                    if smoke and fold:
                        break
                    ra, rb = A.Reducer(c["pca"], c["top"]).fit(xa[tr]), A.Reducer(c["pca"], 2000 if pair in fixed else None).fit(xb[tr])
                    S = similarity(c, ra.transform(xa[tr]), rb.transform(xb[tr]), ra.transform(xa[te]), rb.transform(xb[te]), seed)
                    for pool in (20, 76):
                        r = CC.pooled_top5(S, pool, seed=seed)
                        r["pool"] = pool
                        rows.append(dict(pair=pair, group=group, variant=name, scheme=scheme, seed=seed, fold=fold, n_patients=len(ids), **r))
                parts.append(pd.DataFrame(rows))
                safe_io.write_csv(pd.concat(parts, ignore_index=True), path)
        print(f"  {name} done", flush=True)
    print("RUN 9", pair, "COMPLETE", "(SMOKE)" if smoke else "")


def summary(out):
    res = pd.concat([pd.read_csv(out / f"{p}_folds.csv") for p in ("slide_frozen", "slide_DX", "meth", "mirna")], ignore_index=True).assign(method="direct")
    v = []
    for p, r in res.groupby("pair"):
        for x in r.variant.unique():
            if x != "reference":
                v.append(CC.verdict(CC.paired_gain(r, "variant", x, "reference")).assign(pair=p))
    v = pd.concat(v, ignore_index=True)
    safe_io.write_csv(v, out / "reference_verdicts.csv")
    t = res.groupby(["pair", "group", "variant", "scheme", "pool"]).lift.mean().reset_index()
    safe_io.write_csv(t, out / "reference_table.csv")
    print(t[t.pool == 20].pivot_table(index=["group", "variant"], columns=["pair", "scheme"], values="lift").round(2).to_string())
    print(t[t.pool == 76].pivot_table(index=["group", "variant"], columns=["pair", "scheme"], values="lift").round(1).to_string())
    k = v[(v.pool == 20)].set_index(["pair", "arm", "scheme"])
    for x in sorted(set(v.arm)):
        for judge in ("slide_frozen", "slide_DX"):
            try:
                win = k.loc[(judge, x)].passes.all()
                m = k.loc[("meth", x)]["mean"].min() if ("meth", x) in k.index else 0
            except KeyError:
                continue
            if win:
                print("CANDIDATE", judge, x, "replaces reference:", bool(m > -0.03))
    print(k.loc[["slide_frozen", "slide_DX"]][["mean", "share_pos", "passes"]].round(3).to_string())


if __name__ == "__main__":
    o = Path(sys.argv[1]); o.mkdir(parents=True, exist_ok=True)
    summary(o) if sys.argv[2] == "summary" else run(sys.argv[2], o, "--smoke" in sys.argv)
