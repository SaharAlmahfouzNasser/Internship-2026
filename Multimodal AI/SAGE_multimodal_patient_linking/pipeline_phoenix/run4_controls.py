"""Run 4 (Nov 25): two missing controls. TCGA-BLCA, hospital-centered, KEEP backbone.

4a raw 64-d control (survival). Is the aligned vector good because it is aligned, or only because it is compact? Same patients, Cox test of
   section 3b: aligned mean vector vs raw features reduced to 64-d (PCA 64 per modality, concatenated, PCA 64), both unsupervised and
   fitted on all patients. Inputs gene+DX slide and gene+frozen slide. Cox gets the first 10 components (main) or all 64 (sensitivity).
   Rule: alignment adds something beyond compactness if aligned - raw >= 0.02 C-index, positive in >= 80% of folds (10 components).
4b nonlinear heads (retrieval). Linear head vs one hidden layer (128 or 256 units), same loss and training settings; gene with DX slide,
   frozen slide, methylation, RPPA; random and held-out hospitals; 5 folds x 5 seeds; pools of 20 and 76.
   Rule: nonlinear is better if top-5 gain >= 0.03, positive in >= 80% of folds, in both schemes (pool 20), for that pair.

Usage: python run4_controls.py <out dir> [--smoke]
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alignment_utils as A
import chimera_utils as CH
import comm_run as CR
import crosscohort_utils as CC
import omics_loaders as OL
import region_match_tcga as RM
import safe_io
import survival_crosscohort as SV
import tcga_preproc_check as TP
import tuning_utils as TU


def raw64(xa, xb):
    z = CR.concat(xa, xb)
    return A.Reducer(64, None).fit(z).transform(z)


def part_a(out):
    clin, G, D, F = CR.tcga_data()
    rng = np.random.default_rng(0)
    E = {"aligned_DX": SV.aligned_mean(G, D), "raw64_DX": raw64(G, D), "aligned_frozen": SV.aligned_mean(G, F), "raw64_frozen": raw64(G, F),
         "raw64_gene": A.Reducer(64, 2000).fit(G).transform(G), "random": rng.normal(size=(len(G), 64))}
    parts = []
    for k in (10, 64):
        for name, e in E.items():
            b = CH.cox_benchmark(clin, np.asarray(e, float), "time", "event", k_pcs=k, penalizer=1.0, n_splits=5, n_rep=5)
            parts.append(b.assign(k=k, embedding=name, gain=b.clinical_plus_embedding - b.clinical))
        safe_io.write_csv(pd.concat(parts), out / "raw64_survival_folds.csv")
    res = pd.concat(parts)
    rows = []
    for k, r in res.groupby("k"):
        t = r.set_index(["rep", "fold", "embedding"]).gain.unstack()
        for x, y in (("aligned_DX", "raw64_DX"), ("aligned_frozen", "raw64_frozen"), ("aligned_frozen", "raw64_gene"), ("raw64_frozen", "raw64_gene"),
                     ("aligned_DX", "random"), ("aligned_frozen", "random"), ("raw64_DX", "random"), ("raw64_frozen", "random"), ("raw64_gene", "random")):
            v = t[x] - t[y]
            rows.append(dict(k=k, contrast=f"{x} minus {y}", mean=v.mean(), share=(v > 0).mean(), passes=bool(v.mean() >= 0.02 and (v > 0).mean() >= 0.8)))
    s = pd.DataFrame(rows)
    safe_io.write_csv(s, out / "raw64_summary.csv")
    print(res.groupby(["k", "embedding"])[["clinical", "clinical_plus_embedding"]].mean().round(3).to_string())
    print(s.round(3).to_string(index=False), flush=True)


def part_b(out, smoke):
    gene, fz = TP.load_gene(True), RM.frozen_table(SV.FROZEN, "keep_backbone")[0]
    partners = {"slide_DX": TP.load_slide("keep_backbone"), "slide_frozen": fz, "meth": OL.load_methylation(TP.CBIO_DIR), "rppa": OL.load_rppa(TP.CBIO_DIR)}
    base = set(gene.index) & set(partners["slide_DX"].index) & set(fz.index)
    path = out / "heads_folds.csv"
    prev = pd.read_csv(path) if path.exists() else pd.DataFrame()
    parts = [prev] if len(prev) else []
    done = set(zip(prev.pair, prev.scheme, prev.seed, prev.fold)) if len(prev) else set()
    for name, P in partners.items():
        ids = sorted((base if name.startswith("slide") else set(gene.index)) & set(P.index))
        sites = np.array([p[5:7] for p in ids])
        xa, xb = (TU.site_center(x.loc[ids].to_numpy(np.float64), sites) for x in (gene, P))
        for scheme in ("random", "site"):
            for seed in ((0,) if smoke else range(5)):
                for fold, (tr, te) in enumerate(A.make_splits(np.arange(len(ids)), sites, scheme, 5, seed=seed)):
                    if (f"gene|{name}", scheme, seed, fold) in done or (smoke and fold > 1):
                        continue
                    ra, rb = A.Reducer(64, 2000).fit(xa[tr]), A.Reducer(64, 2000 if name == "meth" else None).fit(xb[tr])
                    a_tr, a_te, b_tr, b_te = ra.transform(xa[tr]), ra.transform(xa[te]), rb.transform(xb[tr]), rb.transform(xb[te])
                    rows = []
                    for head, h, sh in (("linear", None, 0), ("mlp128", 128, 0), ("mlp256", 256, 0), ("mlp256_shuffled", 256, 1)):
                        b = b_tr[np.random.default_rng(seed).permutation(len(b_tr))] if sh else b_tr
                        ha, hb = A.train_direct(a_tr, b, dim=64, hidden=h, seed=seed)
                        S = A.embed(ha, a_te) @ A.embed(hb, b_te).T
                        for pool in (20, 76):
                            r = CC.pooled_top5(S, pool, seed=seed)
                            r["pool"] = pool
                            rows.append(dict(pair=f"gene|{name}", scheme=scheme, seed=seed, fold=fold, head=head, method="direct", n_patients=len(ids), **r))
                    parts.append(pd.DataFrame(rows))
                    safe_io.write_csv(pd.concat(parts, ignore_index=True), path)
            print(f"  gene|{name} {scheme}: done", flush=True)
    res = pd.concat(parts, ignore_index=True)
    ver = pd.concat([CC.verdict(CC.paired_gain(r, "head", h, "linear")).assign(pair=p) for p, r in res.groupby("pair") for h in ("mlp128", "mlp256")])
    safe_io.write_csv(ver, out / "heads_verdict.csv")
    print(res.groupby(["pair", "scheme", "pool", "head"]).lift.mean().unstack("head").round(2).to_string())
    print(ver[ver.pool == 20].round(3).to_string(index=False))


if __name__ == "__main__":
    o = Path(sys.argv[1]); o.mkdir(parents=True, exist_ok=True)
    sm = "--smoke" in sys.argv
    part_a(o)
    part_b(o, sm)
    print("RUN 4 COMPLETE" + (" (SMOKE: do not read against the rules)" if sm else ""))
