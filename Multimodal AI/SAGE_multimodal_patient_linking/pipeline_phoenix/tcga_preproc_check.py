"""Step 3 of the cross-cohort plan: are 'top 2,000 variance genes' and 'log1p of RSEM' good fixed choices before alignment?
Never varied in notebooks 02 to 21. Run once on TCGA-BLCA so every cohort then uses whichever wins.

Variants of the gene-expression input: top 1,000 / 2,000 / 5,000 / all genes, each with log1p(RSEM) and raw RSEM (8 variants).
Pairs: gene <-> slide (KEEP backbone, the TCGA default) and gene <-> methylation (control pair). Agreed recipe otherwise: hospital
centering, PCA 64, direct contrastive and CCA, shuffled control; random splits and whole hospitals held out; 5 folds x 3 seeds;
top-5 lift in pools of 20 and 76.

Rule, fixed before running: a variant replaces the current choice (2,000 genes, log) only if its mean top-5 gain over the current
choice is >= 0.03 and positive in >= 80% of folds, for direct alignment, pool 20, in BOTH pairs and BOTH split schemes.

Usage: python tcga_preproc_check.py <out dir>
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import crosscohort_utils as CC
import omics_loaders as OL
import safe_io

S = Path(os.environ.get("SAGE_TCGA", "/path/to/scratch/TCGA-BLCA"))   # env vars let the same code run on ICE
CBIO_DIR = S / "blca_tcga_pub_2017"
WSI_DIR = Path(os.environ.get("SAGE_TCGA_WSI", "/path/to/scratch/sage_outputs/wsi/features_none"))
TOPS = (1000, 2000, 5000, None)
CURRENT = "log_2000"


def load_gene(log=True):
    m = pd.read_csv(CBIO_DIR / "data_mrna_seq_v2_rsem.txt", sep="\t", comment="#", low_memory=False)
    m = m.drop(columns=["Entrez_Gene_Id"]).dropna(subset=["Hugo_Symbol"]).drop_duplicates("Hugo_Symbol").set_index("Hugo_Symbol").astype(float)
    g = (np.log1p(m) if log else m).T
    g.index = g.index.str[:12]
    return g.loc[:, g.std() > 0]


def load_slide(variant="keep_backbone"):
    E = np.load(WSI_DIR / f"slide_embeddings_{variant}.npy")
    order = pd.read_csv(WSI_DIR / f"slide_order_{variant.replace('_backbone', '')}.csv")["slide_id"].tolist()
    return pd.DataFrame(E, index=[s[:12] for s in order]).groupby(level=0).mean()


def main():
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    genes = {"log": load_gene(True), "raw": load_gene(False)}
    partners = {"slide": load_slide(), "meth": OL.load_methylation(CBIO_DIR)}
    parts, fpath = [], out / "preproc_folds.csv"
    for pname, other in partners.items():
        ids = sorted(set(genes["log"].index) & set(other.index))
        sites = np.array([p[5:7] for p in ids])
        print(f"gene <-> {pname}: {len(ids)} patients, {len(set(sites))} hospitals", flush=True)
        for tname, g in genes.items():
            for top in TOPS:
                variant = f"{tname}_{top or 'all'}"
                for scheme in ("random", "site"):
                    parts.append(CC.run_pair_cv(g.loc[ids].to_numpy(), other.loc[ids].to_numpy(), center_groups=sites, split_groups=sites,
                                                scheme=scheme, seeds=(0, 1, 2), n_pca=64, top_a=top, pools=(20, 76),
                                                meta=dict(pair=f"gene|{pname}", variant=variant, n_patients=len(ids))))
                    safe_io.write_csv(pd.concat(parts, ignore_index=True), fpath, index=False)
                print(f"  {pname} {variant}: done", flush=True)
    res = pd.concat(parts, ignore_index=True)
    summ = res.groupby(["pair", "variant", "scheme", "method", "pool"])[["top5", "lift"]].mean().round(3).reset_index()
    safe_io.write_csv(summ, out / "preproc_summary.csv", index=False)
    vers = []
    for pair in res.pair.unique():
        r = res[res.pair == pair]
        for v in r.variant.unique():
            if v != CURRENT:
                vers.append(CC.verdict(CC.paired_gain(r, "variant", v, CURRENT)).assign(pair=pair))
    ver = pd.concat(vers, ignore_index=True)
    safe_io.write_csv(ver, out / "preproc_verdict.csv", index=False)
    d = ver[(ver.method == "direct") & (ver.pool == 20)]
    print(d.to_string(index=False))
    winners = d.groupby("arm").passes.agg(lambda x: bool(x.all()) and len(x) == 4)
    print("VARIANTS THAT REPLACE log_2000 (pass in both pairs and both schemes):", [a for a, w in winners.items() if w] or "none")


if __name__ == "__main__":
    main()
