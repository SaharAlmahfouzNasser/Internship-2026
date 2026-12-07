"""Replication on CGCI-HTMCP-CC (HIV+ cervical cancer, GDC): do our TCGA-BLCA alignment results hold in another cohort?

Same recipe as TCGA (crosscohort_utils.run_pair_cv): top 2,000 variance features on the gene side, PCA 64 (32 as sensitivity),
direct contrastive + CCA + shuffled control, random 5-fold splits x 5 seeds, top-5 lift in pools of 20 and the whole test fold.
Pairs: gene<->methylation (positive control), gene<->slide (KEEP backbone, UNI), gene<->miRNA.
Differences from TCGA that cannot be removed (also listed on the Nov 19 page):
  - no hospital centering: one programme, no hospital label. TCGA is rerun here both centered and uncentered for a fair comparison.
  - RNA: GDC STAR TPM (log1p) vs cBioPortal RSEM (log1p) for TCGA.
  - methylation: probe-level EPIC betas (top 2,000 variance probes) vs cBioPortal gene-level 450k for TCGA (no EPIC probe-to-gene
    manifest on the cluster; top-variance probes are used instead of the planned gene-level mapping).
  - slides: H&E encoded on ICE with the same TRIDENT settings, tile size, cap and encoder code; patients with two H&E files averaged.

Usage: python htmcp_replication.py <htmcp raw dir> <htmcp features dir> <out dir> [--check]
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import crosscohort_utils as CC
import htmcp_loaders as HL
import omics_loaders as OL
import safe_io

TCGA = Path(os.environ.get("SAGE_TCGA", "/path/to/scratch/TCGA-BLCA")) / "blca_tcga_pub_2017"
TCGA_WSI = Path(os.environ.get("SAGE_TCGA_WSI", "/path/to/scratch/sage_outputs/wsi/features_none"))


def slide_table(feat_dir, variant, id_len):
    E = np.load(Path(feat_dir) / f"slide_embeddings_{variant}.npy")
    order = pd.read_csv(Path(feat_dir) / f"slide_order_{variant.replace('_backbone', '')}.csv")["slide_id"].tolist()
    assert len(order) == len(E), f"{variant}: order and embeddings disagree"
    return pd.DataFrame(E, index=[s[:id_len] for s in order]).groupby(level=0).mean()


def tcga_gene():
    m = pd.read_csv(TCGA / "data_mrna_seq_v2_rsem.txt", sep="\t", comment="#", low_memory=False)
    m = m.drop(columns=["Entrez_Gene_Id"]).dropna(subset=["Hugo_Symbol"]).drop_duplicates("Hugo_Symbol").set_index("Hugo_Symbol")
    g = np.log1p(m.astype(float)).T
    g.index = g.index.str[:12]
    return g


def main():
    raw, feat, out = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    H = HL.load_all(raw)                                  # gene, mirna, meth, mut, cna
    for v in ("keep_backbone", "uni"):
        if (Path(feat) / f"slide_embeddings_{v}.npy").exists():
            H[f"slide_{v}"] = slide_table(feat, v, 17)    # HTMCP-03-06-02007
            print(f"slide_{v}: {H[f'slide_{v}'].shape}")
    clin = HL.load_clinical(out / "htmcp_clinical.csv")
    print("clinical:", clin.shape, "| deaths", int(clin.event.sum()))
    pairs = [(a, b) for a, b in [("gene", "meth"), ("gene", "slide_keep_backbone"), ("gene", "slide_uni"), ("gene", "mirna")]
             if a in H and b in H]
    for a, b in pairs:
        print(f"{a}|{b}: {len(set(H[a].index) & set(H[b].index))} patients with both")
    if "--check" in sys.argv:
        return
    T = {"gene": tcga_gene(), "meth": OL.load_methylation(TCGA), "slide_keep_backbone": slide_table(TCGA_WSI, "keep_backbone", 12),
         "slide_uni": slide_table(TCGA_WSI, "uni", 12)}
    parts, fpath = [], out / "replication_folds.csv"
    for cohort, M in (("HTMCP-CC", H), ("TCGA-BLCA", T)):
        for a, b in pairs:
            if a not in M or b not in M:
                continue
            ids = sorted(set(M[a].index) & set(M[b].index))
            sites = np.array([p[5:7] for p in ids]) if cohort == "TCGA-BLCA" else None
            for centered in ((False, True) if cohort == "TCGA-BLCA" else (False,)):
                for n_pca in (64, 32):
                    parts.append(CC.run_pair_cv(M[a].loc[ids].to_numpy(), M[b].loc[ids].to_numpy(),
                                                center_groups=sites if centered else None, scheme="random", seeds=(0, 1, 2, 3, 4),
                                                n_pca=n_pca, top_a=2000, top_b=2000 if b in ("meth", "mirna") else None,
                                                pools=(20, None),
                                                meta=dict(cohort=cohort, pair=f"{a}|{b}", centered=centered, n_pca=n_pca, n_patients=len(ids))))
                    safe_io.write_csv(pd.concat(parts, ignore_index=True), fpath, index=False)
                    print(f"  {cohort} {a}|{b} centered={centered} PCA {n_pca}: done ({len(ids)} patients)", flush=True)
    res = pd.concat(parts, ignore_index=True)
    res["pool"] = res["pool"].where(res["pool"] == 20, "fold")
    summ = (res.groupby(["pair", "cohort", "centered", "n_pca", "method", "pool"])
               .agg(n_patients=("n_patients", "first"), n_test=("n_test", "mean"), top5=("top5", "mean"), chance=("chance", "mean"),
                    lift=("lift", "mean"), lift_sd=("lift", "std")).round(3).reset_index())
    safe_io.write_csv(summ, out / "replication_summary.csv", index=False)
    print(summ[(summ.method != "cca") & (summ.n_pca == 64)].to_string(index=False))


if __name__ == "__main__":
    main()
