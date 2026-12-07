"""Extra replication pairs to complete the Result 4 table (Nov 19): gene <-> mutation and gene <-> copy number in TCGA-BLCA, HTMCP-CC
and CPTAC-LUAD, plus gene <-> miRNA and gene <-> protein (RPPA) in TCGA-BLCA. Same recipe as htmcp_replication.py / cptac_replication.py:
no centering, random 5-fold splits x 5 seeds, top 2,000 variance genes, PCA 64 (32 as sensitivity; capped below the partner's feature
count), direct + CCA + shuffled control, top-5 lift in pools of 20 and the whole test fold.

Partner features: mutation = binary non-silent calls for genes mutated in >= 3% of patients (all kept); copy number = gene-level values,
top 2,000 by variance (TCGA: cBioPortal GISTIC; GDC cohorts: log2 of ASCAT copy number / 2); miRNA = TCGA log1p matrix (top 2,000);
RPPA = all ~200 antibodies. The gene<->UNI-slide cells come from the earlier htmcp_replication.py / cptac_replication.py outputs.

Usage: python replication_extra.py <out dir>   (env SAGE_TCGA, SAGE_HTMCP_RAW, SAGE_CPTAC, SAGE_TCGA_MIRNA)
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cptac_replication as CP
import crosscohort_utils as CC
import htmcp_loaders as HL
import htmcp_replication as HR
import omics_loaders as OL
import safe_io

HTMCP_RAW = Path(os.environ.get("SAGE_HTMCP_RAW", "/path/to/scratch/HTMCP-CC/raw"))
CPTAC = Path(os.environ.get("SAGE_CPTAC", str(Path.home() / "scratch/CPTAC-LUAD")))
TCGA_MIRNA = os.environ.get("SAGE_TCGA_MIRNA", "/path/to/scratch/ice_import/omics_retrain/mirna_log1p_matrix.csv")


def cohorts():
    yield "TCGA-BLCA", lambda: {"gene": HR.tcga_gene(), "mut": OL.load_mutations(HR.TCGA), "cna": OL.load_cna(HR.TCGA),
                                "rppa": OL.load_rppa(HR.TCGA), "mirna": pd.read_csv(TCGA_MIRNA, index_col=0).rename(index=lambda s: s[:12])}
    yield "HTMCP-CC", lambda: {"gene": HL.load_gene(HTMCP_RAW), "mut": HL.load_mutations(HTMCP_RAW), "cna": HL.load_cna(HTMCP_RAW)}

    def cptac():
        keep = CP.tumour_file_names()
        base = HL.manifest
        HL.manifest = lambda r: base(r).pipe(lambda m: m[m.file.map(lambda p: Path(p).name in keep)])
        try:
            raw = CPTAC / "raw"
            return {"gene": HL.load_gene(raw), "mut": HL.load_mutations(raw), "cna": HL.load_cna(raw)}
        finally:
            HL.manifest = base
    yield "CPTAC-LUAD", cptac


def main():
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    only = set(sys.argv[2:])                      # optional cohort names, e.g. HTMCP-CC CPTAC-LUAD (a rerun keeps earlier folds)
    fpath = out / "replication_extra_folds.csv"
    parts = [pd.read_csv(fpath)[lambda d: ~d.cohort.isin(only)]] if only and fpath.exists() else []
    for name, load in cohorts():
        if only and name not in only:
            continue
        M = load()
        for k, v in M.items():
            print(f"{name} {k}: {v.shape}", flush=True)
        for b in ("mut", "cna", "mirna", "rppa"):
            if b not in M:
                continue
            ids = sorted(set(M["gene"].index) & set(M[b].index))
            if len(ids) < 30:                     # e.g. HTMCP-CC: the open mutation files belong to patients without RNA
                print(f"  {name} gene|{b}: skipped, only {len(ids)} patients with both", flush=True)
                continue
            xa, xb = M["gene"].loc[ids].to_numpy(np.float64), M[b].loc[ids].to_numpy(np.float64)
            for n_pca in (64, 32):
                k = min(n_pca, xb.shape[1] - 1)
                parts.append(CC.run_pair_cv(xa, xb, center_groups=None, scheme="random", seeds=(0, 1, 2, 3, 4), n_pca=k, top_a=2000,
                                            top_b=2000 if b in ("cna", "mirna") else None, pools=(20, None),
                                            meta=dict(cohort=name, pair=f"gene|{b}", n_pca=n_pca, n_patients=len(ids), n_features_b=xb.shape[1])))
                safe_io.write_csv(pd.concat(parts, ignore_index=True), fpath, index=False)
                print(f"  {name} gene|{b} PCA {n_pca}: done ({len(ids)} patients, {xb.shape[1]} features)", flush=True)
    res = pd.concat(parts, ignore_index=True)
    res["pool"] = res["pool"].where(res["pool"] == 20, "fold")
    summ = (res.groupby(["cohort", "pair", "n_pca", "method", "pool"])
            .agg(n_patients=("n_patients", "first"), n_test=("n_test", "mean"), top5=("top5", "mean"), lift=("lift", "mean"))
            .round(3).reset_index())
    safe_io.write_csv(summ, out / "replication_extra_summary.csv", index=False)
    print(summ[(summ.n_pca == 64) & (summ.method != "cca")].to_string(index=False))


if __name__ == "__main__":
    main()
