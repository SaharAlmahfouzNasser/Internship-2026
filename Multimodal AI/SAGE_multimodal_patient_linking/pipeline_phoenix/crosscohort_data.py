"""One loader for the cohorts on the same slide pipeline (run 17): gene expression in ONE unit (log2(TPM + 1), protein-coding gene names,
GDC STAR files read the same way for every cohort) and KEEP-backbone slide vectors (mean of tile features), indexed by patient.

Cohorts: TCGA-BLCA (frozen; diagnostic kept separately), TCGA-KIRC (frozen), CPTAC-LUAD (primary-tumour files only), CGCI-HTMCP-CC.
"""
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

S = Path(os.path.expanduser("~/scratch"))


def star_tpm(path):
    d = pd.read_csv(path, sep="\t", comment="#")
    d = d[(d.gene_type == "protein_coding") & ~d.gene_id.str.startswith("N_")]
    return np.log2(d.groupby("gene_name")["tpm_unstranded"].sum() + 1)


def from_manifest(manifest, folder, keep_names=None):
    rows = {}
    for h in json.load(open(manifest)):
        if h.get("data_type") != "Gene Expression Quantification" or not h.get("cases"):
            continue
        if keep_names is not None and h["file_name"] not in keep_names:
            continue
        p = folder / h["file_name"]
        if p.exists():
            rows.setdefault(h["cases"][0]["submitter_id"], []).append(star_tpm(p))
    return pd.DataFrame({k: pd.concat(v, axis=1).mean(axis=1) for k, v in rows.items()}).T


def slides(order_csv, emb_npy, id_of):
    E = np.load(emb_npy)
    order = pd.read_csv(order_csv)["slide_id"].astype(str).tolist()
    assert len(order) == len(E)
    return pd.DataFrame(E, index=[id_of(s) for s in order]).groupby(level=0).mean()


def blca():
    g = from_manifest(S / "TCGA-BLCA-star" / "blca_star_manifest.json", S / "TCGA-BLCA-star" / "raw" / "Gene_Expression_Quantification")
    fz_dir = Path(os.environ.get("SAGE_FROZEN", S / "TCGA-BLCA-frozen" / "features_none"))
    fz = slides(fz_dir / "slide_order_keep.csv", fz_dir / "slide_embeddings_keep_backbone.npy", lambda s: s[:12])
    tum = [s for s in pd.read_csv(fz_dir / "slide_order_keep.csv").slide_id if s[13:15] == "01"]   # tumour frozen slides only
    E = np.load(fz_dir / "slide_embeddings_keep_backbone.npy"); order = pd.read_csv(fz_dir / "slide_order_keep.csv").slide_id.tolist()
    fz = pd.DataFrame(E[[order.index(s) for s in tum]], index=[s[:12] for s in tum]).groupby(level=0).mean()
    dx_dir = Path(os.environ.get("SAGE_TCGA_WSI", S / "phx_copy" / "sage_outputs" / "wsi" / "features_none"))
    dx = slides(dx_dir / "slide_order_keep.csv", dx_dir / "slide_embeddings_keep_backbone.npy", lambda s: s[:12])
    return g, fz, dx


def kirc():
    K = S / "TCGA-KIRC"
    g = from_manifest(K / "kirc_manifest.json", K / "raw" / "Gene_Expression_Quantification")
    fz = slides(K / "features_none" / "slide_order_keep.csv", K / "features_none" / "slide_embeddings_keep_backbone.npy", lambda s: s[:12])
    return g, fz


def cptac():
    import cptac_replication as CR
    D = S / "CPTAC-LUAD"
    keep = CR.tumour_file_names()
    g = from_manifest(D / "raw" / "manifest.json", D / "raw" / "Gene_Expression_Quantification", keep)
    smap = pd.read_csv(D / "slide_map.csv").set_index("slide_id").PatientID
    sl = slides(D / "features_none" / "slide_order_keep.csv", D / "features_none" / "slide_embeddings_keep_backbone.npy", lambda s: smap[s])
    return g, sl


def htmcp():
    D = S / "HTMCP-CC"
    g = from_manifest(D / "raw" / "manifest.json", D / "raw" / "Gene_Expression_Quantification")
    sl = slides(D / "features_none" / "slide_order_keep.csv", D / "features_none" / "slide_embeddings_keep_backbone.npy", lambda s: s[:17])
    return g, sl


def load_all():
    """Returns dict cohort -> (gene DataFrame, slide DataFrame) on patients with both, plus the BLCA diagnostic slides."""
    out = {}
    g, fz, dx = blca()
    out["TCGA-BLCA"] = (g, fz)
    out["TCGA-KIRC"] = kirc()
    out["CPTAC-LUAD"] = cptac()
    out["HTMCP-CC"] = htmcp()
    for k, (g, s) in list(out.items()):
        ids = sorted(set(g.index) & set(s.index))
        out[k] = (g.loc[ids], s.loc[ids])
        print(f"{k}: {len(ids)} patients with RNA and slide; genes {g.shape[1]}", flush=True)
    return out, dx


# ----------------------------------------------------------------------------- miRNA (run 19): log2(reads per million + 1)
def mirna_file(path):
    d = pd.read_csv(path, sep="\t")
    val = next(c for c in d.columns if "reads_per_million" in c.lower())
    return np.log2(d.groupby("miRNA_ID")[val].sum() + 1)


def mirna_from_manifest(manifest, folder, keep_names=None):
    rows = {}
    for h in json.load(open(manifest)):
        if h.get("data_type") != "miRNA Expression Quantification" or not h.get("cases"):
            continue
        if keep_names is not None and h["file_name"] not in keep_names:
            continue
        p = folder / h["file_name"]
        if p.exists():
            rows.setdefault(h["cases"][0]["submitter_id"], []).append(mirna_file(p))
    return pd.DataFrame({k: pd.concat(v, axis=1).mean(axis=1) for k, v in rows.items()}).T


def load_mirna():
    """cohort -> patients x miRNA (log2(RPM + 1))."""
    import cptac_replication as CR
    out = {}
    b = pd.read_csv(Path(os.environ.get("SAGE_TCGA_MIRNA", S / "phx_copy" / "omics_retrain" / "mirna_log1p_matrix.csv")), index_col=0)
    b.index = b.index.str[:12]
    out["TCGA-BLCA"] = (b[~b.index.duplicated()] / np.log(2))          # stored as ln(1 + RPM); converted to log2(1 + RPM)
    out["TCGA-KIRC"] = pd.read_csv(S / "TCGA-KIRC" / "matrices" / "mirna.csv", index_col=0)
    D = S / "CPTAC-LUAD"
    out["CPTAC-LUAD"] = mirna_from_manifest(D / "raw" / "manifest.json", D / "raw" / "miRNA_Expression_Quantification", CR.tumour_file_names())
    D = S / "HTMCP-CC"
    out["HTMCP-CC"] = mirna_from_manifest(D / "raw" / "manifest.json", D / "raw" / "miRNA_Expression_Quantification")
    for k, v in out.items():
        print(f"miRNA {k}: {v.shape}", flush=True)
    return out
