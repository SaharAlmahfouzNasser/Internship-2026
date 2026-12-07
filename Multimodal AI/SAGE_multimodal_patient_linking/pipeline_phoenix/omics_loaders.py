"""Loaders that turn each omics file into one table per modality: rows = patients (12-character TCGA barcode), columns = features.
Used by notebook 04 for modality-to-modality alignment. Everything here is unsupervised cleaning (no labels, no pairing information).
"""
from pathlib import Path

import numpy as np
import pandas as pd

NONSILENT = {"Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "In_Frame_Del",
             "In_Frame_Ins", "Translation_Start_Site", "Nonstop_Mutation"}


def _patients(df):
    """Columns are sample barcodes; collapse to patients (mean if a patient has several samples)."""
    df = df.copy()
    df.index = df.index.astype(str).str[:12]
    return df.groupby(level=0).mean()


def clean(df, max_nan=0.2):
    """Drop features missing in more than max_nan of patients, fill the rest with the feature mean, drop constant features."""
    df = df.loc[:, df.isna().mean() <= max_nan]
    df = df.fillna(df.mean())
    return df.loc[:, df.std() > 0]


def load_matrix(path, id_cols=2, feature_col=0, transform=None):
    """cBioPortal-style table: feature id column(s) first, then one column per sample. Returns patients x features."""
    raw = pd.read_csv(path, sep="\t", comment="#", low_memory=False)
    raw = raw.dropna(subset=[raw.columns[feature_col]]).drop_duplicates(raw.columns[feature_col])
    raw = raw.set_index(raw.columns[feature_col]).drop(columns=list(raw.columns[1:id_cols]))
    raw = raw.apply(pd.to_numeric, errors="coerce")
    df = raw.T
    if transform is not None:
        df = transform(df)
    return _patients(df)


def load_methylation(cbio_dir):
    return clean(load_matrix(Path(cbio_dir) / "data_methylation_hm450.txt", id_cols=2))


def load_cna(cbio_dir):
    df = load_matrix(Path(cbio_dir) / "data_cna.txt", id_cols=2)
    return clean(df.fillna(0.0))


def load_rppa(cbio_dir):
    return clean(load_matrix(Path(cbio_dir) / "data_rppa.txt", id_cols=1))


def load_mutations(cbio_dir, min_frac=0.03):
    """Binary patient x gene matrix of non-silent mutations, for genes mutated in at least min_frac of sequenced patients."""
    cbio_dir = Path(cbio_dir)
    sequenced = []
    for line in open(cbio_dir / "case_lists" / "cases_sequenced.txt"):
        if line.startswith("case_list_ids:"):
            sequenced = sorted({x[:12] for x in line.split(":", 1)[1].split()})
    maf = pd.read_csv(cbio_dir / "data_mutations.txt", sep="\t", comment="#", low_memory=False,
                      usecols=["Hugo_Symbol", "Tumor_Sample_Barcode", "Variant_Classification"])
    maf = maf[maf.Variant_Classification.isin(NONSILENT)]
    maf["patient"] = maf.Tumor_Sample_Barcode.str[:12]
    mat = pd.crosstab(maf.patient, maf.Hugo_Symbol).clip(upper=1).reindex(sequenced).fillna(0)
    keep = mat.mean() >= min_frac
    return mat.loc[:, keep].astype(float)


def load_mirna(mirna_dir, manifest_tsv, map_csv):
    """miRNA: one quantification file per sample under mirna_dir/<file id>/<file name> (GDC download). Patient ids come from a
    file-id -> patient mapping, cached in map_csv (resolved through the GDC API the first time; needs internet).
    Uses log1p(reads per million) from the *miRNA quantification* files and skips isoform files.
    NOT TESTED on the real files (format not inspected) -- see the check cell in notebook 04."""
    mirna_dir = Path(mirna_dir)
    man = pd.read_csv(manifest_tsv, sep="\t", header=None, names=["id", "name", "md5"])
    man = man[~man.name.str.contains("isoform", case=False)]
    map_csv = Path(map_csv)
    if map_csv.exists():
        mp = pd.read_csv(map_csv, index_col=0).iloc[:, 0].to_dict()
    else:
        import requests
        mp = {}
        ids = man["id"].tolist()
        for i in range(0, len(ids), 500):
            batch = ids[i:i + 500]
            body = {"filters": {"op": "in", "content": {"field": "files.file_id", "value": batch}},
                    "fields": "file_id,cases.submitter_id", "format": "json", "size": str(len(batch))}
            resp = requests.post("https://api.gdc.cancer.gov/files", json=body, timeout=60)
            resp.raise_for_status()
            for hit in resp.json()["data"]["hits"]:
                if hit.get("cases"):
                    mp[hit["file_id"]] = hit["cases"][0]["submitter_id"]
        pd.Series(mp, name="patient").to_csv(map_csv)
    cols = {}
    for r in man.itertuples():
        f = mirna_dir / r.id / r.name
        if r.id not in mp or not f.exists():
            continue
        df = pd.read_csv(f, sep="\t")
        val = next((c for c in df.columns if "reads_per_million" in c.lower()), None)
        idc = next((c for c in df.columns if c.lower() in ("mirna_id", "mirna_name", "mirna")), None)
        if val is None or idc is None:
            continue
        cols.setdefault(mp[r.id], []).append(df.groupby(idc)[val].sum())
    if not cols:
        raise RuntimeError("no usable miRNA quantification files found (check file names and columns)")
    table = pd.DataFrame({p: pd.concat(s, axis=1).mean(axis=1) for p, s in cols.items()}).T
    return clean(np.log1p(table))
