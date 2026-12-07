"""Loaders for the CGCI-HTMCP-CC cohort (HIV+ cervical cancer, GDC), downloaded by download_htmcp_cc.py into
<raw>/<Data_Type>/<file name> with <raw>/manifest.json. Each loader returns rows = patients (GDC submitter id, e.g.
HTMCP-03-06-02120), columns = features, using the same cleaning as omics_loaders so the alignment code runs unchanged.

Transforms are chosen to match the TCGA-BLCA inputs as closely as the GDC formats allow:
  gene   log1p(TPM) per gene symbol (TCGA used log1p of cBioPortal RSEM; both are per-sample normalised expression)
  mirna  log1p(reads per million) (same as omics_loaders.load_mirna)
  meth   probe-level beta values, EPIC array (TCGA used cBioPortal's gene-level hm450 table, so features differ)
  mut    binary non-silent mutations per gene (same rule as omics_loaders.load_mutations)
  cna    GDC gene-level copy number (absolute copy number, log2(cn/2) applied)
Clinical and survival come from the GDC cases API (cached to a CSV the first time; needs internet).
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

from omics_loaders import NONSILENT, clean

PROJECT = "CGCI-HTMCP-CC"


def manifest(raw_dir):
    """file name -> patient, data type; only files that finished downloading (no .part)."""
    raw_dir = Path(raw_dir)
    hits = json.load(open(raw_dir / "manifest.json"))
    rows = []
    for h in hits:
        f = raw_dir / h["data_type"].replace(" ", "_") / h["file_name"]
        rows.append(dict(file=f, data_type=h["data_type"], patient=h["cases"][0]["submitter_id"], on_disk=f.exists()))
    return pd.DataFrame(rows)


def _files(raw_dir, data_type):
    m = manifest(raw_dir)
    m = m[m.data_type == data_type]
    if not m.on_disk.any():
        raise RuntimeError(f"no {data_type} files on disk yet under {raw_dir}")
    return m[m.on_disk]


def _per_patient(series_by_file):
    """{(patient, file): Series} -> patients x features, averaging replicate files of the same patient."""
    by_p = {}
    for (p, _), s in series_by_file.items():
        by_p.setdefault(p, []).append(s)
    return pd.DataFrame({p: pd.concat(v, axis=1).mean(axis=1) for p, v in by_p.items()}).T


def load_gene(raw_dir, gene_types=("protein_coding",)):
    out = {}
    for r in _files(raw_dir, "Gene Expression Quantification").itertuples():
        df = pd.read_csv(r.file, sep="\t", comment="#")
        df = df[~df.gene_id.str.startswith("N_")]                 # STAR summary rows
        if gene_types:
            df = df[df.gene_type.isin(gene_types)]
        out[(r.patient, r.file.name)] = df.groupby("gene_name")["tpm_unstranded"].sum()
    return clean(np.log1p(_per_patient(out)))


def load_mirna(raw_dir):
    out = {}
    for r in _files(raw_dir, "miRNA Expression Quantification").itertuples():
        df = pd.read_csv(r.file, sep="\t")
        val = next(c for c in df.columns if "reads_per_million" in c.lower())
        out[(r.patient, r.file.name)] = df.groupby("miRNA_ID")[val].sum()
    return clean(np.log1p(_per_patient(out)))


def load_methylation(raw_dir, max_nan=0.2):
    """Probe-level EPIC betas. All files list the same probes in the same order (checked), so they are stacked as one float32
    matrix instead of aligning 120 pandas Series of 866k probes each (which was too slow)."""
    fs = _files(raw_dir, "Methylation Beta Value")
    probes, rows, pats = None, [], []
    for r in fs.itertuples():
        d = pd.read_csv(r.file, sep="\t", header=None, names=["probe", "beta"], dtype={"probe": str}, na_values=["NA"],
                        engine="c")
        if probes is None:
            probes = d.probe.to_numpy()
        elif not np.array_equal(probes, d.probe.to_numpy()):
            d = d.set_index("probe").reindex(probes).reset_index()
        rows.append(d.beta.to_numpy(np.float32))
        pats.append(r.patient)
    X = np.vstack(rows)                                   # files x probes; pandas column-wise fillna was too slow at 866k columns
    pats = np.array(pats)
    up = np.unique(pats)                                  # sorted patient ids; rows of X are put in the same order
    X = np.vstack([np.nanmean(X[pats == p], axis=0) if (pats == p).sum() > 1 else X[pats == p][0] for p in up])
    keep = np.isnan(X).mean(axis=0) <= max_nan
    X, cols = X[:, keep], probes[keep]
    mu = np.nanmean(X, axis=0)
    i, j = np.where(np.isnan(X))
    X[i, j] = mu[j]
    ok = X.std(axis=0) > 0
    return pd.DataFrame(X[:, ok], index=up, columns=cols[ok])


def load_mutations(raw_dir, min_frac=0.03):
    fs = _files(raw_dir, "Masked Somatic Mutation")
    parts = []
    for r in fs.itertuples():
        maf = pd.read_csv(r.file, sep="\t", comment="#", low_memory=False,
                          usecols=["Hugo_Symbol", "Variant_Classification"])
        maf["patient"] = r.patient
        parts.append(maf[maf.Variant_Classification.isin(NONSILENT)])
    maf = pd.concat(parts)
    mat = pd.crosstab(maf.patient, maf.Hugo_Symbol).clip(upper=1).reindex(sorted(set(fs.patient))).fillna(0)
    return mat.loc[:, mat.mean() >= min_frac].astype(float)


def load_cna(raw_dir):
    out = {}
    for r in _files(raw_dir, "Gene Level Copy Number").itertuples():
        df = pd.read_csv(r.file, sep="\t").dropna(subset=["gene_name"])
        cn = pd.to_numeric(df.copy_number, errors="coerce").clip(lower=0)
        out[(r.patient, r.file.name)] = pd.Series(np.log2((cn.values + 0.1) / 2), index=df.gene_name.values).groupby(level=0).mean()
    return clean(_per_patient(out))


def load_clinical(cache_csv):
    """One row per patient: vital status, survival time (days), event, FIGO stage, grade, age (years), histology.
    Some cases list a second, mostly empty diagnosis record; the record with a FIGO stage is used."""
    cache_csv = Path(cache_csv)
    if cache_csv.exists():
        return pd.read_csv(cache_csv, index_col=0)
    import urllib.parse
    import urllib.request
    fields = ("submitter_id,demographic.vital_status,demographic.days_to_death,demographic.gender,"
              "diagnoses.days_to_last_follow_up,diagnoses.figo_stage,diagnoses.tumor_grade,"
              "diagnoses.age_at_diagnosis,diagnoses.primary_diagnosis")
    filt = {"op": "=", "content": {"field": "project.project_id", "value": PROJECT}}
    url = "https://api.gdc.cancer.gov/cases?" + urllib.parse.urlencode(
        {"filters": json.dumps(filt), "fields": fields, "size": 5000})
    hits = json.load(urllib.request.urlopen(url, timeout=120))["data"]["hits"]
    rows = []
    for h in hits:
        dem = h.get("demographic", {}) or {}
        dx = h.get("diagnoses", []) or [{}]
        main = next((d for d in dx if d.get("figo_stage")), dx[0])
        fu = max([d["days_to_last_follow_up"] for d in dx if d.get("days_to_last_follow_up") is not None], default=np.nan)
        dead = dem.get("vital_status") == "Dead"
        t = dem.get("days_to_death") if dead else fu
        age = main.get("age_at_diagnosis")
        rows.append(dict(PATIENT_ID=h["submitter_id"], vital_status=dem.get("vital_status"), event=int(dead),
                         time_days=t, figo_stage=main.get("figo_stage"), tumor_grade=main.get("tumor_grade"),
                         age_years=age / 365.25 if age else np.nan, histology=main.get("primary_diagnosis")))
    clin = pd.DataFrame(rows).set_index("PATIENT_ID").sort_index()
    clin.to_csv(cache_csv)
    return clin


def load_all(raw_dir, verbose=True):
    """Every omics table that has files on disk; a modality that fails is reported and skipped."""
    import time
    out = {}
    for name, fn in [("gene", load_gene), ("mirna", load_mirna), ("meth", load_methylation),
                     ("mut", load_mutations), ("cna", load_cna)]:
        t0 = time.time()
        try:
            out[name] = fn(raw_dir)
        except Exception as e:
            if verbose:
                print(f"{name}: SKIPPED ({type(e).__name__}: {str(e)[:150]})", flush=True)
            continue
        if verbose:
            print(f"{name:6s} {out[name].shape[0]:4d} patients x {out[name].shape[1]:6d} features ({time.time() - t0:.0f} s)", flush=True)
    return out
