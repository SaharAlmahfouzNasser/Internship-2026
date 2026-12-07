"""Collect the saved TCGA-BLCA embeddings into one clean folder (one standardized file per embedding set, a manifest and a README) to share.

Run on Phoenix (needs only numpy and pandas):

    python export_embeddings.py --scan                       # list what is found and how it was matched to patients; writes nothing
    python export_embeddings.py                              # write ~/sage_embeddings_export/
    python export_embeddings.py --out /some/dir --sage /path/to/scratch/sage_outputs
    python export_embeddings.py --exclude text_extended,text_clinical_base_gatortron_ICE    # leave out sets whose name contains these fragments

What is exported: slide embeddings (per slide and averaged per patient), GatorTron and BGE sentence embeddings of the clinical text, and the
CT embeddings. Patient ids are TCGA barcodes (12 characters, for example TCGA-4Z-AA83). A file is never exported without a patient-order file
whose length matches; anything without one is listed as skipped instead of guessed. Not exported: omics (the omics modalities are raw
features, not embeddings), the aligned shared-space embeddings (they are computed inside cross-validation folds and were not saved), and
CHIMERA (license and embargo not confirmed).
"""
import argparse, glob, os, sys
from pathlib import Path
import numpy as np
import pandas as pd

SCRATCH = Path("/path/to/scratch")


def read_ids(csv, cols=("PATIENT_ID", "patient_id", "patient", "slide_id")):
    df = pd.read_csv(csv)
    for c in cols:
        if c in df.columns:
            return df[c].astype(str).tolist()
    return None


def find_sets(sage, rad):
    """Return a list of dicts: name, modality, encoder, level, array path, ids, notes, skipped (reason or None)."""
    sets = []
    # ---- slides: slide_embeddings_<variant>.npy with slide_order_<encoder>.csv (encoder = first token of the variant name)
    for wsi in sorted(glob.glob(str(sage / "wsi" / "features_*"))):
        stain = Path(wsi).name.replace("features_", "")
        for npy in sorted(glob.glob(os.path.join(wsi, "slide_embeddings_*.npy"))):
            variant = Path(npy).stem.replace("slide_embeddings_", "")
            enc = variant.split("_")[0]
            order = Path(wsi) / f"slide_order_{enc}.csv"
            ids = read_ids(order) if order.exists() else None
            sets.append(dict(name=f"slide_{variant}" + ("" if stain == "none" else f"_{stain}"), modality="slide", encoder=variant, level="slide",
                             path=npy, ids=ids, order_file=str(order), stain=stain))
    # ---- text: the GatorTron embeddings made on ICE (base clinical sentence)
    g = sage / "text" / "gatortron_clinical_embeddings.npy"
    if g.exists():
        o = sage / "text" / "gatortron_patient_order.csv"
        sets.append(dict(name="text_clinical_base_gatortron_ICE", modality="clinical text", encoder="GatorTron (base sentence, made on ICE)", level="patient",
                         path=str(g), ids=read_ids(o) if o.exists() else None, order_file=str(o)))
    # ---- text: emb_<tier>_<model>.npy from notebooks 05 to 07; the patient order must come from a csv in the same folder whose length matches
    for d in (sage / "clinical_text", sage / "text"):
        for npy in sorted(glob.glob(str(d / "emb_*.npy"))):
            E = np.load(npy, mmap_mode="r")
            cands = {}
            for csv in sorted(glob.glob(str(d / "*.csv"))):
                try:
                    ids = read_ids(csv, cols=("PATIENT_ID", "patient_id"))
                except Exception:
                    ids = None
                if ids is not None and len(ids) == E.shape[0]:
                    cands[csv] = ids
            distinct = {tuple(v) for v in cands.values()}
            ids, src = (list(next(iter(distinct))), ", ".join(Path(c).name for c in cands)) if len(distinct) == 1 else (None, "")
            skip = None if ids else ("no csv of matching length with PATIENT_ID in the folder" if not cands else "several csv files with different patient orders")
            sets.append(dict(name="text_" + Path(npy).stem.replace("emb_", ""), modality="clinical text", encoder=Path(npy).stem.replace("emb_", ""),
                             level="patient", path=npy, ids=ids, order_file=src, skip_reason=skip))
    # ---- CT
    for npy in sorted(glob.glob(str(rad / "radiology_*_embeddings.npy"))):
        enc = Path(npy).stem.replace("radiology_", "").replace("_embeddings", "")
        o = rad / f"radiology_{enc}_patient_order.csv"
        sets.append(dict(name=f"ct_{enc}", modality="CT", encoder=enc, level="patient", path=npy, ids=read_ids(o) if o.exists() else None, order_file=str(o)))
    for s in sets:
        s.setdefault("skip_reason", None)
        if s["ids"] is None and not s["skip_reason"]:
            s["skip_reason"] = f"patient-order file missing or unreadable ({s.get('order_file')})"
        if s["ids"] is not None:
            n = np.load(s["path"], mmap_mode="r").shape[0]
            if n != len(s["ids"]):
                s["skip_reason"] = f"{n} embedding rows but {len(s['ids'])} ids"
    return sets


def table(s):
    E = np.load(s["path"]).astype(np.float32)
    df = pd.DataFrame(E, columns=[f"d{i}" for i in range(E.shape[1])])
    if s["level"] == "slide":
        df.insert(0, "patient_id", [i[:12] for i in s["ids"]])
        df.insert(0, "slide_id", s["ids"])
    else:
        df.insert(0, "patient_id", [str(i)[:12] for i in s["ids"]])
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scan", action="store_true")
    ap.add_argument("--out", default=str(Path.home() / "sage_embeddings_export"))
    ap.add_argument("--sage", default=str(SCRATCH / "sage_outputs"))
    ap.add_argument("--rad", default=str(SCRATCH / "ice_import" / "radiology_embeddings"))
    ap.add_argument("--exclude", default="", help="comma-separated name fragments to leave out, for example text_extended,text_clinical_base_gatortron_ICE")
    a = ap.parse_args()
    sets = find_sets(Path(a.sage), Path(a.rad))
    drop = [d for d in a.exclude.split(",") if d]
    sets = [s for s in sets if not any(d in s["name"] for d in drop)]
    print(f"{len(sets)} embedding files found")
    for s in sets:
        shape = np.load(s["path"], mmap_mode="r").shape
        print(f"  {s['name']:46s} {str(shape):14s} {'OK' if not s['skip_reason'] else 'SKIP: ' + s['skip_reason']}")
    if a.scan:
        return
    out = Path(a.out)
    rows = []
    for s in sets:
        if s["skip_reason"]:
            continue
        sub = out / {"slide": "slide", "clinical text": "text", "CT": "ct"}[s["modality"]]
        sub.mkdir(parents=True, exist_ok=True)
        df = table(s)
        files = []
        if s["level"] == "slide":
            f1 = sub / f"{s['name']}_per_slide.csv.gz"
            df.to_csv(f1, index=False)
            dd = df.drop(columns=["slide_id"]).groupby("patient_id").mean().reset_index()
            f2 = sub / f"{s['name']}_per_patient.csv.gz"
            dd.to_csv(f2, index=False)
            files = [(f1, len(df), df["patient_id"].nunique()), (f2, len(dd), len(dd))]
        else:
            f1 = sub / f"{s['name']}.csv.gz"
            df.to_csv(f1, index=False)
            files = [(f1, len(df), df["patient_id"].nunique())]
        for f, n, npat in files:
            rows.append(dict(file=str(f.relative_to(out)), modality=s["modality"], encoder=s["encoder"], level="slide" if "per_slide" in f.name else "patient",
                             n_rows=n, n_patients=npat, dim=int(sum(c[0] == "d" and c[1:].isdigit() for c in df.columns)),
                             source=s["path"]))
    man = pd.DataFrame(rows)
    man.to_csv(out / "manifest.csv", index=False)
    readme = ["# TCGA-BLCA embeddings (export)", "",
              "One file per embedding set. Every file has a `patient_id` column (TCGA barcode, 12 characters) and numeric columns `d0`, `d1`, ...; slide files per slide also have `slide_id`. `manifest.csv` lists every file with its modality, encoder, number of rows and patients, dimension and source path.", "",
              "## Files", "", man.to_markdown(index=False) if hasattr(man, "to_markdown") and _has_tabulate() else man.to_string(index=False), "",
              "## What these are, and what to keep in mind", "",
              "- **Slides**: tissue tiles at 20x (256 px; the KEEP tile size is an assumption), at most 20,000 tiles per slide, mean of the tile vectors per slide; the per-patient file averages a patient's slides. No stain normalization. Vector norms differ by encoder (KEEP about 0.7, the others about 8 to 19), so normalize before comparing across encoders. **Slide vectors also carry the tissue source site** (site is predictable from them at 0.48 to 0.84, chance 0.05), so evaluate across sites.",
              "- **Clinical text**: embeddings of a one-sentence summary of about 12 clinical fields (age, sex, race, histology, stage, grade, mutational burden, smoking), made with GatorTron or BGE; richer variants are named by tier. Outcome and follow-up fields are not in the sentences.",
              "- **CT**: whole-scan embeddings for 107 patients only. They carry sex, age and BMI but no detectable tumor information.",
              "- **Not included**: omics (gene expression, methylation, miRNA, protein, copy number and mutations are raw features, not embeddings), the aligned shared-space embeddings (computed inside cross-validation folds, not saved), and CHIMERA (license and embargo not yet confirmed).",
              "- **Source data**: TCGA-BLCA from the cBioPortal publication export and the GDC; pathology reports from TCGA-Reports. Treat this folder as internal until the data-use terms have been checked for the intended audience.", ""]
    (out / "README.md").write_text("\n".join(readme))
    print(f"\nwrote {len(man)} files and manifest.csv, README.md to {out}")
    print(man[["file", "n_rows", "n_patients", "dim"]].to_string(index=False))


def _has_tabulate():
    try:
        import tabulate  # noqa: F401
        return True
    except ImportError:
        return False


if __name__ == "__main__":
    main()
