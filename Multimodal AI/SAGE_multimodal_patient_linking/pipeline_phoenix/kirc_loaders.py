"""Build TCGA-KIRC patient x feature matrices from the GDC files downloaded by kirc_download.py (Nov 25).

Writes <root>/matrices/{gene,meth,mirna,rppa}.csv (patients x features, index = 12-character patient ID), clinical.csv
(OS time/event, stage, grade, hospital) and mut.csv (0/1 per gene, genes mutated in >= 3% of patients), then prints counts.
File -> patient comes from kirc_manifest.json (GDC cases.submitter_id); patients with several files are averaged.

  gene   log2(TPM + 1), protein-coding genes (GENCODE v36 gene names; duplicate names averaged)
  meth   beta values on probes measured by BOTH arrays (27K and 450K), probes with > 10% missing dropped, rest median-filled
  mirna  log2(reads per million + 1)
  rppa   protein_expression per peptide target; targets missing in > 20% of patients dropped, rest median-filled
OS: death_days_to if dead, else the latest last_contact_days_to over the patient form and follow-ups.

Usage: python kirc_loaders.py <root: ~/scratch/TCGA-KIRC>
"""
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import safe_io

root = Path(sys.argv[1])
raw, out = root / "raw", root / "matrices"
out.mkdir(exist_ok=True)
man = json.load(open(root / "kirc_manifest.json"))
files = defaultdict(list)
for h in man:
    if h.get("cases"):
        files[h["data_type"].replace(" ", "_")].append((h["file_name"], h["cases"][0]["submitter_id"]))


def by_patient(kind, read):
    rows = defaultdict(list)
    for fn, pid in files[kind]:
        rows[pid].append(read(raw / kind / fn))
    return pd.DataFrame({p: pd.concat(v, axis=1).mean(axis=1) for p, v in rows.items()}).T.sort_index()


def save(df, name):
    safe_io.write_csv(df.reset_index().rename(columns={"index": "patient"}), out / f"{name}.csv")
    print(f"{name}: {df.shape[0]} patients x {df.shape[1]} features; missing {float(df.isna().mean().mean()):.3f}", flush=True)


def rna(p):
    d = pd.read_csv(p, sep="\t", comment="#")
    d = d[d.gene_type == "protein_coding"]
    return np.log2(d.groupby("gene_name")["tpm_unstranded"].mean() + 1)


save(by_patient("Gene_Expression_Quantification", rna), "gene")

meth = by_patient("Methylation_Beta_Value", lambda p: pd.read_csv(p, sep="\t", header=None, index_col=0)[1])
n_probe = meth.notna().sum(axis=1)
print("methylation probes per patient: min", int(n_probe.min()), "max", int(n_probe.max()), flush=True)
meth = meth.loc[:, meth.isna().mean() <= 0.10]
save(meth.fillna(meth.median()), "meth")

save(by_patient("miRNA_Expression_Quantification",
                lambda p: np.log2(pd.read_csv(p, sep="\t", index_col=0)["reads_per_million_miRNA_mapped"] + 1)), "mirna")

rp = by_patient("Protein_Expression_Quantification",
                lambda p: pd.read_csv(p, sep="\t").groupby("peptide_target")["protein_expression"].mean())
rp = rp.loc[:, rp.isna().mean() <= 0.20]
save(rp.fillna(rp.median()), "rppa")

# clinical
C = raw / "Clinical_Supplement"
na = ["[Not Available]", "[Not Applicable]", "[Unknown]", "[Not Evaluated]", "[Discrepancy]", "[Completed]"]
pat = pd.read_csv(C / "nationwidechildrens.org_clinical_patient_kirc.txt", sep="\t", skiprows=[1, 2], na_values=na)
fu = pd.concat([pd.read_csv(f, sep="\t", skiprows=[1, 2], na_values=na) for f in C.glob("*follow_up*kirc.txt")])
allc = pd.concat([pat[["bcr_patient_barcode", "vital_status", "last_contact_days_to", "death_days_to"]],
                  fu[["bcr_patient_barcode", "vital_status", "last_contact_days_to", "death_days_to"]]])
for c in ("last_contact_days_to", "death_days_to"):
    allc[c] = pd.to_numeric(allc[c], errors="coerce")
g = allc.groupby("bcr_patient_barcode")
dead = g["vital_status"].apply(lambda s: (s == "Dead").any())
t = np.where(dead, g["death_days_to"].max(), g["last_contact_days_to"].max())
clin = pd.DataFrame({"os_time": t, "os_event": dead.astype(int)}, index=dead.index)
p = pat.set_index("bcr_patient_barcode")
clin["stage"] = p["ajcc_pathologic_tumor_stage"].reindex(clin.index)
clin["grade"] = p["tumor_grade"].reindex(clin.index)
clin["hospital"] = [s[5:7] for s in clin.index]
clin = clin[clin.os_time.notna() & (clin.os_time > 0)]
save(clin, "clinical")
print(f"OS: {len(clin)} patients, {int(clin.os_event.sum())} deaths", flush=True)

# mutations (non-silent, from the masked MAFs)
keep = {"Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins",
        "Splice_Site", "Translation_Start_Site", "Nonstop_Mutation"}
pairs = set()
for fn, pid in files["Masked_Somatic_Mutation"]:
    with gzip.open(raw / "Masked_Somatic_Mutation" / fn, "rt") as f:
        m = pd.read_csv(f, sep="\t", comment="#", usecols=["Hugo_Symbol", "Variant_Classification"], low_memory=False)
    pairs |= {(pid, s) for s in m.loc[m.Variant_Classification.isin(keep), "Hugo_Symbol"]}
pts = sorted({pid for _, pid in files["Masked_Somatic_Mutation"]})
mut = pd.DataFrame(0, index=pts, columns=sorted({s for _, s in pairs}), dtype=np.int8)
for pid, s in pairs:
    mut.loc[pid, s] = 1
mut = mut.loc[:, mut.mean() >= 0.03]
save(mut, "mut")
print("top mutated:", mut.mean().sort_values(ascending=False).head(6).round(3).to_dict(), flush=True)

slides = {fn.rsplit(".", 2)[0]: pid for fn, pid in files["Slide_Image"]}
mats = {n: set(pd.read_csv(out / f"{n}.csv", usecols=[0]).iloc[:, 0]) for n in ("gene", "meth", "mirna", "rppa", "clinical")}
fz = set(slides.values())
print("patients with frozen slide:", len(fz), "| + gene:", len(fz & mats["gene"]), "| + meth:", len(fz & mats["gene"] & mats["meth"]),
      "| + OS:", len(fz & mats["gene"] & mats["clinical"]), "| all five:", len(fz.intersection(*mats.values())))
