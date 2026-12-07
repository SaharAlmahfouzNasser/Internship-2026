"""Build the patient table for time-to-event analysis: clinical variables + concatenated frozen foundation-model embeddings.
Inputs: cBioPortal export (clinical patient file) and the saved embedding export (slide, text, CT). Writes CSVs next to this script."""
import numpy as np, pandas as pd
from pathlib import Path
CB = Path.home()/"Desktop/blca_tcga_pub_2017"
EX = Path.home()/"Downloads/sage_embeddings_export"
OUT = Path(__file__).parent

d = pd.read_csv(CB/"data_clinical_patient.txt", sep="\t", comment="#").replace(r"^\[.*\]$", np.nan, regex=True)
def ev(s, tag): return s.astype(str).str.startswith("1").where(s.notna()).astype(float) if tag else s
clin = pd.DataFrame({
    "patient_id": d.PATIENT_ID, "hospital": d.TISSUE_SOURCE_SITE,
    "age": d.AGE, "sex": d.SEX, "race": d.RACE, "stage": d.AJCC_PATHOLOGIC_TUMOR_STAGE, "grade": d.GRADE,
    "pT": d.AJCC_TUMOR_PATHOLOGIC_PT, "pN": d.AJCC_NODES_PATHOLOGIC_PN, "pM": d.AJCC_METASTASIS_PATHOLOGIC_PM,
    "os_months": d.OS_MONTHS, "os_event": ev(d.OS_STATUS, 1),
    "rfs_months": d.DFS_MONTHS, "rfs_event": ev(d.DFS_STATUS, 1)})
for c in ["age","os_months","rfs_months"]: clin[c] = pd.to_numeric(clin[c], errors="coerce")
clin["os_time_invalid"] = (clin.os_months < 0) | (clin.os_event.eq(1) & clin.os_months.isna())

blocks = {"slide_uni2h": EX/"slide/slide_uni2h_per_patient.csv.gz",
          "text_base_gatortron": EX/"text/text_base_gatortron.csv.gz",
          "ct_radclip": EX/"ct/ct_radclip.csv.gz"}
mats = {}
for k, p in blocks.items():
    e = pd.read_csv(p).drop_duplicates("patient_id").set_index("patient_id")
    e = e[[c for c in e.columns if c.startswith("d") and c[1:].isdigit()]]
    mats[k] = e
    e.reset_index().to_csv(OUT/f"embeddings_{k}.csv.gz", index=False)
    clin[f"has_{k}"] = clin.patient_id.isin(e.index)

def l2(e): return e.div(np.linalg.norm(e.values, axis=1), axis=0)
parts = []
for k, e in mats.items():
    e = l2(e).reindex(clin.patient_id); e.columns = [f"{k}_{c}" for c in e.columns]; parts.append(e)
cat = pd.concat(parts, axis=1); cat.insert(0, "patient_id", clin.patient_id.values)
cat.to_csv(OUT/"embeddings_concatenated.csv.gz", index=False)
clin.to_csv(OUT/"clinical.csv", index=False)
print(clin.shape, cat.shape); print(clin[[c for c in clin if c.startswith("has_")]].sum().to_dict())
print(clin[["os_event","rfs_event"]].describe().loc[["count","mean"]].to_dict()); print("invalid os:", int(clin.os_time_invalid.sum()))
print("complete (all 3):", int(clin[[c for c in clin if c.startswith('has_')]].all(axis=1).sum()), " slide+text:", int((clin.has_slide_uni2h & clin.has_text_base_gatortron).sum()))
