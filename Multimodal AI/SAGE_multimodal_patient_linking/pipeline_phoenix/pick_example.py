import sys
sys.path.insert(0, ".")
import numpy as np, pandas as pd
import report_extraction as RE
BASE = "/path/to/scratch"
table = pd.read_csv(f"{BASE}/sage_outputs/text/report_extraction/extracted_fields_claude-haiku-5-5.csv", index_col="patient")
clin = pd.read_csv(f"{BASE}/TCGA-BLCA/blca_tcga_pub_2017/data_clinical_patient.txt", sep="\t", comment="#", low_memory=False)
reports = RE.load_reports(f"{BASE}/sage_outputs/text/reports/TCGA_Reports.csv", clin.PATIENT_ID).set_index("patient")
words = reports.text.fillna("").str.split().str.len()
t, comps = RE._comparisons(table, clin)
agree = pd.DataFrame({field: (a == b).where(a.notna() & b.notna()) for name, field, a, b, note in comps})
stated = (~table[[f for f in RE.FIELDS if f != "variant_features"]].isin(["not_stated", "not_examined_or_not_stated"])).sum(axis=1)
c = pd.DataFrame({"words": words.reindex(table.index), "n_fields_stated": stated})
c = c.join(agree)
ok = (c.words <= 220) & (c.n_fields_stated >= 6)
for f in ("depth_of_invasion", "grade", "lymph_nodes"):
    ok &= c[f].fillna(False).astype(bool)
for f in ("lymphovascular_invasion", "growth_pattern"):
    ok &= ~(c[f] == False)
print(f"{int(ok.sum())} candidates (report up to 220 words, 6 or more fields stated, depth/grade/nodes agree with the clinical table)")
for p in c[ok].sort_values(["n_fields_stated", "words"], ascending=[False, True]).head(6).index:
    f = table.loc[p]
    keep = {k: v for k, v in f.items() if v not in ("not_stated", "not_examined_or_not_stated", "none_named")}
    print(f"\n{p} | {int(c.loc[p, 'words'])} words | {int(c.loc[p, 'n_fields_stated'])} fields stated")
    print("   ", keep)
