"""HNSC HD1 queue (rules: hnsc_dx_test_plan.md, Final version change 1). GDC metadata only; nothing is downloaded."""
import json, sys, urllib.parse, urllib.request, re
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import safe_io
OUT = Path(__file__).resolve().parents[1] / "phoenix_results/run25"; OUT.mkdir(parents=True, exist_ok=True)
F = "file_id,file_name,file_size,md5sum,data_type,experimental_strategy,cases.submitter_id,cases.samples.portions.analytes.aliquots.submitter_id,analysis.workflow_type"
def hits(extra):
    c = [{"op": "=", "content": {"field": "cases.project.project_id", "value": "TCGA-HNSC"}}] + \
        [{"op": "=", "content": {"field": k, "value": v}} for k, v in extra.items()]
    q = urllib.parse.urlencode({"filters": json.dumps({"op": "and", "content": c}), "fields": F, "size": 20000, "format": "json"})
    return json.load(urllib.request.urlopen("https://api.gdc.cancer.gov/files?" + q, timeout=120))["data"]["hits"]
pid = lambda h: h["cases"][0]["submitter_id"]
fz = [h for h in hits({"data_type": "Slide Image", "experimental_strategy": "Tissue Slide"})]
dx = [h for h in hits({"data_type": "Slide Image", "experimental_strategy": "Diagnostic Slide"})]
rna = [h for h in hits({"data_type": "Gene Expression Quantification", "analysis.workflow_type": "STAR - Counts"})]
def aliq(h):
    try: return h["cases"][0]["samples"][0]["portions"][0]["analytes"][0]["aliquots"][0]["submitter_id"]
    except Exception: return None
R = pd.DataFrame([dict(patient=pid(h), aliquot=aliq(h), rna_file_id=h["file_id"], rna_file=h["file_name"], rna_md5=h["md5sum"], rna_size=h["file_size"]) for h in rna])
R = R[R.aliquot.str[13:15].eq("01")]
R["vial"] = R.aliquot.str[13:16]; R["plate"] = R.aliquot.str[21:25]
R = R.sort_values(["patient", "vial", "plate", "aliquot"]).drop_duplicates("patient")
S = lambda L, kind: pd.DataFrame([dict(patient=pid(h), file_id=h["file_id"], file_name=h["file_name"], size=h["file_size"], md5=h["md5sum"], kind=kind) for h in L])
FZ, DX = S(fz, "frozen"), S(dx, "diagnostic")
for D in (FZ, DX):
    D["barcode"] = D.file_name.str.split(".").str[0]; D["sample"] = D.barcode.str[13:15]; D["vial"] = D.barcode.str[13:16]
    D["section"] = D.barcode.str.extract(r"-(TS\w+|BS\w+|DX\w+)$")[0]
rows, excl = [], []
dxs = DX[DX["sample"].eq("01")].sort_values("file_name").drop_duplicates("patient").set_index("patient")
for _, r in R.iterrows():
    p = r.patient
    if p not in dxs.index: excl.append(dict(patient=p, reason="no tumour diagnostic slide")); continue
    c = FZ[(FZ.patient == p) & FZ["sample"].eq("01") & FZ.vial.eq(r.vial)]
    if c.empty: excl.append(dict(patient=p, reason="no tumour frozen slide from RNA vial")); continue
    rank = lambda s: (0 if s == "TS1" else 1 if s == "BS1" else 2 if str(s)[:2] in ("TS", "BS") else 3)
    c = c.assign(rk=c.section.map(rank)).sort_values(["rk", "file_name"])
    f = c.iloc[0]; d = dxs.loc[p]
    rows.append(dict(patient=p, site=p[5:7], rna_aliquot=r.aliquot, rna_file_id=r.rna_file_id, rna_md5=r.rna_md5,
                     frozen_file_id=f.file_id, frozen_file=f.file_name, frozen_size=f["size"], frozen_md5=f.md5,
                     frozen_rule={0: "TS1", 1: "BS1", 2: "other TS/BS", 3: "other"}[f.rk],
                     dx_file_id=d.file_id, dx_file=d.file_name, dx_size=d["size"], dx_md5=d.md5))
E = pd.DataFrame(rows)
# shuffle once (seed 0) stratified by hospital: random order within site, then interleave sites by random key
rng = np.random.default_rng(0)
E["u"] = rng.random(len(E)); E["within"] = E.groupby("site").u.rank(method="first")
E["key"] = (E.within - 1 + rng.random(len(E))) / E.groupby("site").patient.transform("size")
E = E.sort_values("key").reset_index(drop=True); E["queue_pos"] = np.arange(len(E))
safe_io.write_csv(E.drop(columns=["u", "within", "key"]), OUT / "hnsc_queue.csv", index=False)
safe_io.write_csv(pd.DataFrame(excl), OUT / "hnsc_excluded_before_queue.csv", index=False)
print("eligible", len(E), "excluded", len(excl), pd.DataFrame(excl).reason.value_counts().to_dict() if excl else {})
print("frozen rule", E.frozen_rule.value_counts().to_dict())
A = E.head(250)
print("first 250: GB frozen", round(A.frozen_size.sum()/1e9,1), "dx", round(A.dx_size.sum()/1e9,1))
vc = A.site.value_counts(); print("sites", len(vc), "top", vc.head(6).to_dict(), "max share", round(vc.iloc[0]/250,3))
sys.path.insert(0, str(Path(__file__).resolve().parent)); import alignment_utils as AU
for s in range(5):
    print("seed", s, "held-out fold sizes", sorted(len(te) for tr, te in AU.make_splits(A.patient.values, A.site.values, "site", 5, seed=s)))
