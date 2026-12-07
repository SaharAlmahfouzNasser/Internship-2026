"""Second replication cohort: CPTAC lung adenocarcinoma (CPTAC-3 LUAD). Same recipe as htmcp_replication.py and the same survival test
as survival_crosscohort.py, so the three cohorts can be read side by side.

Omics: GDC (download_htmcp_cc.py with --project CPTAC-3 --primary-site "Bronchus and lung" --disease-type "Adenomas and
Adenocarcinomas"); only PRIMARY TUMOUR files are used (CPTAC also profiles normal tissue, which the downloader does not separate).
Slides: one primary-tumour H&E per patient from IDC (DICOM), segmented and encoded on ICE (cptac_luad_ice.sh); slide_map.csv links the
slide id to the patient. Clinical / survival: GDC cases API (age, AJCC pathologic stage; overall survival from vital status, days to
death, and the latest days to last follow-up over diagnoses and follow-ups).
No centering (no hospital label in the case IDs). Retrieval in pools of 20 and the whole test fold (about 45 patients).

Usage: python cptac_replication.py <raw dir> <features dir> <slide_map.csv> <out dir>
"""
import json
import os
import sys
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import crosscohort_utils as CC
import htmcp_loaders as HL
import safe_io
import survival_crosscohort as SV

API = "https://api.gdc.cancer.gov"
FILT = [{"op": "=", "content": {"field": "cases.project.project_id", "value": "CPTAC-3"}},
        {"op": "=", "content": {"field": "cases.primary_site", "value": "Bronchus and lung"}},
        {"op": "=", "content": {"field": "cases.disease_type", "value": "Adenomas and Adenocarcinomas"}}]


def tumour_file_names():
    f = {"op": "and", "content": FILT + [{"op": "=", "content": {"field": "access", "value": "open"}}]}
    q = urllib.parse.urlencode({"filters": json.dumps(f), "fields": "file_name,cases.samples.sample_type", "size": 10000})
    hits = json.load(urllib.request.urlopen(f"{API}/files?{q}", timeout=120))["data"]["hits"]
    # a file is kept if one of its samples is the primary tumour: mutation and copy-number files also list the matched normal
    # (blood) they were called against, while normal-tissue expression files list only the normal sample
    return {h["file_name"] for h in hits
            if any(s.get("sample_type") == "Primary Tumor" for c in h.get("cases", []) for s in c.get("samples", []))}


def clinical(cache):
    if Path(cache).exists():
        return pd.read_csv(cache, index_col=0)
    fields = ("submitter_id,demographic.vital_status,demographic.days_to_death,diagnoses.days_to_last_follow_up,"
              "diagnoses.ajcc_pathologic_stage,diagnoses.age_at_diagnosis,follow_ups.days_to_follow_up")
    f = {"op": "and", "content": [{"op": "=", "content": {"field": "project.project_id", "value": "CPTAC-3"}},
                                  {"op": "=", "content": {"field": "primary_site", "value": "Bronchus and lung"}},
                                  {"op": "=", "content": {"field": "disease_type", "value": "Adenomas and Adenocarcinomas"}}]}
    q = urllib.parse.urlencode({"filters": json.dumps(f), "fields": fields, "size": 5000})
    hits = json.load(urllib.request.urlopen(f"{API}/cases?{q}", timeout=120))["data"]["hits"]
    rows = []
    for h in hits:
        dem = h.get("demographic") or {}
        dx = h.get("diagnoses") or [{}]
        main = next((d for d in dx if d.get("ajcc_pathologic_stage")), dx[0])
        fu = [d.get("days_to_last_follow_up") for d in dx] + [x.get("days_to_follow_up") for x in h.get("follow_ups") or []]
        fu = max([v for v in fu if v is not None], default=np.nan)
        dead = dem.get("vital_status") == "Dead"
        stage = pd.Series([main.get("ajcc_pathologic_stage") or ""]).str.extract(r"Stage (IV|III|II|I)")[0].map({"I": 1, "II": 2, "III": 3, "IV": 4})[0]
        age = main.get("age_at_diagnosis")
        rows.append(dict(PATIENT_ID=h["submitter_id"], age=age / 365.25 if age else np.nan, stage=stage, event=float(dead),
                         time=(dem.get("days_to_death") if dead else fu)))
    c = pd.DataFrame(rows).set_index("PATIENT_ID")
    c.to_csv(cache)
    return c


def main():
    raw, feat, slide_map, out = sys.argv[1], Path(sys.argv[2]), sys.argv[3], Path(sys.argv[4])
    out.mkdir(parents=True, exist_ok=True)
    keep_files = tumour_file_names()
    base_manifest = HL.manifest
    HL.manifest = lambda r: base_manifest(r).pipe(lambda m: m[m.file.map(lambda p: Path(p).name in keep_files)])
    M = HL.load_all(raw)
    smap = pd.read_csv(slide_map).set_index("slide_id").PatientID
    for v in ("keep_backbone", "uni"):
        E = np.load(feat / f"slide_embeddings_{v}.npy")
        order = pd.read_csv(feat / f"slide_order_{v.replace('_backbone', '')}.csv")["slide_id"].tolist()
        M[f"slide_{v}"] = pd.DataFrame(E, index=[smap[s] for s in order]).groupby(level=0).mean()
        print(f"slide_{v}: {M[f'slide_{v}'].shape}", flush=True)
    pairs = [(a, b) for a, b in [("gene", "meth"), ("gene", "slide_keep_backbone"), ("gene", "slide_uni"), ("gene", "mirna")] if a in M and b in M]
    parts = []
    for a, b in pairs:
        ids = sorted(set(M[a].index) & set(M[b].index))
        for n_pca in (64, 32):
            parts.append(CC.run_pair_cv(M[a].loc[ids].to_numpy(), M[b].loc[ids].to_numpy(), center_groups=None, scheme="random",
                                        seeds=(0, 1, 2, 3, 4), n_pca=n_pca, top_a=2000, top_b=2000 if b in ("meth", "mirna") else None,
                                        pools=(20, None), meta=dict(cohort="CPTAC-LUAD", pair=f"{a}|{b}", n_pca=n_pca, n_patients=len(ids))))
            safe_io.write_csv(pd.concat(parts, ignore_index=True), out / "replication_folds.csv", index=False)
            print(f"  {a}|{b} PCA {n_pca}: done ({len(ids)} patients)", flush=True)
    res = pd.concat(parts, ignore_index=True)
    res["pool"] = res["pool"].where(res["pool"] == 20, "fold")
    summ = (res.groupby(["pair", "n_pca", "method", "pool"]).agg(n_patients=("n_patients", "first"), n_test=("n_test", "mean"),
                                                               top5=("top5", "mean"), lift=("lift", "mean")).round(3).reset_index())
    safe_io.write_csv(summ, out / "replication_summary.csv", index=False)
    print(summ[(summ.n_pca == 64) & (summ.method != "cca")].to_string(index=False))
    # survival, same test as survival_crosscohort.py
    clin = clinical(out / "cptac_clinical.csv")
    ids = sorted(set(M["gene"].index) & set(M["slide_keep_backbone"].index) & set(clin.dropna(subset=["time"]).index))
    ids = [p for p in ids if clin.loc[p, "time"] > 0]
    c = clin.loc[ids, ["age", "stage", "time", "event"]].copy()
    c[["age", "stage"]] = c[["age", "stage"]].fillna(c[["age", "stage"]].median())
    G, S = M["gene"].loc[ids].to_numpy(np.float64), M["slide_keep_backbone"].loc[ids].to_numpy(np.float64)
    print(f"survival: {len(ids)} patients, {int(c.event.sum())} deaths", flush=True)
    if c.event.sum() >= 20:
        sv = SV.run(c, {"gene": G, "slide": S, "aligned_gene_slide": SV.aligned_mean(G, S)}, "CPTAC-LUAD", "time", "event")
        safe_io.write_csv(sv, out / "survival_folds.csv", index=False)
    else:
        print("fewer than 20 deaths: survival comparison skipped (too few events for a 5-fold Cox model)")


if __name__ == "__main__":
    main()
