import json, os, requests, pandas as pd
S = os.environ["S"]; os.makedirs(f"{S}/manifests", exist_ok=True)

def gdc(filters, fields):
    r = requests.get("https://api.gdc.cancer.gov/files",
                     params={"filters": json.dumps(filters), "fields": fields, "size": 3000}, timeout=120)
    r.raise_for_status(); return r.json()["data"]["hits"]

proj = {"op": "=", "content": {"field": "cases.project.project_id", "value": "TCGA-BLCA"}}
eq = lambda f, v: {"op": "=", "content": {"field": f, "value": v}}

h = gdc({"op": "and", "content": [proj, eq("data_type", "Slide Image"), eq("experimental_strategy", "Diagnostic Slide")]},
        "file_id,file_name,file_size,md5sum,cases.submitter_id")
w = pd.DataFrame([{"id": x["file_id"], "name": x["file_name"], "md5": x["md5sum"], "size": x["file_size"],
                   "patient": x["cases"][0]["submitter_id"]} for x in h])
w = w[w.patient != "TCGA-2F-A9KO"].sort_values("size")
w[["id", "name", "md5", "size"]].to_csv(f"{S}/manifests/wsi_manifest.tsv", sep="\t", index=False, header=False)
print("WSI:", len(w), "files,", w.patient.nunique(), "patients,", round(w["size"].sum() / 1e9, 1), "GB")

h = gdc({"op": "and", "content": [proj, eq("data_category", "Transcriptome Profiling"), eq("experimental_strategy", "miRNA-Seq")]},
        "file_id,file_name,md5sum")
m = pd.DataFrame([{"id": x["file_id"], "name": x["file_name"], "md5": x["md5sum"]} for x in h])
m.to_csv(f"{S}/manifests/mirna_manifest.tsv", sep="\t", index=False, header=False)
print("miRNA:", len(m), "files")

q = "SELECT PatientID, series_aws_url FROM index WHERE collection_id='tcga_blca' AND Modality='CT'"
r = requests.post("https://api.imaging.datacommons.cancer.gov/v3/sql", json={"sql": q}, timeout=60).json()
d = pd.DataFrame(r["rows"], columns=r["columns"])
d["uuid"] = d.series_aws_url.str.extract(r"idc-open-data/([^/]+)/")[0]
d["src"] = d.series_aws_url.str.replace("/*", "/", regex=False)
d["dst"] = S + "/blca_radiology/" + d.PatientID + "/CT_" + d.uuid
d[["src", "dst"]].to_csv(f"{S}/manifests/ct_manifest.tsv", sep="\t", index=False, header=False)
print("CT:", len(d), "series,", d.PatientID.nunique(), "patients")
