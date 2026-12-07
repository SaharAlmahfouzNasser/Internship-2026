"""Build the fixed TCGA-KIRC download list for option A (Nov 25): one frozen tumour slide per patient + omics + clinical.

Patients: primary tumour with a frozen (TS/BS) slide, a diagnostic slide (not downloaded now), RNA and methylation in the GDC: 508.
The diagnostic requirement keeps the same patients for a later frozen-vs-diagnostic comparison.
Slide per patient: the smallest frozen tumour file (keeps the download near the approved ~99 GB). Smallest file can mean less tissue;
this is recorded and checked at encoding (tile count).
Omics: all open primary-tumour RNA (STAR counts), methylation beta, miRNA, RPPA, masked somatic mutations; clinical + biospecimen
supplements for the project.  Writes kirc_manifest.json (list of GDC hits) and prints totals.

Usage: python3 -I kirc_manifest.py <out json>
"""
import collections, json, sys, urllib.parse, urllib.request

API = "https://api.gdc.cancer.gov/files?"
F = "file_id,file_name,file_size,md5sum,data_type,experimental_strategy,cases.submitter_id"


def hits(extra, primary=True):
    c = [{"op": "=", "content": {"field": "cases.project.project_id", "value": "TCGA-KIRC"}},
         {"op": "=", "content": {"field": "access", "value": "open"}}]
    if primary:
        c.append({"op": "=", "content": {"field": "cases.samples.sample_type", "value": "Primary Tumor"}})
    c += [{"op": "=", "content": {"field": k, "value": v}} for k, v in extra.items()]
    q = urllib.parse.urlencode({"filters": json.dumps({"op": "and", "content": c}), "fields": F, "size": 20000})
    return json.load(urllib.request.urlopen(API + q, timeout=120))["data"]["hits"]


pid = lambda h: h["cases"][0]["submitter_id"]
tissue = [h for h in hits({"data_type": "Slide Image", "experimental_strategy": "Tissue Slide"}) if h["file_name"][13:15] == "01"]
diag = hits({"data_type": "Slide Image", "experimental_strategy": "Diagnostic Slide"})
omics = {d: hits({"data_type": d}) for d in ("Gene Expression Quantification", "Methylation Beta Value",
                                             "miRNA Expression Quantification", "Protein Expression Quantification",
                                             "Masked Somatic Mutation")}
clin = hits({"data_type": "Clinical Supplement"}, primary=False) + hits({"data_type": "Biospecimen Supplement"}, primary=False)
ids = set(map(pid, tissue)) & set(map(pid, diag)) & set(map(pid, omics["Gene Expression Quantification"])) \
      & set(map(pid, omics["Methylation Beta Value"]))
by = collections.defaultdict(list)
for h in tissue:
    if pid(h) in ids:
        by[pid(h)].append(h)
slides = [min(v, key=lambda h: (h["file_size"], h["file_name"])) for v in by.values()]
allh = slides + [h for v in omics.values() for h in v] + clin
seen, out = set(), []
for h in allh:
    if h["file_id"] not in seen:
        seen.add(h["file_id"]); out.append(h)
for h in out:
    h["cases"] = [{"submitter_id": c["submitter_id"]} for c in h.get("cases", [])][:1]
json.dump(out, open(sys.argv[1], "w"))
tot = collections.Counter()
for h in out:
    tot[h["data_type"]] += h["file_size"]
print(f"patients {len(by)}; slides {len(slides)}; files {len(out)}; GB {sum(tot.values()) / 1e9:.1f}")
for k, v in tot.most_common():
    print(f"  {k}: {v / 1e9:.2f} GB")
