"""Download open-access files of one GDC project (default CGCI-HTMCP-CC) from the GDC.

Writes to <out>/<data_type>/<file_name>. Each file goes to a .part file first,
is checked against the GDC md5, then renamed, so an interrupted run never
leaves a file that looks complete. Re-running skips files already verified.

Usage: python -I download_htmcp_cc.py <out_dir> [--no-slides] [--he-only] [--workers 4]
       python -I download_htmcp_cc.py <out_dir> --project TCGA-BLCA --slides-only --slide-regex "-(TS|BS)[0-9A-Z]*\."
"""
import argparse
import hashlib
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed

API = "https://api.gdc.cancer.gov"
PROJECT = "CGCI-HTMCP-CC"
# Methylation "Masked Intensities" (raw array signal) and mutation-free WGS
# files are skipped; beta values cover what the pipeline uses.
DATA_TYPES = [
    "Clinical Supplement",
    "Biospecimen Supplement",
    "Gene Expression Quantification",
    "miRNA Expression Quantification",
    "Methylation Beta Value",
    "Masked Somatic Mutation",
    "Gene Level Copy Number",
    "Slide Image",
]
FIELDS = "file_id,file_name,data_type,md5sum,file_size,cases.submitter_id"


def list_files(data_types, project=PROJECT, extra=()):
    filt = {"op": "and", "content": [
        {"op": "=", "content": {"field": "cases.project.project_id", "value": project}},
        {"op": "=", "content": {"field": "access", "value": "open"}},
        {"op": "in", "content": {"field": "data_type", "value": data_types}},
    ] + list(extra)}
    q = urllib.parse.urlencode({"filters": json.dumps(filt), "fields": FIELDS,
                                "size": 10000, "format": "json"})
    with urllib.request.urlopen(f"{API}/files?{q}", timeout=120) as r:
        return json.load(r)["data"]["hits"]


def md5_of(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(hit, out_dir, retries=40):
    """The GDC resets many connections from Phoenix at once (about 2 in 3 on Nov 18), so retries are many and short,
    and a partial .part file is resumed with an HTTP Range request instead of restarting large slides."""
    dest_dir = os.path.join(out_dir, hit["data_type"].replace(" ", "_"))
    os.makedirs(dest_dir, exist_ok=True)
    dest = os.path.join(dest_dir, hit["file_name"])
    if os.path.exists(dest) and os.path.getsize(dest) == hit["file_size"]:
        return "skip", dest
    part = dest + ".part"
    last = None
    for attempt in range(1, retries + 1):
        try:
            have = os.path.getsize(part) if os.path.exists(part) else 0
            if have < hit["file_size"]:
                req = urllib.request.Request(f"{API}/data/{hit['file_id']}")
                if have:
                    req.add_header("Range", f"bytes={have}-")
                with urllib.request.urlopen(req, timeout=300) as r:
                    if have and r.status != 206:      # server ignored the range: start over
                        have = 0
                    with open(part, "ab" if have else "wb") as f:
                        while True:
                            buf = r.read(1 << 22)
                            if not buf:
                                break
                            f.write(buf)
            if os.path.getsize(part) != hit["file_size"]:
                raise IOError(f"incomplete ({os.path.getsize(part)} of {hit['file_size']} bytes)")
            if md5_of(part) != hit["md5sum"]:
                os.remove(part)                       # corrupt: start this file from zero next attempt
                raise IOError("md5 mismatch")
            os.replace(part, dest)
            return "ok", dest
        except Exception as e:  # resets, timeouts, short reads and md5 mismatches all retry
            last = e
            time.sleep(min(2 + attempt, 30))
    return f"FAIL ({last})", dest


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out_dir")
    ap.add_argument("--no-slides", action="store_true")
    ap.add_argument("--he-only", action="store_true")
    ap.add_argument("--project", default=PROJECT)
    ap.add_argument("--slides-only", action="store_true")
    ap.add_argument("--slide-regex", default=None, help="keep only slides whose file name matches")
    ap.add_argument("--primary-site", default=None, help="e.g. 'Bronchus and lung' (CPTAC-3 mixes cancers)")
    ap.add_argument("--disease-type", default=None, help="e.g. 'Adenomas and Adenocarcinomas'")
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()

    types = [t for t in DATA_TYPES if not (a.no_slides and t == "Slide Image")]
    if a.slides_only:
        types = ["Slide Image"]
    extra = [{"op": "=", "content": {"field": f"cases.{k}", "value": v}}
             for k, v in (("primary_site", a.primary_site), ("disease_type", a.disease_type)) if v]
    hits = list_files(types, a.project, extra)
    if a.slide_regex:
        hits = [h for h in hits if h["data_type"] != "Slide Image" or re.search(a.slide_regex, h["file_name"])]
    if a.he_only:   # one H&E per patient; the other slides are IHC stains (p16, p40, ...) the pipeline does not use
        hits = [h for h in hits if h["data_type"] != "Slide Image"
                or re.search(r"[-_]HE\.", h["file_name"])]
    os.makedirs(a.out_dir, exist_ok=True)
    manifest = os.path.join(a.out_dir, "manifest.json")
    with open(manifest + ".tmp", "w") as f:
        json.dump(hits, f)
    os.replace(manifest + ".tmp", manifest)
    total = sum(h["file_size"] for h in hits)
    print(f"{len(hits)} files, {total / 1e9:.1f} GB", flush=True)

    # Small files first so the omics are usable before slides finish.
    hits.sort(key=lambda h: h["file_size"])
    fails = []
    with ThreadPoolExecutor(a.workers) as ex:
        futs = {ex.submit(fetch, h, a.out_dir): h for h in hits}
        for i, fut in enumerate(as_completed(futs), 1):
            status, dest = fut.result()
            if status.startswith("FAIL"):
                fails.append((dest, status))
            if i % 50 == 0 or status.startswith("FAIL"):
                print(f"[{i}/{len(hits)}] {status} {os.path.basename(dest)}", flush=True)
    print(f"done; {len(fails)} failed", flush=True)
    for d, s in fails:
        print("  ", s, d)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
