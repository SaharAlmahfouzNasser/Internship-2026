"""Download the HEST-1k subset used for the region-match upper bound: human cancer sections profiled with Visium / Visium HD
(194 sections in v1.3.0). Only the spatial expression (st/<id>.h5ad) and the spot image patches (patches/<id>.h5); full slides skipped.
Uses huggingface_hub (resumes partial files; skips finished ones).

Usage: python download_hest.py <HEST_v1_3_0.csv> <out dir>
"""
import csv
import sys

from huggingface_hub import hf_hub_download

meta = list(csv.DictReader(open(sys.argv[1])))
sel = [m for m in meta if m["species"] == "Homo sapiens" and m["disease_state"] in ("Cancer", "Tumor")
       and m["st_technology"] in ("Visium", "Visium HD")]
print(len(sel), "sections", flush=True)
fails = []
for i, m in enumerate(sel, 1):
    for f in (f"st/{m['id']}.h5ad", f"patches/{m['id']}.h5"):
        try:
            hf_hub_download("MahmoodLab/hest", f, repo_type="dataset", local_dir=sys.argv[2])
        except Exception as e:  # keep going; failures listed at the end for a rerun
            fails.append((f, str(e)[:120]))
    if i % 20 == 0:
        print(f"{i}/{len(sel)} sections", flush=True)
print("done;", len(fails), "failed", flush=True)
for f in fails:
    print(" ", f)
