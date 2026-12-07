import os
import json
import urllib.request
from tqdm import tqdm

manifest_path = os.path.expanduser("~/scratch/TCGA-BLCA/manifests/mirna_gdc_manifest.json")
target_dir = os.path.expanduser("~/scratch/TCGA-BLCA/mirna")
os.makedirs(target_dir, exist_ok=True)

with open(manifest_path, "r") as f:
    manifest = json.load(f)

print(f"Streaming {len(manifest)} miRNA files into {target_dir}...")

for item in tqdm(manifest, desc="Downloading GDC files"):
    dest = os.path.join(target_dir, item["filename"])
    if os.path.exists(dest) and os.path.getsize(dest) == item["size"]:
        continue
    url = f"https://api.gdc.cancer.gov/data/{item['id']}"
    urllib.request.urlretrieve(url, dest)

print("\nDownload process complete.")
