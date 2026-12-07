"""Download files under one prefix of the public CHIMERA S3 bucket (no credentials needed).

Writes <out>/<path after prefix>, through a .part file renamed only when the size matches the listing
(and the md5 matches the ETag for single-part uploads), so re-running skips finished files.

Usage: python -I download_chimera_s3.py <prefix> <out_dir>
  e.g. v2/task3/features/coordinates/   v2/RNA_masks/
"""
import hashlib
import os
import re
import sys
import time
import urllib.parse
import urllib.request

BUCKET = "https://chimera-challenge.s3.amazonaws.com"


def list_keys(prefix):
    keys, token = [], None
    while True:
        q = {"list-type": "2", "prefix": prefix, "max-keys": "1000"}
        if token:
            q["continuation-token"] = token
        xml = urllib.request.urlopen(f"{BUCKET}/?{urllib.parse.urlencode(q)}", timeout=120).read().decode()
        for blk in re.findall(r"<Contents>(.*?)</Contents>", xml, re.S):
            key = re.search(r"<Key>(.*?)</Key>", blk).group(1)
            size = int(re.search(r"<Size>(\d+)</Size>", blk).group(1))
            etag = re.search(r"<ETag>&quot;(.*?)&quot;</ETag>", blk).group(1)
            if size and not key.endswith("/"):
                keys.append((key, size, etag))
        m = re.search(r"<NextContinuationToken>(.*?)</NextContinuationToken>", xml)
        if not m:
            return keys
        token = m.group(1)


def fetch(key, size, etag, dest, retries=10):
    if os.path.exists(dest) and os.path.getsize(dest) == size:
        return "skip"
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    part = dest + ".part"
    for attempt in range(1, retries + 1):
        try:
            urllib.request.urlretrieve(f"{BUCKET}/{urllib.parse.quote(key)}", part)
            if os.path.getsize(part) != size:
                raise IOError("size mismatch")
            if "-" not in etag:  # single-part upload: ETag is the md5
                h = hashlib.md5()
                with open(part, "rb") as f:
                    for chunk in iter(lambda: f.read(1 << 22), b""):
                        h.update(chunk)
                if h.hexdigest() != etag:
                    raise IOError("md5 mismatch")
            os.replace(part, dest)
            return "ok"
        except Exception as e:
            if attempt == retries:
                return f"FAIL ({e})"
            time.sleep(2 * attempt)


def main():
    prefix, out = sys.argv[1], sys.argv[2]
    keys = list_keys(prefix)
    print(f"{prefix}: {len(keys)} files, {sum(k[1] for k in keys) / 1e9:.2f} GB", flush=True)
    fails = 0
    for key, size, etag in keys:
        status = fetch(key, size, etag, os.path.join(out, key[len(prefix):]))
        if status.startswith("FAIL"):
            fails += 1
            print(status, key, flush=True)
    print(f"done; {fails} failed", flush=True)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
