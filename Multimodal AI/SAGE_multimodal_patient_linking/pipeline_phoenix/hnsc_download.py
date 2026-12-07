"""HNSC (hnsc_dx_test_plan.md, Final version change 7): adds a hard stop checked BEFORE EACH FILE: a file is skipped (SKIP-SPACE) if the scratch
quota left (from `lfs quota`) minus the file size would fall below 25 GB.

Download the fixed list (kirc_manifest.json) to <out>/<data_type>/<file_name>.
Uses download_htmcp_cc.fetch: .part file, md5 check, resume with Range, many retries. Re-running skips verified files.
Stops before starting if the space left (the smaller of filesystem free space and the user quota left) is below the remaining
bytes + 20 GB. The quota left is --quota-gb minus what is already stored under --quota-root (ICE scratch: 300 GB on ~/scratch).

Usage: python3 -I kirc_download.py <manifest json> <out dir> [--workers 4] [--quota-gb 300] [--quota-root ~/scratch]
"""
import argparse, json, os, shutil, sys
from concurrent.futures import ThreadPoolExecutor, as_completed

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from download_htmcp_cc import fetch

ap = argparse.ArgumentParser()
ap.add_argument("manifest"); ap.add_argument("out"); ap.add_argument("--workers", type=int, default=4)
ap.add_argument("--quota-gb", type=float, default=300); ap.add_argument("--quota-root", default=os.path.expanduser("~/scratch"))
a = ap.parse_args()
hits = json.load(open(a.manifest))
os.makedirs(a.out, exist_ok=True)
done = lambda h: os.path.exists(os.path.join(a.out, h["data_type"].replace(" ", "_"), h["file_name"]))
left = sum(h["file_size"] for h in hits if not done(h))


def stored(root):
    """Bytes stored under root (allocated blocks, as du counts them; each file once)."""
    seen, n = set(), 0
    for d, _, fs in os.walk(root):
        for f in fs:
            try:
                st = os.lstat(os.path.join(d, f))
            except OSError:
                continue
            if (st.st_dev, st.st_ino) not in seen:
                seen.add((st.st_dev, st.st_ino)); n += st.st_blocks * 512
    return n


fs_free = shutil.disk_usage(a.out).free
def quota_used():
    """Used GB from pace-quota (fast); None if unavailable."""
    import subprocess
    try:
        out = subprocess.run(["pace-quota"], capture_output=True, text=True, timeout=120).stdout
        line = [l for l in out.splitlines() if l.strip().startswith("Scratch")][0]
        return float(line.split()[1]) * 1e9
    except Exception:
        return None


used = quota_used()
used = stored(a.quota_root) if used is None else used   # the walk is slow on Lustre (hundreds of thousands of files)
quota_free = a.quota_gb * 1e9 - used
free = min(fs_free, quota_free)
print(f"{len(hits)} files, {sum(h['file_size'] for h in hits) / 1e9:.1f} GB total, {left / 1e9:.1f} GB left to fetch; "
      f"filesystem free {fs_free / 1e9:.0f} GB; quota {a.quota_gb:.0f} GB, used {used / 1e9:.1f} GB under {a.quota_root}, "
      f"left {quota_free / 1e9:.1f} GB", flush=True)
if free < left + 20e9:
    sys.exit("not enough free space; nothing downloaded")
hits.sort(key=lambda h: h["file_size"])          # omics first
import subprocess, threading
_lock = threading.Lock()
def lfs_free():
    out = subprocess.run(["lfs", "quota", "-u", os.environ["USER"], "/storage/ice1"], capture_output=True, text=True, timeout=60).stdout
    f = out.split("\n")[-2].split(); return (int(f[3]) - int(f[1].rstrip("*"))) * 1024
def guarded(h):
    dest = os.path.join(a.out, h["data_type"].replace(" ", "_"), h["file_name"])
    if os.path.exists(dest):
        return fetch(h, a.out)
    with _lock:
        if lfs_free() - h["file_size"] < 25e9:
            return ("FAIL SKIP-SPACE (under 25 GB free)", dest)
    return fetch(h, a.out)
fails = []
with ThreadPoolExecutor(a.workers) as ex:
    futs = {ex.submit(guarded, h): h for h in hits}
    for i, f in enumerate(as_completed(futs), 1):
        st, dest = f.result()
        if st.startswith("FAIL"):
            fails.append((dest, st))
        if i % 200 == 0 or st.startswith("FAIL") or futs[f]["data_type"] == "Slide Image" and i % 25 == 0:
            print(f"[{i}/{len(hits)}] {st} {os.path.basename(dest)}", flush=True)
print(f"done; {len(fails)} failed", flush=True)
for d, s in fails:
    print("  ", s, d)
sys.exit(1 if fails else 0)
