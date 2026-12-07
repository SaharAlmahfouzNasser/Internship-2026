import os, sys, random
import numpy as np, tifffile
C = sys.argv[1]
def load(p):
    with tifffile.TiffFile(p) as t:
        pg = min(t.pages, key=lambda q: q.shape[0] * q.shape[1])   # smallest level is enough for overlap
        return t.pages[0].shape[:2], (pg.asarray() > 0).squeeze()
rna = sorted(f for f in os.listdir(f"{C}/rna_masks") if f.endswith(".tif"))
print("example rna mask levels:", [p.shape for p in tifffile.TiffFile(f"{C}/rna_masks/{rna[0]}").pages][:4])
print("example tissue mask levels:", [p.shape for p in tifffile.TiffFile(f"{C}/he_tissue_masks/3A_001_HE_mask.tif").pages][:4])
def overlap(a, b):
    from PIL import Image
    if a.shape != b.shape:
        b = np.array(Image.fromarray(b.astype(np.uint8)).resize(a.shape[::-1], Image.NEAREST)) > 0
    return (a & b).sum() / max(a.sum(), 1)
rows, ids = [], []
for f in rna:
    cohort, num = f[:-4].split("_")
    tm = f"{C}/he_tissue_masks/3{cohort}_{num}_HE_mask.tif"
    if not os.path.exists(tm):
        rows.append((f, "no task-3 patient", None, None)); continue
    (s1, a), (s2, b) = load(f"{C}/rna_masks/{f}"), load(tm)
    rows.append((f, "ok", s1 == s2, overlap(a, b))); ids.append((f, tm))
miss = [r for r in rows if r[1] != "ok"]
ok = [r for r in rows if r[1] == "ok"]
print(f"{len(rna)} RNA masks; {len(ok)} have a same-numbered task-3 patient; missing: {[r[0] for r in miss]}")
print("full-res size identical to the tissue mask:", sum(bool(r[2]) for r in ok), "of", len(ok))
ov = np.array([r[3] for r in ok]); print("share of RNA region inside tissue (matched): median %.3f, min %.3f" % (np.median(ov), ov.min()))
random.seed(0); sh = [t for _, t in ids]; random.shuffle(sh)
sov, ssz = [], 0
for (f, _), tm in zip(ids, sh):
    (s1, a), (s2, b) = load(f"{C}/rna_masks/{f}"), load(tm); ssz += s1 == s2; sov.append(overlap(a, b))
print("shuffled pairs: same size %d of %d, overlap median %.3f" % (ssz, len(ids), np.median(sov)))
print("lowest matched overlaps:", sorted(((round(r[3], 3), r[0]) for r in ok))[:5])
