"""Which pilot slides still have no encoded file in stain_study/arms/, and how big are they? Read-only.

Run on Phoenix (standard library only):  python3 list_missing_slides.py
Writes missing_slides_files.txt (slide + coordinate files, for rsync --files-from) and check_slides_files.txt (3 finished slides
for a consistency check on another machine) and check_arms_files.txt (the cluster's .npz results of those 3 slides).
"""
import csv
from pathlib import Path

WSI_ROOT = Path("/path/to/scratch/sage_outputs/wsi")
ARM_DIR = Path("/path/to/scratch/sage_outputs/stain_study/arms")
COORD_DIRS = [WSI_ROOT / "trident" / "20x_256px_0px_overlap" / "patches",
              WSI_ROOT / "pilot" / "trident" / "20x_256px_0px_overlap" / "patches"]


def find_coords(sid):
    for d in COORD_DIRS:
        if not d.exists():
            continue
        p = d / f"{sid}_patches.h5"
        if p.exists():
            return p
        hits = sorted(d.glob(f"{sid}*.h5"))
        if hits:
            return hits[0]
    return None


with open(WSI_ROOT / "pilot" / "pilot_slides.csv", newline="") as f:
    pilot = [{"slide_id": str(r["slide_id"]), "path": r["path"]} for r in csv.DictReader(f)]
done = [(ARM_DIR / f"{r['slide_id']}.npz").exists() for r in pilot]
print(f"{sum(done)} of {len(pilot)} slides have an encoded file")


def listing(rows, title, out_file):
    files, total = [], 0
    for r in rows:
        c = find_coords(r["slide_id"])
        size = Path(r["path"]).stat().st_size if Path(r["path"]).exists() else 0
        total += size
        files += [r["path"]] + ([str(c)] if c else [])
        print(f"  {r['slide_id']}  {size / 1e9:.2f} GB  coords: {'yes' if c else 'MISSING'}")
    Path(out_file).write_text("\n".join(files) + "\n")
    print(f"{title}: {len(rows)} slides, {total / 1e9:.1f} GB in total -> {out_file}\n")


listing([r for r, d in zip(pilot, done) if not d], "Missing", "missing_slides_files.txt")
check = [r for r, d in zip(pilot, done) if d][:3]
listing(check, "Check slides (already encoded)", "check_slides_files.txt")
Path("check_arms_files.txt").write_text("\n".join(str(ARM_DIR / f"{r['slide_id']}.npz") for r in check) + "\n")
print("cluster results of the check slides -> check_arms_files.txt")
