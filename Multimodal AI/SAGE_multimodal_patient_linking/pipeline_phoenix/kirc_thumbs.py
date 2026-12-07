"""Low-resolution thumbnails (longest side 1024 px, JPEG) of the KIRC frozen slides before their raw files are deleted.
Usage: python kirc_thumbs.py <slide dir> <out dir>"""
import sys, pathlib, openslide
src, out = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
n = 0
for p in sorted(src.glob("*.svs")):
    t = out / f"{p.stem}.jpg"
    if not t.exists():
        openslide.OpenSlide(str(p)).get_thumbnail((1024, 1024)).convert("RGB").save(t, quality=85); n += 1
print(n, "thumbnails written;", len(list(out.glob("*.jpg"))), "in", out)
