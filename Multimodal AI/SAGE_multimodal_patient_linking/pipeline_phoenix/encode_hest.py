"""Encode HEST-1k spot patches (patches/<id>.h5: img N x 224 x 224 x 3 uint8 at about 0.5 um/px, one patch per Visium spot, with
barcode and coords) with UNI and KEEP, using the same encoder wrappers as encode_slides.py (wsi_utils.load_encoder; UNI loaded before
KEEP). Note: HEST patches are 224 px at 20x (112 um), our slide tiles are 256 px at 20x (128 um), both resized to 224 for the encoders.

Writes <out>/<id>.h5 with uni_features (N x 1024), keep_features_backbone (N x 1024), barcode, coords (fp16 features). Atomic writes;
finished sections are skipped, so the job can be resubmitted.

Usage: python encode_hest.py <patches dir> <out dir> [--batch 256]
"""
import os
import sys
from pathlib import Path

import h5py
import numpy as np
import torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import wsi_utils as W


def main():
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    bs = int(sys.argv[sys.argv.index("--batch") + 1]) if "--batch" in sys.argv else 256
    out.mkdir(parents=True, exist_ok=True)
    files = sorted(src.glob("*.h5"))
    todo = [f for f in files if not (out / f.name).exists()]
    print(f"{len(files)} sections, {len(todo)} to encode", flush=True)
    if not todo:
        return
    encs = [W.load_encoder("uni"), W.load_encoder("keep")]          # UNI before KEEP (KEEP swaps timm's LayerScale)
    for i, f in enumerate(todo, 1):
        with h5py.File(f, "r") as h:
            img, coords = h["img"], h["coords"][:]
            barcode = np.array([b[0] if isinstance(b, (list, np.ndarray)) else b for b in h["barcode"][:]])
            feats = {"uni_features": [], "keep_features_backbone": []}
            for s in range(0, len(img), bs):
                x = torch.from_numpy(np.ascontiguousarray(img[s:s + bs]))
                feats["uni_features"].append(encs[0](x)["features"].cpu().numpy())
                feats["keep_features_backbone"].append(encs[1](x)["features_backbone"].cpu().numpy())
        tmp = out / (f.stem + ".tmp")
        with h5py.File(tmp, "w") as o:
            for k, v in feats.items():
                o.create_dataset(k, data=np.concatenate(v).astype(np.float16))
            o.create_dataset("coords", data=coords)
            o.create_dataset("barcode", data=barcode.astype("S"))
        os.replace(tmp, out / f.name)
        print(f"[{i}/{len(todo)}] {f.stem}: {len(coords)} spots", flush=True)
    print("done", flush=True)


if __name__ == "__main__":
    main()
