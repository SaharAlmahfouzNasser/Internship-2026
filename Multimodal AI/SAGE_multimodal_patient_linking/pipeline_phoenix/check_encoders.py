"""Load all four encoders the way the batch job does and run two random tiles through each (CPU, ~a few minutes).
Run from the folder holding wsi_utils.py, in the sage env:   python check_encoders.py
Expected output widths: uni 1024 | uni2h 1536 | conch 512 (+512 backbone) | keep 768 (+1024 backbone).
READ THE WARNINGS TOO: a 'Some weights ... were not initialized' / 'missing keys' message printed while loading means the
weights did not load and the embeddings would be meaningless."""
import sys
import time

import numpy as np
import torch

sys.path.insert(0, ".")
import wsi_utils as W

for name in ["uni", "uni2h", "conch", "keep"]:
    t = time.time()
    e = W.load_encoder(name, "cpu")
    px = W.TILE_PX[name]
    x = torch.from_numpy(np.random.default_rng(0).integers(0, 255, size=(2, px, px, 3), dtype=np.uint8))
    out = e(x, fp32=True)
    print(f"\n>>> {name}: {({k: tuple(v.shape) for k, v in out.items()})}  finite: "
          f"{all(bool(torch.isfinite(v).all()) for v in out.values())}  ({time.time() - t:.0f}s)\n", flush=True)
    del e
print("ALL FOUR ENCODERS LOADED AND RAN")
