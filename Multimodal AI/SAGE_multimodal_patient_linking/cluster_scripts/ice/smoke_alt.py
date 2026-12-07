import sys, time, numpy as np
sys.path.insert(0, "/path/to/ice_home/scratch/sage_code")
import alt_aligners as AA, crosscohort_utils as CC
rng = np.random.default_rng(0); Z = rng.normal(size=(300, 8))
a = np.hstack([Z, rng.normal(size=(300, 56))]).astype(np.float32); b = np.hstack([Z @ rng.normal(size=(8, 8)), rng.normal(size=(300, 56))]).astype(np.float32)
tr, te = np.arange(220), np.arange(220, 300)
for m, kw in [("sotalign", dict(alpha=0.001)), ("sotalign", dict(alpha=0.1)), ("temi_style", {})]:
    t = time.time(); S = AA.similarity(m, a[tr], b[tr], a[te], b[te], 0, a[te][::-1], b[te], **kw)
    print(m, kw, "lift pool20", round(CC.pooled_top5(S, 20)["lift"], 2), f"{time.time()-t:.1f}s", flush=True)
S = CC.similarity(a[tr], b[tr], a[te], b[te], "direct", 0); print("direct lift", round(CC.pooled_top5(S, 20)["lift"], 2))
S = CC.similarity(a[tr], b[tr], a[te], b[te], "shuffled", 0); print("shuffled lift", round(CC.pooled_top5(S, 20)["lift"], 2))
