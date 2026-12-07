"""Stain normalization for notebook 20: Macenko and Vahadane, fitted once per SLIDE and applied to every tile of that slide.

Why per slide: fitting on each 256 px tile is slow (Vahadane) and unstable (a tile with little eosin gives a wrong stain vector),
and tiles of one slide share one stain. The same choice was made for Reinhard in notebook 01 (source statistics per slide).

Method (both): optical density OD = -ln((I + 1) / 256). A tissue pixel is OD = W @ c, with W (3 x 2) the colours of hematoxylin (H)
and eosin (E) and c >= 0 their amounts. Fitting a slide gives its own W_s and the 99th percentile of its amounts (maxC_s). Normalizing
re-expresses each pixel's amounts with the REFERENCE colours W_ref and scales them so the slide's maxC_s becomes maxC_ref.
  Macenko   W from the plane of the two largest OD directions, taking the extreme angles (1st and 99th percentile) as H and E
            (Macenko et al. 2009).
  Vahadane  W from sparse non-negative matrix factorization of OD, an L1 penalty on the amounts (Vahadane et al. 2016); here
            scikit-learn's dictionary learning with positive code and positive atoms.
The reference is the average W and maxC over the pilot slides, frozen once (same idea as the Reinhard reference of notebook 01).
Written in NumPy so that it does not depend on a stain package whose interface could not be checked here.
"""
import os
from pathlib import Path

import numpy as np

OD_BETA = 0.15            # a pixel counts as tissue when its OD exceeds this in all three channels (Macenko's default)


# ----------------------------------------------------------------------------- optical density
def rgb_to_od(rgb):
    return -np.log((np.asarray(rgb, np.float32) + 1.0) / 256.0)


def od_to_rgb(od):
    return np.clip(256.0 * np.exp(-od) - 1.0, 0, 255).astype(np.uint8)


def tissue_od(tiles, beta=OD_BETA, max_pixels=50000, seed=0):
    """OD of the tissue pixels of a stack of tiles (n, h, w, 3) uint8, at most max_pixels of them (random, seeded)."""
    od = rgb_to_od(np.asarray(tiles).reshape(-1, 3))
    od = od[(od > beta).all(1)]
    if len(od) > max_pixels:
        od = od[np.random.default_rng(seed).choice(len(od), max_pixels, replace=False)]
    return od


def _order_he(W):
    """Columns -> [hematoxylin, eosin], unit length. Hematoxylin absorbs more red than eosin."""
    W = W / np.linalg.norm(W, axis=0, keepdims=True)
    return W if W[0, 0] >= W[0, 1] else W[:, ::-1]


# ----------------------------------------------------------------------------- fitting one slide
def macenko_stain_matrix(od, alpha=1.0):
    if len(od) < 500:
        raise ValueError(f"only {len(od)} tissue pixels")
    _, vecs = np.linalg.eigh(np.cov(od.T))
    plane = vecs[:, [1, 2]].copy()                       # the two largest directions
    for j in range(2):
        if plane[0, j] < 0:
            plane[:, j] *= -1
    proj = od @ plane
    phi = np.arctan2(proj[:, 1], proj[:, 0])
    lo, hi = np.percentile(phi, alpha), np.percentile(phi, 100 - alpha)
    v1 = plane @ np.array([np.cos(lo), np.sin(lo)])
    v2 = plane @ np.array([np.cos(hi), np.sin(hi)])
    return _order_he(np.stack([v1, v2], axis=1))


def vahadane_stain_matrix(od, lam=0.1, max_pixels=20000, seed=0):
    from sklearn.decomposition import MiniBatchDictionaryLearning
    if len(od) < 500:
        raise ValueError(f"only {len(od)} tissue pixels")
    if len(od) > max_pixels:
        od = od[np.random.default_rng(seed).choice(len(od), max_pixels, replace=False)]
    dl = MiniBatchDictionaryLearning(n_components=2, alpha=lam, batch_size=256, max_iter=100, positive_code=True,
                                     positive_dict=True, fit_algorithm="cd", transform_algorithm="lasso_cd",
                                     transform_alpha=lam, random_state=seed, n_jobs=1)
    dl.fit(od.astype(np.float64))
    W = _order_he(dl.components_.T)
    if float(W[:, 0] @ W[:, 1]) > 0.99:
        raise ValueError("the two stain vectors collapsed onto each other")
    return W


def concentrations(od, W):
    """Amounts c >= 0 of the two stains for OD pixels (n, 3): least squares on the stain colours, negatives set to 0."""
    return np.clip(od @ np.linalg.pinv(W).T, 0.0, None)


def fit_slide(tiles, method, seed=0):
    """-> dict(W (3,2), maxc (2,)) for one slide from its sampled tiles."""
    od = tissue_od(tiles, seed=seed)
    W = macenko_stain_matrix(od) if method == "macenko" else vahadane_stain_matrix(od, seed=seed)
    maxc = np.percentile(concentrations(od, W), 99, axis=0)
    return {"W": W, "maxc": np.maximum(maxc, 1e-3)}


def make_reference(fits):
    """Frozen reference from several slides' fits: average colours (columns re-normalized) and average maxC."""
    W = np.mean([f["W"] for f in fits], axis=0)
    return {"W": W / np.linalg.norm(W, axis=0, keepdims=True), "maxc": np.mean([f["maxc"] for f in fits], axis=0)}


# ----------------------------------------------------------------------------- applying
def stain_normalize(tile, src, ref):
    """tile (h, w, 3) uint8 -> normalized tile. src, ref: dicts with W and maxc."""
    shape = tile.shape
    od = rgb_to_od(tile).reshape(-1, 3)
    c = concentrations(od, src["W"]) * (ref["maxc"] / src["maxc"])
    return od_to_rgb((c @ ref["W"].T).astype(np.float32)).reshape(shape)


# ----------------------------------------------------------------------------- a dataset that returns every arm of each tile
class MultiArmTileDataset:
    """Torch-style dataset: each item is the same tile under every arm, stacked as (n_arms, size, size, 3) uint8.
    arms: list of (name, kind, params) with kind in {"none", "reinhard", "stain"}; params are
      reinhard: (src_mean, src_std, tgt_mean, tgt_std)      stain: (src_dict, ref_dict)
    The tile is read once, then each normalization is applied to it."""

    def __init__(self, slide_path, coords, size_level0, out_size, arms):
        self.slide_path, self.coords, self.size_level0, self.out_size, self.arms = str(slide_path), coords, size_level0, out_size, arms
        self._slide = None

    def __len__(self):
        return len(self.coords)

    def __getitem__(self, i):
        import wsi_utils as W
        if self._slide is None:
            self._slide = W.open_slide(self.slide_path)
        x, y = self.coords[i]
        tile = W.read_tile(self._slide, x, y, self.size_level0, self.out_size)
        out = []
        for _, kind, p in self.arms:
            if kind == "none":
                out.append(tile)
            elif kind == "reinhard":
                out.append(W.reinhard_normalize(tile, *p))
            else:
                out.append(stain_normalize(tile, *p))
        return np.ascontiguousarray(np.stack(out))


def _collate(items):
    return np.stack(items)


def encode_arms(dataset, encoders, enc_keys, n_arms, batch_size=32, num_workers=8):
    """Read each tile once, run every encoder on every arm. -> ({(encoder, arm_index): mean feature (d,)}, number of tiles).
    Workers hand back NumPy arrays (torch shared memory failed in the Jupyter session, see wsi_utils.encode_tiles)."""
    import torch
    loader = torch.utils.data.DataLoader(dataset, batch_size=batch_size, num_workers=num_workers, shuffle=False,
                                         pin_memory=False, collate_fn=_collate)
    sums, n = {}, 0
    for batch in loader:
        t = torch.from_numpy(batch)
        for a in range(n_arms):
            xa = t[:, a].contiguous()
            for e in encoders:
                f = e(xa)[enc_keys[e.name]].double().sum(0).cpu().numpy()
                sums[(e.name, a)] = sums.get((e.name, a), 0.0) + f
        n += len(batch)
    return {k: v / n for k, v in sums.items()}, n


def save_npz_atomic(path, **arrays):
    path = Path(path)
    tmp = path.with_name(path.stem + ".tmp.npz")
    np.savez(tmp, **arrays)
    if tmp.stat().st_size == 0:
        tmp.unlink()
        raise RuntimeError("wrote an empty file")
    os.replace(tmp, path)


# ----------------------------------------------------------------------------- how stable is each embedding dimension across arms
def dimension_stability(arm_matrices):
    """arm_matrices: list of (n_slides, d) arrays, the SAME slides in the same order, one per normalization (the unnormalized one included).
    For every dimension: the average over pairs of arms of the Pearson correlation, across slides, of that dimension between the two arms.
    1 = the dimension ranks the slides the same way whatever the normalization; low = the normalization changes what that dimension says.
    A constant shift of a dimension (the same for every slide) does not matter here, only a change of the slides' order does."""
    Z = [(M - M.mean(0)) / np.maximum(M.std(0), 1e-12) for M in (np.asarray(m, np.float64) for m in arm_matrices)]
    n, k = Z[0].shape[0], len(Z)
    tot, pairs = np.zeros(Z[0].shape[1]), 0
    for a in range(k):
        for b in range(a + 1, k):
            tot += (Z[a] * Z[b]).sum(0) / n
            pairs += 1
    return tot / pairs


def hospital_share_per_dimension(X, groups):
    """Between-group variance / total variance for every column of X (the eta^2 of notebook 19, on raw dimensions)."""
    X = np.asarray(X, np.float64)
    groups = np.asarray(groups)
    total = ((X - X.mean(0)) ** 2).sum(0)
    between = np.zeros(X.shape[1])
    for g in np.unique(groups):
        m = groups == g
        between += m.sum() * (X[m].mean(0) - X.mean(0)) ** 2
    return between / np.maximum(total, 1e-12)


def excess_between_variance(X, groups):
    """Between-group variance of each column of X, minus what shuffled group labels give on average, (k - 1) / (n - 1) of the total.
    Positive = the groups really differ in that column; about 0 = no more than chance. Variances are per row (divided by n), so the
    values before and after a normalization are in the same units and can be compared as a ratio."""
    X = np.asarray(X, np.float64)
    groups = np.asarray(groups)
    n, mu = len(X), X.mean(0)
    total = ((X - mu) ** 2).sum(0) / n
    between = sum((groups == g).sum() * (X[groups == g].mean(0) - mu) ** 2 for g in np.unique(groups)) / n
    return between - (len(np.unique(groups)) - 1) / (n - 1) * total
