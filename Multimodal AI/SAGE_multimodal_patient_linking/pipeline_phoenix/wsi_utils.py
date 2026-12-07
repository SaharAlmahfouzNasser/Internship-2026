"""Shared WSI preprocessing / encoding code for notebook 01 and encode_slides.py.

Kept in one module so the pilot (notebook) and the full run (batch job) use exactly the same
tile reading, stain normalization, resizing and encoder wrappers.
"""
import json
import zlib
from pathlib import Path

import numpy as np

# Which tile size (pixels at 20x) each encoder is fed. UNI/UNI2-h: TRIDENT's table says 256 px @20x.
# CONCH v1: TRIDENT's table says 512 px @20x. KEEP: its README defers to CLAM (256 px @20x by
# default) -- an assumption, not something KEEP's own docs state.
TILE_PX = {"uni": 256, "uni2h": 256, "keep": 256, "conch": 512}
IMAGENET_MEAN = (0.485, 0.456, 0.406)
IMAGENET_STD = (0.229, 0.224, 0.225)


# ----------------------------------------------------------------------------- slide metadata
def open_slide(path):
    import openslide
    return openslide.OpenSlide(str(path))


def base_mpp(slide):
    """Microns per pixel at level 0, or None if the scanner did not store it."""
    p = slide.properties
    for k in ("openslide.mpp-x", "aperio.MPP"):
        if k in p:
            try:
                return float(p[k])
            except ValueError:
                pass
    obj = p.get("openslide.objective-power") or p.get("aperio.AppMag")
    if obj:
        try:
            return 10.0 / float(obj)  # 40x -> 0.25 um/px, 20x -> 0.5 um/px
        except ValueError:
            pass
    return None


def honeybee_level_for(level_dims, tile=224, max_patches=2000):
    """Re-implementation of HoneyBee Slide._select_level (legacy mode): the first (highest-resolution)
    level whose whole-level tile grid has <= max_patches tiles; falls back to the last level."""
    sel = len(level_dims) - 1
    for i, (w, h) in enumerate(level_dims):
        if (w // tile) * (h // tile) <= max_patches:
            sel = i
            break
    return sel


def inspect_slide(path, tile=224, max_patches=2000):
    s = open_slide(path)
    dims, ds, mpp = s.level_dimensions, s.level_downsamples, base_mpp(s)
    sel = honeybee_level_for(dims, tile, max_patches)
    row = {
        "slide": Path(path).name,
        "base_mpp": mpp,
        "base_mag": (10.0 / mpp) if mpp else None,
        "n_levels": len(dims),
        "level0_w": dims[0][0],
        "level0_h": dims[0][1],
        "hb_level": sel,
        "hb_downsample": float(ds[sel]),
        "hb_mpp": (mpp * ds[sel]) if mpp else None,
        "hb_equiv_mag": (10.0 / (mpp * ds[sel])) if mpp else None,
    }
    s.close()
    return row


# ----------------------------------------------------------------------------- tiles
def read_tile(slide, x, y, size_level0, out_size):
    """Read a square covering `size_level0` level-0 pixels at (x, y), return (out_size, out_size, 3) uint8.
    Uses the best pyramid level for the needed downsample, then resizes with Lanczos."""
    from PIL import Image
    downsample = size_level0 / out_size
    level = slide.get_best_level_for_downsample(downsample)
    ld = slide.level_downsamples[level]
    read_size = int(round(size_level0 / ld))
    img = slide.read_region((int(x), int(y)), level, (read_size, read_size)).convert("RGB")
    if read_size != out_size:
        img = img.resize((out_size, out_size), Image.LANCZOS)
    return np.asarray(img)


def tissue_lab_stats(slide, max_dim=2048):
    """Per-slide mean/std of the LAB channels over tissue pixels of a thumbnail (Reinhard source stats).
    The tissue mask here (Otsu on the saturation channel) is only for these statistics; tile selection
    uses TRIDENT's segmentation."""
    import cv2
    thumb = np.asarray(slide.get_thumbnail((max_dim, max_dim)).convert("RGB"))
    sat = cv2.medianBlur(cv2.cvtColor(thumb, cv2.COLOR_RGB2HSV)[..., 1], 7)
    _, m = cv2.threshold(sat, 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU)
    mask = m > 0
    if mask.sum() < 1000:
        mask = np.ones(mask.shape, dtype=bool)
    lab = cv2.cvtColor(thumb, cv2.COLOR_RGB2LAB).astype(np.float32)
    px = lab[mask]
    return px.mean(0), px.std(0) + 1e-6


def reinhard_normalize(tile, src_mean, src_std, tgt_mean, tgt_std):
    """Reinhard colour transfer: standardize LAB channels with the slide's stats, rescale to the target."""
    import cv2
    lab = cv2.cvtColor(tile, cv2.COLOR_RGB2LAB).astype(np.float32)
    lab = (lab - src_mean) / src_std * tgt_std + tgt_mean
    lab = np.clip(lab, 0, 255).astype(np.uint8)
    return cv2.cvtColor(lab, cv2.COLOR_LAB2RGB)


def compute_reinhard_target(slide_paths):
    """Fixed reference: average of per-slide LAB tissue means / stds over the given slides."""
    means, stds = [], []
    for p in slide_paths:
        s = open_slide(p)
        m, sd = tissue_lab_stats(s)
        s.close()
        means.append(m)
        stds.append(sd)
    return {"mean": np.mean(means, 0).tolist(), "std": np.mean(stds, 0).tolist(), "n_slides": len(means)}


def load_coords(h5_path):
    """TRIDENT coordinate file -> (coords (N,2) level-0 ints, size of one tile in level-0 pixels, attrs)."""
    import h5py
    with h5py.File(h5_path, "r") as f:
        coords = f["coords"][:]
        attrs = dict(f["coords"].attrs)
    size0 = attrs.get("patch_size_level0")
    if size0 is None:
        size0 = round(attrs["patch_size"] * attrs["level0_magnification"] / attrs["target_magnification"])
    return coords, int(size0), attrs


def subsample(coords, max_tiles, slide_id, seed=0):
    if max_tiles is None or len(coords) <= max_tiles:
        return np.arange(len(coords))
    rng = np.random.default_rng(zlib.crc32(slide_id.encode()) + seed)
    return np.sort(rng.choice(len(coords), max_tiles, replace=False))


class TileDataset:
    """Torch-style dataset over tiles of one slide. The slide handle is opened lazily inside each worker."""

    def __init__(self, slide_path, coords, size_level0, out_size, norm=None):
        self.slide_path, self.coords = str(slide_path), coords
        self.size_level0, self.out_size, self.norm = size_level0, out_size, norm
        self._slide = None

    def __len__(self):
        return len(self.coords)

    def __getitem__(self, i):
        if self._slide is None:
            self._slide = open_slide(self.slide_path)
        x, y = self.coords[i]
        tile = read_tile(self._slide, x, y, self.size_level0, self.out_size)
        if self.norm is not None:
            tile = reinhard_normalize(tile, *self.norm)
        return np.ascontiguousarray(tile)


def make_norm(slide_path, target):
    """(src_mean, src_std, tgt_mean, tgt_std) for one slide, or None when target is None."""
    if target is None:
        return None
    s = open_slide(slide_path)
    m, sd = tissue_lab_stats(s)
    s.close()
    return m, sd, np.asarray(target["mean"], np.float32), np.asarray(target["std"], np.float32)


# ----------------------------------------------------------------------------- encoders
def _parse_tv_transform(t):
    """Pull (size, mean, std) out of a torchvision Compose (used for CONCH's own preprocess)."""
    size = mean = std = None
    for tr in getattr(t, "transforms", [t]):
        if hasattr(tr, "mean") and hasattr(tr, "std"):
            mean, std = tuple(tr.mean), tuple(tr.std)
        if tr.__class__.__name__ in ("Resize", "CenterCrop") and size is None:
            s = tr.size
            size = s if isinstance(s, int) else s[0]
    if size is None or mean is None:
        raise RuntimeError(f"could not parse transform: {t}")
    return size, mean, std


class Encoder:
    """Wraps one patch encoder: GPU resize + normalize, then forward. Returns a dict of feature arrays."""

    def __init__(self, name, model, input_size, mean, std, forward_fn, fp16, device):
        import torch
        self.name, self.model, self.input_size = name, model.eval().to(device), input_size
        self.mean = torch.tensor(mean, device=device).view(1, 3, 1, 1)
        self.std = torch.tensor(std, device=device).view(1, 3, 1, 1)
        self.forward_fn, self.fp16, self.device = forward_fn, fp16, device

    def prepare(self, x_uint8):
        import torch
        import torch.nn.functional as F
        x = x_uint8.to(self.device, non_blocking=True).permute(0, 3, 1, 2).float() / 255.0
        if x.shape[-1] != self.input_size:
            x = F.interpolate(x, size=(self.input_size, self.input_size), mode="bicubic",
                              antialias=True, align_corners=False).clamp(0, 1)
        return (x - self.mean) / self.std

    def prepare_pil(self, x_uint8):
        """Reference path: PIL bicubic resize (what the models' own transforms do) -- used only for a check."""
        import torch
        from PIL import Image
        out = []
        for t in x_uint8.cpu().numpy():
            im = Image.fromarray(t).resize((self.input_size, self.input_size), Image.BICUBIC)
            out.append(torch.from_numpy(np.asarray(im)))
        return self.prepare(torch.stack(out).to(self.device))

    def __call__(self, x_uint8, fp32=False, use_pil=False):
        import torch
        x = self.prepare_pil(x_uint8) if use_pil else self.prepare(x_uint8)
        with torch.no_grad(), torch.autocast("cuda", dtype=torch.float16,
                                             enabled=(self.fp16 and not fp32 and self.device != "cpu")):
            return self.forward_fn(self.model, x)


def load_encoder(name, device="cuda"):
    import torch
    if name == "uni":
        import timm
        m = timm.create_model("hf-hub:MahmoodLab/UNI", pretrained=True, img_size=224, patch_size=16,
                              init_values=1e-5, num_classes=0, dynamic_img_size=True)
        return Encoder(name, m, 224, IMAGENET_MEAN, IMAGENET_STD, lambda mod, x: {"features": mod(x).float()}, True, device)
    if name == "uni2h":
        import timm
        kw = dict(img_size=224, patch_size=14, depth=24, num_heads=24, init_values=1e-5, embed_dim=1536,
                  mlp_ratio=2.66667 * 2, num_classes=0, no_embed_class=True, mlp_layer=timm.layers.SwiGLUPacked,
                  act_layer=torch.nn.SiLU, reg_tokens=8, dynamic_img_size=True)
        m = timm.create_model("hf-hub:MahmoodLab/UNI2-h", pretrained=True, **kw)
        return Encoder(name, m, 224, IMAGENET_MEAN, IMAGENET_STD, lambda mod, x: {"features": mod(x).float()}, True, device)
    if name == "conch":
        from conch.open_clip_custom import create_model_from_pretrained
        m, preprocess = create_model_from_pretrained("conch_ViT-B-16", checkpoint_path="hf_hub:MahmoodLab/conch")
        size, mean, std = _parse_tv_transform(preprocess)

        def fwd(mod, x):  # aligned (contrastive-projected) space + pre-projection backbone feature
            return {"features": mod.encode_image(x, proj_contrast=True, normalize=False).float(),
                    "features_backbone": mod.encode_image(x, proj_contrast=False, normalize=False).float()}
        return Encoder(name, m, size, mean, std, fwd, False, device)  # CONCH runs in fp32 (as TRIDENT does)
    if name == "keep":
        import timm
        import timm.models.vision_transformer as vt
        import torch.nn.functional as F
        from transformers import AutoModel

        # KEEP's remote code swaps timm's LayerScale for RenameLayerScale, whose __init__ predates the device/dtype
        # arguments newer timm passes to every block (TypeError: ... unexpected keyword argument 'device').
        # Accept and ignore them. vt.LayerScale is deliberately left as KEEP set it (its weights need that class), so in a
        # process that has loaded KEEP, load the other timm encoders first (load_encoder order: uni, uni2h, conch, keep).
        orig_create = timm.create_model

        def create_model(*a, **k):
            ls = vt.LayerScale
            if not getattr(ls, "_accepts_dd", False):
                init0 = ls.__init__

                def init(self, *args, device=None, dtype=None, **kw):
                    init0(self, *args, **kw)
                ls.__init__, ls._accepts_dd = init, True
            return orig_create(*a, **k)
        timm.create_model = create_model
        try:
            m = AutoModel.from_pretrained("Astaxanthin/KEEP", trust_remote_code=True)
        finally:
            timm.create_model = orig_create

        def fwd(mod, x):  # same computation as KEEP's encode_image, keeping the 1024-d backbone feature too
            bb = mod.visual(x)
            return {"features": F.normalize(mod.visual_head(bb), dim=-1).float(), "features_backbone": bb.float()}
        return Encoder(name, m, 224, IMAGENET_MEAN, IMAGENET_STD, fwd, True, device)
    raise ValueError(name)


def _collate_np(items):
    return np.stack(items)


def encode_tiles(dataset, encoders, batch_size=128, num_workers=8):
    """Read each tile once, feed it to every encoder. -> {encoder: {key: (N, d) float32 array}}
    Workers hand back NumPy arrays (not torch tensors): torch's shared-memory hand-off between processes
    failed in the Jupyter session ("pin memory thread exited unexpectedly")."""
    import torch
    loader = torch.utils.data.DataLoader(dataset, batch_size=batch_size, num_workers=num_workers,
                                         shuffle=False, pin_memory=False, collate_fn=_collate_np)
    acc = {e.name: {} for e in encoders}
    for batch in loader:
        batch = torch.from_numpy(batch)
        for e in encoders:
            for k, v in e(batch).items():
                acc[e.name].setdefault(k, []).append(v.cpu())
    return {en: {k: torch.cat(v).numpy() for k, v in d.items()} for en, d in acc.items()}


# ----------------------------------------------------------------------------- evaluation metrics
def l2norm(x):
    return x / np.clip(np.linalg.norm(x, axis=1, keepdims=True), 1e-8, None)


def patient_level(emb, patients):
    """Average slide embeddings per patient -> (patient_ids, (n_patients, d))."""
    import pandas as pd
    df = pd.DataFrame(emb)
    df["p"] = list(patients)
    g = df.groupby("p").mean()
    return g.index.to_numpy(), g.to_numpy()


def same_patient_retrieval(emb, patients, ks=(1, 5)):
    """For every slide whose patient has another slide: rank of that partner slide among all other slides."""
    e = l2norm(np.asarray(emb, np.float32))
    sim = e @ e.T
    np.fill_diagonal(sim, -np.inf)
    pats = np.asarray(patients)
    ranks = []
    for i in range(len(e)):
        same = np.where((pats == pats[i]) & (np.arange(len(e)) != i))[0]
        if len(same) == 0:
            continue
        order = np.argsort(-sim[i])
        ranks.append(int(np.min(np.where(np.isin(order, same))[0])) + 1)
    ranks = np.array(ranks)
    out = {f"top{k}": float(np.mean(ranks <= k)) for k in ks}
    out.update({f"chance_top{k}": k / (len(e) - 1) for k in ks})
    out["n_queries"] = int(len(ranks))
    return out


def site_predictability(emb, sites, n_splits=5, seed=0):
    """Cross-validated balanced accuracy of predicting tissue source site from embeddings (lower = less site signature).
    Only sites with at least n_splits patients are used."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import balanced_accuracy_score
    from sklearn.model_selection import StratifiedKFold, cross_val_predict
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    sites = np.asarray(sites)
    vals, counts = np.unique(sites, return_counts=True)
    keep = np.isin(sites, vals[counts >= n_splits])
    X, y = l2norm(np.asarray(emb, np.float32))[keep], sites[keep]
    clf = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=2000))
    pred = cross_val_predict(clf, X, y, cv=StratifiedKFold(n_splits, shuffle=True, random_state=seed))
    return {"balanced_acc": float(balanced_accuracy_score(y, pred)), "chance": 1.0 / len(np.unique(y)),
            "n_sites": int(len(np.unique(y))), "n_patients": int(keep.sum())}


def label_auc(emb, labels, sites=None, n_splits=5, seed=0):
    """Cross-validated AUC of predicting a binary patient label from embeddings, plus a site-only baseline
    (if the site-only AUC is high, the label is confounded with site)."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import roc_auc_score
    from sklearn.model_selection import StratifiedKFold, cross_val_predict
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import OneHotEncoder, StandardScaler
    y = np.asarray(labels).astype(int)
    cv = StratifiedKFold(n_splits, shuffle=True, random_state=seed)
    clf = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=2000))
    p = cross_val_predict(clf, l2norm(np.asarray(emb, np.float32)), y, cv=cv, method="predict_proba")[:, 1]
    out = {"auc": float(roc_auc_score(y, p)), "n": int(len(y)), "positive_rate": float(y.mean())}
    if sites is not None:
        S = OneHotEncoder(handle_unknown="ignore").fit_transform(np.asarray(sites).reshape(-1, 1)).toarray()
        ps = cross_val_predict(LogisticRegression(C=1.0, max_iter=2000), S, y, cv=cv, method="predict_proba")[:, 1]
        out["site_only_auc"] = float(roc_auc_score(y, ps))
    return out
