import sys, numpy as np, tifffile, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
C = "/path/to/scratch/chimera_task3"
fig, axes = plt.subplots(1, 2, figsize=(14, 7))
for ax, pid in zip(axes, ["3B_321", "3B_322"]):
    with tifffile.TiffFile(f"{C}/raw_check/{pid}_HE.tif") as t:
        lv = min((s for s in t.series[0].levels if max(s.shape[:2]) >= 1500), key=lambda s: max(s.shape[:2]))
        img = lv.asarray(); full = t.series[0].levels[0].shape[:2]
    def lvl(path, shape):
        with tifffile.TiffFile(path) as t:
            p = min(t.pages, key=lambda p: abs(p.shape[0] - shape[0]))
            m = p.asarray() > 0
        from PIL import Image
        return np.array(Image.fromarray(m.astype(np.uint8) * 255).resize((shape[1], shape[0]), Image.NEAREST)) > 0
    rna = lvl(f"{C}/rna_masks/{pid[1:]}.tif", img.shape[:2]); tis = lvl(f"{C}/he_tissue_masks/{pid}_HE_mask.tif", img.shape[:2])
    ax.imshow(img[..., :3])
    ax.contour(tis, levels=[0.5], colors="cyan", linewidths=0.8)
    ax.contour(rna, levels=[0.5], colors="yellow", linewidths=1.5)
    ax.set_title(f"{pid}: RNA mask (yellow) vs tissue mask (cyan); {100*(rna&tis).sum()/max(rna.sum(),1):.0f}% of RNA area on tissue")
    ax.axis("off")
plt.tight_layout(); plt.savefig(f"{C}/raw_check/mask_overlay.png", dpi=110)
print("saved", img.shape, full)
