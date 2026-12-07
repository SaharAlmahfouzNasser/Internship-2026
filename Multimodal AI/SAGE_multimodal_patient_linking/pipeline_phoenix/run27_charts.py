"""Run 27 charts: co-carrier lift by cosine bin (A1) and group gains over the shuffled space, BLCA vs KIRC (Part B)."""
import json, sys
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
R = Path(sys.argv[1]); out = R / "A2"
SURF, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e4e3de"
COL = {"mut": "#2a78d6", "cna": "#eb6834", "dclin": "#1baf7a"}
NAME = {"mut": "mutation", "cna": "copy number", "dclin": "disease-clinical"}
b = pd.read_csv(R / "partA" / "A1_lift_by_cosine_bin.csv"); b = b[b.scheme == "site"].reset_index(drop=True)
lab = [f"{lo:g} to {hi:g}" if lo > -1 else "below 0" for lo, hi in zip(b.bin_lo, b.bin_hi.clip(upper=1))]
lab[-1] = "0.5 and above"
x = np.arange(len(b))
fig, ax = plt.subplots(figsize=(9, 4.6), facecolor=SURF); ax.set_facecolor(SURF)
ax.axhline(1, color=INK2, lw=1, ls=":", zorder=1); ax.text(-0.35, 1.012, "chance", color=INK2, fontsize=8)
cut = 5.5; ax.axvline(cut, color=INK2, lw=1, zorder=1); ax.text(cut + 0.05, 1.47, "edge cutoff 0.409", color=INK2, fontsize=8)
for g in ("cna", "dclin", "mut"):
    ax.plot(x, b[f"lift_{g}"], color=COL[g], lw=2, marker="o", ms=6, mfc=COL[g], mec=SURF, mew=1.5, zorder=3)
    ax.text(x[-1] + 0.12, b[f"lift_{g}"].iloc[-1], NAME[g], color=INK, fontsize=9, va="center")
ax.set_xticks(x); ax.set_xticklabels(lab, fontsize=8, color=INK2); ax.set_xlim(-0.4, len(b) + 0.9)
ax.set_ylabel("co-carrier lift (1 = chance)", fontsize=9, color=INK2); ax.tick_params(colors=INK2, labelsize=8)
ax.set_xlabel("cosine between the two patients (bins of all pairs)", fontsize=9, color=INK2)
for s in ("top", "right"): ax.spines[s].set_visible(False)
for s in ("left", "bottom"): ax.spines[s].set_color(GRID)
ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
fig.suptitle("Closer pairs share more, with no step at the edge cutoff", x=0.01, ha="left", fontsize=12, color=INK)
fig.text(0.01, 0.905, "TCGA-BLCA, held-out hospitals (run 27 A1). Lift = how often both patients carry a call, divided by chance.", fontsize=8, color=INK2)
fig.tight_layout(rect=(0, 0, 1, 0.9))
for e in ("png", "svg"): fig.savefig(out / f"A1_lift_by_cosine.{e}", dpi=300, facecolor=SURF)
plt.close(fig)
# Part B: gain over shuffled by group
rows = []
for c, nm in (("blca", "Bladder (TCGA-BLCA)"), ("kirc", "Kidney (TCGA-KIRC)")):
    s = json.load(open(R / "partB" / f"{c}_summary.json"))["site"]["mol_minus_clin_vs_shuffled"]
    rows.append((nm, s["mol"], s["clin"], s["point"], s["lo"], s["hi"]))
fig, ax = plt.subplots(figsize=(7.5, 3.6), facecolor=SURF); ax.set_facecolor(SURF)
y = np.arange(len(rows)); h = 0.34
for i, (nm, mol, cl, d, lo, hi) in enumerate(rows):
    ax.barh(i + h / 2 + 0.02, mol, height=h, color=COL["mut"]); ax.barh(i - h / 2 - 0.02, cl, height=h, color=COL["dclin"])
    ax.text(mol + 0.002, i + h / 2 + 0.02, f"molecular +{mol:.3f}", va="center", fontsize=8, color=INK)
    ax.text(cl + 0.002, i - h / 2 - 0.02, f"disease-clinical +{cl:.3f}", va="center", fontsize=8, color=INK)
    ax.text(0.1, i, f"difference {d:+.3f}\n(95% CI {lo:+.3f} to {hi:+.3f})", va="center", fontsize=8, color=INK2)
ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=9, color=INK); ax.set_xlim(0, 0.14)
ax.set_xlabel("mean neighbour AUC gain over the shuffled-pair space", fontsize=9, color=INK2); ax.tick_params(colors=INK2, labelsize=8)
for s in ("top", "right"): ax.spines[s].set_visible(False)
for s in ("left", "bottom"): ax.spines[s].set_color(GRID)
fig.suptitle("Neither cancer shows neighbours sharing molecular state more than clinical state", x=0.01, ha="left", fontsize=11, color=INK)
fig.text(0.01, 0.875, "Held-out hospitals (run 27 Part B). Each trait enters as AUC (shared space) minus AUC (shuffled space).", fontsize=8, color=INK2)
fig.tight_layout(rect=(0, 0, 1, 0.86))
for e in ("png", "svg"): fig.savefig(out / f"B_molecular_vs_clinical.{e}", dpi=300, facecolor=SURF)
print("charts written")
