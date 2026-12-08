import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
INK, INK2, GRID, BLUE, ORANGE, GRAY = "#191919", "#666666", "#e6e6e6", "#257de0", "#f47230", "#b5b5b5"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "text.color": INK, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.edgecolor": GRID})
def style(ax):
    for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
    ax.tick_params(length=0)

# Figure 1: retrieval by cohort (report Table 1)
rows = [("Bladder (TCGA-BLCA)", 90, ""), ("Kidney (TCGA-KIRC)", 85, ""), ("Ovary, protein (PTRC-HGSOC)", 81, ""),
        ("Lung adenocarcinoma (CPTAC-LUAD)", 80, "*"), ("Head and neck (TCGA-HNSC)", 79, ""),
        ("Cervix (CGCI-HTMCP-CC)", 72, "*"), ("Normal lung (GTEx)", 67, ""), ("Shuffled pairs (control)", 25, "")]
fig, ax = plt.subplots(figsize=(8.2, 4.4), dpi=200)
y = list(range(len(rows)))[::-1]
for yi, (lab, v, m) in zip(y, rows):
    c = GRAY if "Shuffled" in lab else BLUE
    ax.add_patch(FancyBboxPatch((0, yi - 0.32), v, 0.64, boxstyle="round,pad=0,rounding_size=0.12", fc=c, ec="white", lw=1.5, mutation_aspect=0.04))
    ax.text(v + 1.2, yi, f"{v}%{m}", va="center", fontsize=10.5, color=INK)
ax.axvline(25, color=INK2, ls=":", lw=1.2); ax.text(25.8, len(rows) - 0.45, "chance (25%)", color=INK2, fontsize=9.5, va="bottom")
ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows]); ax.set_xlim(0, 100); ax.set_ylim(-0.6, len(rows) - 0.1)
ax.set_xticks([0, 25, 50, 75, 100]); ax.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
ax.xaxis.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True); style(ax)
ax.set_xlabel("Patients whose own slide ranks in the top 5 of 20 candidates")
fig.suptitle("Slide retrieval from molecular data replicates across cancers", x=0.02, ha="left", fontsize=13.5, y=0.98)
fig.text(0.02, 0.905, "Held-out hospitals (collection centres for GTEx); * random patient splits.", color=INK2, fontsize=9.5)
fig.tight_layout(rect=(0, 0, 1, 0.9)); fig.savefig("fig1_retrieval_by_cohort.png", facecolor="white"); plt.close(fig)

# Figure 2: frozen vs diagnostic (report Table 2)
rows = [("Bladder", 90, 74), ("Kidney", 78, 61), ("Head and neck", 79, 68)]
fig, ax = plt.subplots(figsize=(8.2, 3.0), dpi=200)
y = list(range(len(rows)))[::-1]
for yi, (lab, fz, dx) in zip(y, rows):
    ax.plot([dx, fz], [yi, yi], color=GRID, lw=4, solid_capstyle="round", zorder=1)
    ax.scatter([dx], [yi], s=90, color=ORANGE, ec="white", lw=2, zorder=3)
    ax.scatter([fz], [yi], s=90, color=BLUE, ec="white", lw=2, zorder=3)
    ax.text(dx - 1.5, yi, f"{dx}%", ha="right", va="center", fontsize=10.5)
    ax.text(fz + 1.5, yi, f"{fz}%  (+{fz - dx} points)", ha="left", va="center", fontsize=10.5)
ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows]); ax.set_xlim(50, 100); ax.set_ylim(-0.6, len(rows) - 0.3)
ax.set_xticks([50, 60, 70, 80, 90, 100]); ax.set_xticklabels([f"{t}%" for t in [50, 60, 70, 80, 90, 100]])
ax.xaxis.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True); style(ax)
ax.set_xlabel("Own slide in top 5 of 20 (held-out hospitals; chance 25%)")
h1 = ax.scatter([], [], s=70, color=BLUE, label="Frozen slide (cut next to the sequenced tissue)")
h2 = ax.scatter([], [], s=70, color=ORANGE, label="Diagnostic slide (separate tissue block)")
fig.legend(handles=[h1, h2], loc="upper left", bbox_to_anchor=(0.01, 0.86), ncol=2, frameon=False, fontsize=9.5, handletextpad=0.3)
fig.suptitle("Matching the slide to the sequenced tissue improves retrieval in every cancer tested", x=0.02, ha="left", fontsize=13, y=0.98)
fig.tight_layout(rect=(0, 0, 1, 0.8)); fig.savefig("fig2_frozen_vs_diagnostic.png", facecolor="white"); plt.close(fig)
