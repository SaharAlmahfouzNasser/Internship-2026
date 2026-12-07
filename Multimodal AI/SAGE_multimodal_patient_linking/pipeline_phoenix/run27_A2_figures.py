"""Run 27 A2: figures of the released TCGA-BLCA patient graph (plan: run27_patient_graph_eval_plan.md, Final version, A2).

Layout computed once (networkx spring_layout, weight = cosine, seed 0, 500 iterations), saved to layout.csv and reused by every
panel and the interactive page. Numbers in panel titles are held-out neighbour AUCs (run 20, held-out hospitals), not in-sample.
Change after review (Dec 1): the force-directed layout hid structure that the space shows (FGFR3), so the main figure places
patients by UMAP (installed with the user's OK) and draws the graph's edges on top; force-directed drawings move to the appendix.
usage: python run27_A2_figures.py <run20 release dir> <run20 feature_aucs.csv> <out dir>
"""
import json, sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import networkx as nx
import numpy as np
import pandas as pd

rel, fa_path, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
out.mkdir(parents=True, exist_ok=True)
V = "pg_blca_v1_20261127"
nodes = pd.read_csv(rel / f"{V}_nodes.csv").set_index("patient")
E = pd.read_csv(rel / f"{V}_edges.csv")
emb = np.load(rel / f"{V}_embeddings.npy"); pid = pd.read_csv(rel / f"{V}_embedding_ids.csv").patient.tolist()
PF = pd.read_csv(rel / f"{V}_patient_features.csv").pivot(index="patient", columns="feature", values="value")
FA = pd.read_csv(fa_path).set_index("feature")

SURF, INK, INK2 = "#fcfcfb", "#0b0b0b", "#52514e"
POS, NEG, EDGE = "#2a78d6", "#d8d7d2", "#b9b8b2"
CAT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6"]   # validated (dataviz), legend labels required
OTHER = "#9d9c96"
MODC = {5: "#104281", 4: "#5598e7", 3: "#b7d3f6", 2: "#b7d3f6"}                         # one-hue ordinal ramp

# ---- layout (once)
G = nx.Graph(); G.add_nodes_from(pid)
for r in E.itertuples():
    G.add_edge(r.source, r.target, weight=float(r.cosine))
lay = {}
for seed in (0, 1):
    p = nx.spring_layout(G, weight="weight", seed=seed, iterations=500)
    lay[seed] = pd.DataFrame({k: v for k, v in p.items()}).T.rename(columns={0: "x", 1: "y"}).loc[pid]
lay[0].reset_index(names="patient").to_csv(out / "layout.csv", index=False)
lay[1].reset_index(names="patient").to_csv(out / "layout_seed1.csv", index=False)


def draw_edges(ax, L):
    for r in E.itertuples():
        a, b = L.loc[r.source], L.loc[r.target]
        ax.plot([a.x, b.x], [a.y, b.y], color=EDGE, lw=0.35 if not r.forced else 0.9, alpha=0.16 if not r.forced else 0.9,
                ls="--" if r.forced else "-", zorder=1)


def no_rna(p):
    return not bool(nodes.loc[p, "has_gene"])


def binary_panel(ax, L, s, title):
    draw_edges(ax, L)
    for val, col, z in ((0.0, NEG, 2), (1.0, POS, 3)):
        ps = [p for p in pid if s.get(p) == val]
        ax.scatter(L.loc[ps].x, L.loc[ps].y, s=9, c=col, edgecolors=SURF, linewidths=0.4, zorder=z)
    nan = [p for p in pid if pd.isna(s.get(p))]
    ax.scatter(L.loc[nan].x, L.loc[nan].y, s=9, facecolors="none", edgecolors="#8a8984", linewidths=0.6, zorder=2)
    nr = [p for p in pid if no_rna(p)]
    ax.scatter(L.loc[nr].x, L.loc[nr].y, s=40, facecolors="none", edgecolors=INK, linewidths=0.8, zorder=4)
    ax.set_title(title, fontsize=9, color=INK, loc="left")


def finish(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_facecolor(SURF)


def auc_label(feat):
    a, sh = FA.loc[feat, "aligned|site"], FA.loc[feat, "shuffled|site"]
    return f"held-out neighbour AUC {a:.2f} (shuffled space {sh:.2f})"


TRAITS = [("clin: stage III-IV", "Stage III–IV (blue) vs I–II"), ("clin: papillary", "Papillary (blue) vs non-papillary"),
          ("mut: FGFR3", "FGFR3 mutation"), ("mut: TP53", "TP53 mutation")]


def main_figure(L, fname, subtitle, note):
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 9.2), facecolor=SURF)
    for ax, (feat, name) in zip(axes.flat[:4], TRAITS):
        binary_panel(ax, L, PF[feat].to_dict(), f"{name}\n{auc_label(feat)}")
        finish(ax)
    ax = axes.flat[4]; draw_edges(ax, L)
    hosp = nodes.loc[pid, "hospital"]; top = hosp.value_counts().index[:7].tolist()
    for p in pid:
        pass
    o = [p for p in pid if hosp[p] not in top]
    ax.scatter(L.loc[o].x, L.loc[o].y, s=9, c=OTHER, edgecolors=SURF, linewidths=0.4, zorder=2)
    for h, col in zip(top, CAT):
        ps = [p for p in pid if hosp[p] == h]
        ax.scatter(L.loc[ps].x, L.loc[ps].y, s=11, c=col, edgecolors=SURF, linewidths=0.4, zorder=3)
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=c, label=f"hospital {h} (n={int((hosp == h).sum())})") for h, c in zip(top, CAT)] +
              [Line2D([], [], marker="o", ls="", color=OTHER, label=f"other {hosp.nunique() - 7} hospitals")], fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(0, 0.0), ncol=2)
    ax.set_title("Hospital (leakage check: should look mixed)\nheld-out same-hospital neighbour ratio 1.05 × chance", fontsize=9, color=INK, loc="left"); finish(ax)
    ax = axes.flat[5]; draw_edges(ax, L)
    mc = nodes.loc[pid, "n_modalities"]
    for k in (5, 4, 3, 2):
        ps = [p for p in pid if mc[p] == k]
        if ps:
            ax.scatter(L.loc[ps].x, L.loc[ps].y, s=11 if k < 5 else 9, c=MODC[k], edgecolors=SURF, linewidths=0.4, zorder=6 - k + 2)
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=MODC[k], label=f"{k if k > 3 else '2–3'} modalities (n={int((mc == k).sum() if k > 3 else (mc <= 3).sum())})") for k in (5, 4, 3)],
              fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(0, 0.0))
    ax.set_title("Number of modalities\n(only 6 patients have 3 or fewer)", fontsize=9, color=INK, loc="left"); finish(ax)
    handles = [Line2D([], [], marker="o", ls="", color=POS, label="has the trait"), Line2D([], [], marker="o", ls="", color=NEG, label="does not"),
               Line2D([], [], marker="o", ls="", markerfacecolor="none", markeredgecolor="#8a8984", label="not profiled / not recorded"),
               Line2D([], [], marker="o", ls="", markerfacecolor="none", markeredgecolor=INK, markersize=8, label="no RNA (4 patients)"),
               Line2D([], [], color=EDGE, lw=1, label="edge"), Line2D([], [], color=EDGE, lw=1, ls="--", label="forced edge (2)")]
    fig.legend(handles=handles, loc="lower center", ncol=6, fontsize=8, frameon=False)
    fig.suptitle(f"TCGA-BLCA patient graph (411 patients, 2,057 edges) — {subtitle}", x=0.01, y=0.995, ha="left", fontsize=12, color=INK)
    import textwrap
    fig.text(0.01, 0.962, "\n".join(textwrap.wrap(note, 190)), fontsize=8, color=INK2, va="top")
    fig.tight_layout(rect=(0, 0.07, 1, 0.92), h_pad=4)
    for ext in ("png", "svg"):
        fig.savefig(out / f"{fname}.{ext}", dpi=300, facecolor=SURF)
    plt.close(fig)


import umap
U = pd.DataFrame(umap.UMAP(n_neighbors=10, min_dist=0.3, metric="cosine", random_state=0).fit_transform(emb), index=pid, columns=["x", "y"])
U.reset_index(names="patient").to_csv(out / "umap_space.csv", index=False)
POSNOTE = ("Positions: UMAP of the 64-number patient vectors (n_neighbors 10, cosine, seed 0); lines: the graph's edges. "
           "Long lines mark edges the 2-D drawing could not place close together. Panel numbers come from held-out patients (run 20), not from this drawing.")
main_figure(U, "A2_graph_traits", "patients placed by UMAP, graph edges drawn on top", POSNOTE)
GNOTE = "Positions: force-directed drawing of the graph's own edges (appendix). Distances are approximate; panel numbers come from held-out patients (run 20)."
main_figure(lay[0], "A2_graph_traits_forcelayout", "force-directed drawing of the edges (appendix)", GNOTE)
main_figure(lay[1], "A2_graph_traits_forcelayout_seed1", "force-directed drawing, second seed (appendix)", GNOTE)

# ---- data for the interactive page
traits = {}
for p in pid:
    d = {k: (None if pd.isna(nodes.loc[p, k]) else (nodes.loc[p, k].item() if hasattr(nodes.loc[p, k], "item") else nodes.loc[p, k]))
         for k in ("hospital", "n_modalities", "degree", "age", "sex", "stage", "grade", "histological_subtype", "pT", "pN")}
    d["mut"] = [f.split(": ")[1] for f in PF.columns if f.startswith("mut") and PF.loc[p, f] == 1]
    d["cna"] = [f.split(": ")[1] for f in PF.columns if f.startswith("cna") and PF.loc[p, f] == 1]
    d["profiled"] = bool(PF.loc[p, [f for f in PF.columns if f.startswith("mut")]].notna().any())
    d["no_rna"] = no_rna(p)
    d["x"], d["y"] = float(U.loc[p, "x"]), float(U.loc[p, "y"])
    d["gx"], d["gy"] = float(lay[0].loc[p, "x"]), float(lay[0].loc[p, "y"])
    traits[p] = d
json.dump(dict(nodes=traits, edges=[[r.source, r.target, round(float(r.cosine), 3), bool(r.forced)] for r in E.itertuples()]),
          open(out / "graph_for_page.json", "w"), default=str)
print("A2 figures written to", out)
