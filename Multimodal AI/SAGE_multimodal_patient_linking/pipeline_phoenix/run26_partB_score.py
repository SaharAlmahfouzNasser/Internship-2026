"""Run 26 Part B, step 3 (descriptive; rules: run26_chimera_gx_plan.md Final version, Part B).

(a) Contiguous-random control for the like-for-like rerun: from chimera_mask_align.py's fold table, the paired gain of `mask` over
    `random_contig` (run separately here because the earlier script compares mask with whole/tissue/outside/random only).
(b) Win rate in the Part A space (TCGA-trained KEEP heads, settings as Part A's lock): for each patient and each of 10 tile-count-matched
    draws, z(arm) = (sim(own RNA, own arm vector) - mean over other patients) / sd, other patients' vectors of the SAME arm and draw.
    Averaged over draws and 5 seeds first. Win rate = share of patients with z(inside) > z(outside) (ties 0.5), and inside vs
    random_contig; patient bootstrap (2,000). NOT evidence for a region-level score: without a tumour annotation, inside > outside can
    come from tumour vs non-tumour tissue alone.
Usage: python run26_partB_score.py --pool <pool dir> --alignA <align out (keep)> --out <dir> --pc_genes <file>
"""
import argparse, json, os, sys
from pathlib import Path
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
for k in ("pool", "out", "pc_genes"):
    ap.add_argument(f"--{k}", required=True)
ap.add_argument("--align_keep", required=True); ap.add_argument("--code", default=str(Path.home() / "multimodal_ai_sage"))
a = ap.parse_args()
sys.path.insert(0, a.code)
import alignment_utils as A, chimera_utils as CU, crosscohort_utils as CC, tcga_preproc_check as TP, safe_io
OUT = Path(a.out); OUT.mkdir(parents=True, exist_ok=True)
res = {}

# (a) contiguous-random gain in the like-for-like CV
folds = pd.read_csv(Path(a.align_keep) / "mask_align_folds.csv")
g = CC.paired_gain(folds[folds.n_pca == 64], "arm", "mask", "random_contig") if "random_contig" in set(folds.arm) else None
if g is not None:
    v = CC.verdict(g)
    res["like_for_like_mask_vs_random_contig"] = v[(v.method == "direct") & (v.pool == 20)].to_dict("records")

# (b) win rate in the Part A space
CP = Path(a.code) / "chimera_prepared"
rna_c = pd.read_csv(CP / "chimera_rna.csv", index_col=0)
gene_t, slide_t = TP.load_gene(True), TP.load_slide("keep_backbone")
ids_t = sorted(set(gene_t.index) & set(slide_t.index)); sites_t = np.array([p[5:7] for p in ids_t])
pc = set(open(a.pc_genes).read().split())
shared = [x for x in gene_t.columns if x in set(rna_c.columns) and x in pc]
vv = gene_t.loc[ids_t, shared].var(axis=0).to_numpy(); genes = [shared[i] for i in sorted(np.argsort(-vv)[:2000])]
pp = Path(a.pool) / "per_patient"
draws = {}
for f in sorted(pp.glob("*.npz")):
    z = np.load(f)
    if "keep_draw_inside" in z:
        draws[f.stem] = {arm: z[f"keep_draw_{arm}"] for arm in ("inside", "outside", "random_contig")}
ids_c = sorted(set(draws) & set(rna_c.index)); n = len(ids_c); grp = np.array([i[:2] for i in ids_c])
Gt = gene_t.loc[ids_t, genes].to_numpy(float); St = slide_t.loc[ids_t].to_numpy(float); Gc = rna_c.loc[ids_c, genes].to_numpy(float)
Z = {arm: np.zeros(n) for arm in ("inside", "outside", "random_contig")}
for s in range(5):
    for d in range(10):
        for arm in Z:
            Sc = np.stack([draws[i][arm][d] for i in ids_c])
            sg, ss, tg, ts = CU.harmonize(Gt, St, sites_t, Gc, Sc, target_centering="cohort", tgt_groups=grp)
            rg, rs = A.Reducer(64, None).fit(sg), A.Reducer(64, None).fit(ss)
            if d == 0 and arm == "inside":
                hg, hs = A.train_direct(rg.transform(sg), rs.transform(ss), dim=64, seed=s)   # one training per seed, shared by arms/draws
            S = A.embed(hg, rg.transform(tg)) @ A.embed(hs, rs.transform(ts)).T
            off = ~np.eye(n, dtype=bool); o = S[off].reshape(n, n - 1)
            Z[arm] += (np.diag(S) - o.mean(1)) / o.std(1) / 50
P = pd.DataFrame(Z, index=ids_c); P.index.name = "patient"; safe_io.write_csv(P, OUT / "partB_z_per_patient.csv")
B = np.random.default_rng(7).integers(0, n, (2000, n))


def win(x, y):
    w = (x > y).astype(float) + 0.5 * (x == y)
    m = w[B].mean(1); return [float(w.mean()), float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))]


res["partA_space_win_rate"] = dict(n=n, inside_vs_outside=win(P.inside.to_numpy(), P.outside.to_numpy()),
                                   inside_vs_random_contig=win(P.inside.to_numpy(), P.random_contig.to_numpy()),
                                   mean_z=P.mean().round(3).to_dict(),
                                   caveat="descriptive; no tumour annotation, so inside>outside may reflect tumour vs non-tumour tissue")
safe_io.dump_json(res, OUT / "partB_summary.json", indent=1, default=str)
print(json.dumps(res, indent=1, default=str))
