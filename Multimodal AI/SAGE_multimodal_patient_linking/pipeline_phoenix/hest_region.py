"""HEST-1k: the top rung of the region-match ladder. RNA and image come from the same tissue section, spot by spot, so the region can be
matched exactly or deliberately mismatched within one section.

Units: section halves. Each section's in-tissue spots are split at the median x coordinate into a left and a right half.
  RNA of a half   = log1p(counts per million) of the counts summed over its spots (pseudo-bulk), on genes present in >= 90% of sections
  image of a half = mean KEEP-backbone (and UNI) feature of its spot patches (encode_hest.py)
Arms (same RNA vectors, only the image half changes):
  same     RNA(left) <-> image(left), RNA(right) <-> image(right)
  swapped  RNA(left) <-> image(right), RNA(right) <-> image(left)   (same section, neighbouring region)
Recipe as everywhere else: top 2,000 genes, PCA 64 (32 if fewer training units), direct contrastive + CCA + shuffled control; folds hold out
whole patients (sections from the same patient stay together); 5 folds x 5 seeds; top-5 lift in pools of 20 and the whole test fold.
Second measure, the direct question: within each held-out section, does the model trained on other patients score the correct pairing
(left-left + right-right) above the swapped one? Accuracy, chance 0.5.

Rule, fixed before running: the region match matters within a section if (a) half-matching accuracy is above 0.5 with a one-sided binomial
p < 0.05 (sections pooled over seeds counted once, using the seed-averaged decision), and (b) the same arm beats the swapped arm by mean top-5
gain >= 0.03, positive in >= 80% of folds (direct, KEEP backbone, pool 20).

Usage: python hest_region.py <HEST csv> <st dir> <features dir> <out dir>
"""
import os
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alignment_utils as A
import crosscohort_utils as CC
import safe_io


def read_st(path):
    with h5py.File(path, "r") as f:
        bc = np.array([b.decode() if isinstance(b, bytes) else b for b in f["obs/_index"][:]])
        genes = np.array([g.decode() if isinstance(g, bytes) else g for g in f["var/_index"][:]])
        # explicit shape: trailing all-zero gene columns would otherwise be dropped from the inferred shape
        if isinstance(f["X"], h5py.Dataset):                    # dense matrix
            X = sp.csr_matrix(f["X"][:])
        else:
            enc = f["X"].attrs.get("encoding-type", "csr_matrix")
            enc = enc.decode() if isinstance(enc, bytes) else enc
            cls = sp.csc_matrix if enc == "csc_matrix" else sp.csr_matrix
            X = cls((f["X/data"][:], f["X/indices"][:], f["X/indptr"][:]), shape=(len(bc), len(genes))).tocsr()
        intis = f["obs/in_tissue"][:] if "obs/in_tissue" in f else np.ones(len(bc), int)
        xy = f["obsm/spatial"][:]
    return X, bc, genes, intis.astype(bool), xy


def section_halves(st_path, feat_path, encs=("keep_features_backbone", "uni_features")):
    X, bc, genes, intis, xy = read_st(st_path)
    with h5py.File(feat_path, "r") as h:
        fbc = np.array([b.decode() for b in h["barcode"][:]])
        F = {e: h[e][:].astype(np.float32) for e in encs}
    pos = {b: i for i, b in enumerate(fbc)}
    keep = np.array([intis[i] and b in pos for i, b in enumerate(bc)])
    if keep.sum() < 40:
        return None
    idx = np.where(keep)[0]
    x = xy[idx, 0]
    left = x <= np.median(x)
    out = {}
    for name, m in (("L", left), ("R", ~left)):
        rows = idx[m]
        counts = np.asarray(X[rows].sum(axis=0)).ravel()
        cpm = counts / max(counts.sum(), 1) * 1e6
        fi = [pos[bc[r]] for r in rows]
        out[name] = dict(rna=pd.Series(np.log1p(cpm), index=genes).groupby(level=0).mean(),
                         **{e: F[e][fi].mean(0) for e in encs}, n_spots=len(rows))
    return out


def half_accuracy(G, I, ids, groups, seeds, n_pca):
    """Train direct alignment on held-out-patient folds; for each test section compare correct vs swapped pairing."""
    sec = np.array([i.rsplit("|", 1)[0] for i in ids])
    rows = []
    for seed in seeds:
        for tr, te in A.make_splits(np.arange(len(ids)), groups, "site", 5, seed=seed):
            k = max(2, min(n_pca, len(tr) - 2))
            ra, rb = A.Reducer(k, 2000).fit(G[tr]), A.Reducer(k, None).fit(I[tr])
            ha, hb = A.train_direct(ra.transform(G[tr]), rb.transform(I[tr]), dim=64, seed=seed)
            za, zb = A.embed(ha, ra.transform(G[te])), A.embed(hb, rb.transform(I[te]))
            tid = np.array(ids)[te]
            for s in np.unique(sec[te]):
                iL, iR = np.where(tid == s + "|L")[0], np.where(tid == s + "|R")[0]
                if len(iL) and len(iR):
                    L, R = iL[0], iR[0]
                    correct = za[L] @ zb[L] + za[R] @ zb[R]
                    swapped = za[L] @ zb[R] + za[R] @ zb[L]
                    rows.append(dict(seed=seed, section=s, margin=float(correct - swapped)))
    return pd.DataFrame(rows)


def main():
    meta_csv, st_dir, feat_dir, out = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4])
    out.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(meta_csv).set_index("id")
    units, info = {}, []
    for f in sorted(feat_dir.glob("*.h5")):
        sid = f.stem
        st = st_dir / f"{sid}.h5ad"
        if not st.exists():
            continue
        h = section_halves(st, f)
        if h is None:
            continue
        m = meta.loc[sid]
        pat = f"{m['dataset_title']}|{m['patient']}" if isinstance(m["patient"], str) and m["patient"].strip() else f"section:{sid}"
        for half, d in h.items():
            units[f"{sid}|{half}"] = d
        info.append(dict(section=sid, patient_key=pat, organ=m["organ"], tech=m["st_technology"], n_spots_L=h["L"]["n_spots"], n_spots_R=h["R"]["n_spots"]))
    info = pd.DataFrame(info)
    safe_io.write_csv(info, out / "hest_sections.csv", index=False)
    print(f"{len(info)} sections, {info.patient_key.nunique()} patient groups; organs {info.organ.value_counts().to_dict()}", flush=True)
    rna = pd.DataFrame({k: v["rna"] for k, v in units.items()}).T
    present = rna.notna().mean() >= 0.9
    rna = rna.loc[:, present].fillna(0.0)
    rna = rna.loc[:, rna.std() > 0]
    print(f"genes present in >= 90% of section halves: {rna.shape[1]}", flush=True)
    ids = list(rna.index)
    pk = info.set_index("section").patient_key
    groups = np.array([pk[i.rsplit("|", 1)[0]] for i in ids])
    G = rna.to_numpy(np.float64)
    swap = {i: (i[:-1] + ("R" if i.endswith("L") else "L")) for i in ids}
    res, acc = [], []
    for enc in ("keep_features_backbone", "uni_features"):
        same = np.vstack([units[i][enc] for i in ids])
        swapped = np.vstack([units[swap[i]][enc] for i in ids])
        n_pca = 64 if len(ids) * 0.8 > 80 else 32
        for arm, I in (("same", same), ("swapped", swapped)):
            res.append(CC.run_pair_cv(G, I, center_groups=None, split_groups=groups, scheme="site", seeds=(0, 1, 2, 3, 4), n_pca=n_pca,
                                      top_a=2000, pools=(20, None), meta=dict(encoder=enc, arm=arm, n_units=len(ids))))
            print(f"  {enc} {arm}: done", flush=True)
        a = half_accuracy(G, same, ids, groups, (0, 1, 2, 3, 4), n_pca).assign(encoder=enc)
        acc.append(a)
    res = pd.concat(res, ignore_index=True)
    res["pool"] = res["pool"].where(res["pool"] == 20, "fold")
    safe_io.write_csv(res, out / "hest_region_folds.csv", index=False)
    acc = pd.concat(acc, ignore_index=True)
    safe_io.write_csv(acc, out / "hest_half_accuracy.csv", index=False)
    summ = res.groupby(["encoder", "arm", "method", "pool"])[["top5", "lift"]].mean().round(3).reset_index()
    safe_io.write_csv(summ, out / "hest_region_summary.csv", index=False)
    print(summ.to_string(index=False))
    from scipy.stats import binomtest
    for enc, a in acc.groupby("encoder"):
        per = a.groupby("section").margin.mean()
        k, n = int((per > 0).sum()), len(per)
        p = binomtest(k, n, 0.5, alternative="greater").pvalue
        print(f"{enc}: half-matching accuracy {k}/{n} = {k / n:.2f} (one-sided binomial p = {p:.3g})")
    ver = CC.verdict(CC.paired_gain(res[res.encoder == "keep_features_backbone"], "arm", "same", "swapped"))
    print(ver.to_string(index=False))


if __name__ == "__main__":
    main()
