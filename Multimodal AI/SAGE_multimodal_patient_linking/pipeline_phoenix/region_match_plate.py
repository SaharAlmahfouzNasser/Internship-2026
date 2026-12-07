"""Control for the TCGA region-match result: is the frozen-slide gain a shared processing batch rather than tissue match?

The frozen top slide and the RNA come from the same piece and were handled together at the biospecimen core, so RNA plate (the
sequencing batch in the aliquot barcode, e.g. ...-11R-A277-07 -> A277) could link them for non-biological reasons. Same patients,
features and recipe as region_match_tcga.py (KEEP backbone, top 2,000 genes, PCA 64, direct + CCA + shuffled, 5 folds x 5 seeds,
pools of 20 and 76), with three centerings: hospital (as before), RNA plate, hospital then plate; and three split schemes: random,
whole hospitals held out, whole RNA plates held out.

Rule, fixed before running: the region-match gain is not a plate artefact if frozen still beats DX by mean top-5 >= 0.03, positive
in >= 80% of folds (direct, pool 20) with plate centering AND with whole plates held out.

Usage: python region_match_plate.py <frozen features dir> <rna plate csv> <out dir>
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import crosscohort_utils as CC
import region_match_tcga as RM
import safe_io
import tcga_preproc_check as TP
import tuning_utils as TU


def main():
    frozen_dir, plate_csv, out = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    gene = TP.load_gene(True)
    plate = pd.read_csv(plate_csv, index_col=0)["rna_plate"]
    dx = TP.load_slide("keep_backbone")
    fz, _, _ = RM.frozen_table(frozen_dir, "keep_backbone")
    ids = sorted(set(gene.index) & set(dx.index) & set(fz.index) & set(plate.index))
    hosp = np.array([p[5:7] for p in ids])
    pl = plate.loc[ids].to_numpy()
    from sklearn.metrics import normalized_mutual_info_score
    print(f"{len(ids)} patients, {len(set(hosp))} hospitals, {len(set(pl))} RNA plates; NMI(hospital, plate) = "
          f"{normalized_mutual_info_score(hosp, pl):.2f}", flush=True)
    G = gene.loc[ids].to_numpy(np.float64)
    rows = []
    for cname in ("hospital", "plate", "hospital+plate"):
        def center(X):
            if cname == "hospital":
                return TU.site_center(X, hosp)
            if cname == "plate":
                return TU.site_center(X, pl)
            return TU.site_center(TU.site_center(X, hosp), pl)
        Gc = center(G)
        for arm, df in (("slide_DX", dx), ("slide_frozen", fz)):
            Sc = center(df.loc[ids].to_numpy(np.float64))
            for scheme, groups in (("random", None), ("hospital_out", hosp), ("plate_out", pl)):
                rows.append(CC.run_pair_cv(Gc, Sc, center_groups=None, split_groups=groups,
                                           scheme="random" if groups is None else "site", seeds=(0, 1, 2, 3, 4), n_pca=64, top_a=2000,
                                           pools=(20, 76), meta=dict(centering=cname, arm=arm, split=scheme, n_patients=len(ids))))
                safe_io.write_csv(pd.concat(rows, ignore_index=True), out / "plate_control_folds.csv", index=False)
                print(f"  centering {cname}, {arm}, {scheme}: done", flush=True)
    res = pd.concat(rows, ignore_index=True)
    summ = res.groupby(["centering", "split", "arm", "method", "pool"])[["top5", "lift"]].mean().round(3).reset_index()
    safe_io.write_csv(summ, out / "plate_control_summary.csv", index=False)
    ver = []
    for (c, s), r in res.groupby(["centering", "split"]):
        ver.append(CC.verdict(CC.paired_gain(r, "arm", "slide_frozen", "slide_DX")).assign(centering=c, split=s))
    ver = pd.concat(ver, ignore_index=True)
    safe_io.write_csv(ver, out / "plate_control_verdict.csv", index=False)
    print(summ[summ.method == "direct"].to_string(index=False))
    print(ver[ver.method == "direct"].to_string(index=False))
    key = ver[(ver.method == "direct") & (ver.pool == 20) & (((ver.centering == "plate") & (ver.split == "random"))
                                                             | ((ver.centering == "hospital") & (ver.split == "plate_out")))]
    print("FROZEN GAIN SURVIVES PLATE CONTROLS:", bool(len(key) == 2 and key.passes.all()))


if __name__ == "__main__":
    main()
