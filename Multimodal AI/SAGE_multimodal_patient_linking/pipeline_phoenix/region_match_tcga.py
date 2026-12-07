"""Region-match test in TCGA-BLCA: does gene <-> slide alignment improve when the slide is a frozen section cut from the same tissue piece
whose middle was sequenced (top/bottom slides, TS/BS), instead of a diagnostic FFPE slide from a different block (DX)?

Same patients and same RNA in both arms; only the slide changes. Frozen slides: tumour only (sample type 01; 37 normal-tissue (11) and
1 metastasis (06) slides excluded); a patient's slides of one type are averaged. Slides were segmented and encoded on ICE with the same
TRIDENT settings, tile size, cap, encoder code and weights as the DX slides. Gene <-> methylation on the same patients is reported as
the reference pair (same tissue piece as the RNA; its lift should not depend on which slide is used).
Recipe: hospital centering, top 2,000 genes, PCA 64 (32 as sensitivity), direct + CCA + shuffled control, random splits and whole
hospitals held out, 5 folds x 5 seeds, top-5 lift in pools of 20 and 76. Encoders: KEEP backbone (main) and UNI.

Rule, fixed before running: the region match helps if gene <-> frozen beats gene <-> DX by a mean top-5 gain >= 0.03, positive in >= 80%
of folds (direct, KEEP backbone, PCA 64, pool 20), in both split schemes. A drop is not read as "region does not matter" without
checking frozen-slide quality (freezing artifacts), since the encoders were trained mostly on FFPE.

Usage: python region_match_tcga.py <frozen features dir> <out dir>
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import crosscohort_utils as CC
import omics_loaders as OL
import safe_io
import tcga_preproc_check as TP


def frozen_table(feat_dir, variant):
    E = np.load(Path(feat_dir) / f"slide_embeddings_{variant}.npy")
    order = pd.read_csv(Path(feat_dir) / f"slide_order_{variant.replace('_backbone', '')}.csv")["slide_id"].tolist()
    assert len(order) == len(E)
    keep = [i for i, s in enumerate(order) if s[13:15] == "01"]          # primary tumour only
    df = pd.DataFrame(E[keep], index=[order[i][:12] for i in keep])
    return df.groupby(level=0).mean(), len(keep), len(order) - len(keep)


def main():
    frozen_dir, out = sys.argv[1], Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    gene = TP.load_gene(True)
    meth = OL.load_methylation(TP.CBIO_DIR)
    rows = []
    for enc in ("keep_backbone", "uni"):
        dx = TP.load_slide(enc)
        fz, n_tum, n_drop = frozen_table(frozen_dir, enc)
        ids = sorted(set(gene.index) & set(dx.index) & set(fz.index) & set(meth.index))
        sites = np.array([p[5:7] for p in ids])
        print(f"{enc}: frozen tumour slides {n_tum} (excluded {n_drop} normal/metastasis); patients with gene, DX, frozen and "
              f"methylation: {len(ids)} from {len(set(sites))} hospitals", flush=True)
        arms = {"slide_DX": dx, "slide_frozen": fz, "meth": meth} if enc == "keep_backbone" else {"slide_DX": dx, "slide_frozen": fz}
        for arm, other in arms.items():
            for scheme in ("random", "site"):
                for n_pca in (64, 32):
                    rows.append(CC.run_pair_cv(gene.loc[ids].to_numpy(), other.loc[ids].to_numpy(), center_groups=sites, split_groups=sites,
                                               scheme=scheme, seeds=(0, 1, 2, 3, 4), n_pca=n_pca, top_a=2000, pools=(20, 76),
                                               meta=dict(encoder=enc, arm=arm, n_pca=n_pca, n_patients=len(ids))))
                    safe_io.write_csv(pd.concat(rows, ignore_index=True), out / "region_match_folds.csv", index=False)
                print(f"  {enc} gene|{arm} {scheme}: done", flush=True)
    res = pd.concat(rows, ignore_index=True)
    summ = res.groupby(["encoder", "arm", "scheme", "n_pca", "method", "pool"])[["top5", "lift"]].mean().round(3).reset_index()
    safe_io.write_csv(summ, out / "region_match_summary.csv", index=False)
    ver = []
    for enc in res.encoder.unique():
        for p in (64, 32):
            r = res[(res.encoder == enc) & (res.n_pca == p)]
            ver.append(CC.verdict(CC.paired_gain(r, "arm", "slide_frozen", "slide_DX")).assign(encoder=enc, n_pca=p))
    ver = pd.concat(ver, ignore_index=True)
    safe_io.write_csv(ver, out / "region_match_verdict.csv", index=False)
    print(summ[(summ.n_pca == 64) & (summ.method != "cca")].to_string(index=False))
    print(ver[(ver.method == "direct")].to_string(index=False))
    main_rows = ver[(ver.encoder == "keep_backbone") & (ver.n_pca == 64) & (ver.method == "direct") & (ver.pool == 20)]
    print("REGION MATCH HELPS (frozen beats DX, KEEP backbone, direct, PCA 64, pool 20, both schemes):",
          bool(len(main_rows) == 2 and main_rows.passes.all()))


if __name__ == "__main__":
    main()
