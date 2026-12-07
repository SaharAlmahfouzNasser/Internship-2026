"""Replication on PTRC-HGSOC (high-grade serous ovarian cancer): proteome <-> H&E slide, the first cohort where the molecular side is
protein rather than RNA. Same recipe as htmcp_replication.py / cptac_replication.py so the cohorts can be read side by side.

Proteome: PDC000360 (global proteome, TMT log2 ratios, genes x aliquots). Column names are "<aliquot uuid>:<sample id>"; the sample id
matches the slide sheet's "Sample ID". Pooled columns ("a;b") always pool two samples of the same patient; replicate columns are averaged;
bridge / reference channels are dropped. Values are already log ratios, so no log transform. Genes measured in >= 90% of patients are
kept and the remaining gaps filled with the gene mean.
Slides: two FFPE H&E slides per sample (TCIA PTRC-HGSOC), encoded on ICE with TRIDENT 20x/256px + UNI + KEEP like every other cohort.
Unit: patient (proteome = mean of the patient's columns, slide = mean of the patient's slide vectors).
Settings: random 5-fold splits, uncentered and centered by contributing site (FHCRC / Mayo / UAB); plus whole sites held out (3 folds).
Top 2,000 proteins, PCA 64 (and 32), direct + CCA + shuffled control, 5 seeds; lift in pools of 20 and the whole test fold.
No survival test: the slide sheet has treatment response but no follow-up times.

Usage: python ptrc_replication.py <PDC000360.json> <ptrc_slides.csv> <features dir> <out dir>
"""
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import crosscohort_utils as CC
import safe_io


def load_proteome(path, sheet):
    m = json.load(open(path))["data"]["quantDataMatrix"]
    genes = [r[0] for r in m[1:]]
    X = pd.DataFrame([r[1:] for r in m[1:]], index=genes).apply(pd.to_numeric, errors="coerce")
    sample_to_patient = sheet.groupby("Sample ID")["Patient ID"].first()
    pats = []
    for c in m[0][1:]:
        ps = {sample_to_patient.get(s) for s in c.split(":", 1)[1].split(";")} - {None}
        pats.append(ps.pop() if len(ps) == 1 else None)      # bridges map to no patient; pools are always one patient
    X.columns = pats
    X = X.loc[:, [p is not None for p in pats]].T.groupby(level=0).mean()
    X.index = X.index.astype(str)
    X = X.loc[:, ~X.columns.duplicated()]
    X = X.loc[:, X.notna().mean() >= 0.9]
    X = X.fillna(X.mean())
    return X.loc[:, X.std() > 0]


def load_slides(feat, sheet, v):
    E = np.load(feat / f"slide_embeddings_{v}.npy")
    order = pd.read_csv(feat / f"slide_order_{v.replace('_backbone', '')}.csv")["slide_id"].astype(str).tolist()
    pat = sheet.set_index("File Name")["Patient ID"].astype(str)
    return pd.DataFrame(E, index=[pat[s] for s in order]).groupby(level=0).mean()


def main():
    prot_json, sheet_csv, feat, out = sys.argv[1], sys.argv[2], Path(sys.argv[3]), Path(sys.argv[4])
    out.mkdir(parents=True, exist_ok=True)
    sheet = pd.read_csv(sheet_csv, dtype=str)
    P = load_proteome(prot_json, sheet)
    print(f"proteome: {P.shape[0]} patients x {P.shape[1]} proteins", flush=True)
    site = sheet.groupby("Patient ID")["Sample Source"].agg(lambda s: s.mode()[0])
    parts = []
    for v in ("keep_backbone", "uni"):
        S = load_slides(feat, sheet, v)
        ids = sorted(set(P.index) & set(S.index))
        g = site.loc[ids].to_numpy()
        print(f"slide_{v}: {S.shape}; {len(ids)} patients with both; sites {pd.Series(g).value_counts().to_dict()}", flush=True)
        xa, xb = P.loc[ids].to_numpy(np.float64), S.loc[ids].to_numpy(np.float64)
        for centering, scheme, n_splits in (("none", "random", 5), ("site", "random", 5), ("site", "site", 3)):
            for n_pca in (64, 32):
                parts.append(CC.run_pair_cv(xa, xb, center_groups=g if centering == "site" else None,
                                            split_groups=g if scheme == "site" else None, scheme=scheme, n_splits=n_splits,
                                            seeds=(0, 1, 2, 3, 4), n_pca=n_pca, top_a=2000, pools=(20, None),
                                            meta=dict(cohort="PTRC-HGSOC", pair=f"protein|slide_{v}", centering=centering,
                                                      n_pca=n_pca, n_patients=len(ids))))
                safe_io.write_csv(pd.concat(parts, ignore_index=True), out / "replication_folds.csv", index=False)
                print(f"  {v} centering={centering} split={scheme} PCA {n_pca}: done", flush=True)
    res = pd.concat(parts, ignore_index=True)
    res["pool"] = res["pool"].where(res["pool"] == 20, "fold")
    summ = (res.groupby(["pair", "centering", "scheme", "n_pca", "method", "pool"])
            .agg(n_patients=("n_patients", "first"), n_test=("n_test", "mean"), top5=("top5", "mean"), lift=("lift", "mean"))
            .round(3).reset_index())
    safe_io.write_csv(summ, out / "replication_summary.csv", index=False)
    print(summ[(summ.n_pca == 64) & (summ.method != "cca")].to_string(index=False))


if __name__ == "__main__":
    main()
