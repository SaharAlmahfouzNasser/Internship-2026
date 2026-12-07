"""Run 25: TCGA-HNSC frozen vs diagnostic slides (HD1). Rules: hnsc_dx_test_plan.md (Final version + addendum, fixed before analysis).

Same analysis as run 15 (KD1) on the first 250 queue patients (drops not replaced). HD1 per scheme: mean frozen-minus-diagnostic top-5
gain >= 0.03 at pool 20 AND share of folds with gain > 0 >= 0.80; KEEP backbone, direct, hospital centering (all analysed patients,
as KIRC), PCA 64; must pass for random AND held-out hospitals. Intervals: patient bootstrap (random), hospital-cluster bootstrap (held-out).
Reported: shuffled null, UNI, CCA, whole-fold pool, tile-count matched, drops by hospital/arm, fold sizes, seed-averaged fold gains,
descriptive gain (95% CI) in HPV-negative patients and in oral-cavity patients (underpowered below 100 / 80 evaluable patients).
If more than 25 patients are dropped, HD1 is reported as compromised.
Usage: python run25_hnsc_dx.py <out dir> [--smoke]
"""
import json, os, sys
from pathlib import Path
import h5py, numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alignment_utils as A
import run13_patient_ci as R13
import run15_kirc_dx as R15
import safe_io

H = Path(os.environ.get("SAGE_HNSC", os.path.expanduser("~/scratch/TCGA-HNSC")))
FEAT = H / "dx" / "features_none"
ORAL = {"Oral Tongue", "Floor of mouth", "Oral Cavity", "Buccal Mucosa", "Alveolar Ridge", "Hard Palate", "Lip"}


def stype(stem):
    sec = stem.split(".")[0].split("-")[-1]
    return "diagnostic" if sec.startswith("DX") else "frozen" if sec[:2] in ("TS", "BS") else None


def pooled(enc, ds, kind):
    rows = {}
    for p in sorted((FEAT / "features" / enc).glob("*.h5")):
        if stype(p.stem) == kind:
            with h5py.File(p, "r") as f:
                rows[p.stem[:12]] = f[ds][:].mean(0)
    return pd.DataFrame(rows).T


def gene_matrix():
    m = json.load(open(H / "dx" / "manifests" / "batch00_omics.json"))
    pid = {h["file_name"]: h["cases"][0]["submitter_id"] for h in m if h["data_type"] == "Gene Expression Quantification"}
    cols = {}
    for f in sorted((H / "raw" / "omics" / "Gene_Expression_Quantification").glob("*.tsv")):
        d = pd.read_csv(f, sep="\t", comment="#")
        d = d[(d.gene_type == "protein_coding") & ~d.gene_id.str.startswith("N_")]
        cols[pid[f.name]] = np.log2(d.groupby("gene_name")["tpm_unstranded"].mean() + 1)
    return pd.DataFrame(cols).T


def clinical():
    c = pd.read_csv(H / "raw/omics/Clinical_Supplement/nationwidechildrens.org_clinical_patient_hnsc.txt", sep="\t", skiprows=[1, 2])
    c = c.set_index("bcr_patient_barcode")
    p16, ish = c["hpv_status_p16"], c["hpv_status_ish"]
    pos = (p16 == "Positive") | (ish == "Positive")
    neg = ((p16 == "Negative") | (ish == "Negative")) & ~pos
    hpv = pd.Series(np.where(pos, "positive", np.where(neg, "negative", "missing")), index=c.index)
    oral = c["anatomic_organ_subdivision"].isin(ORAL)
    aux = pd.read_csv(H / "raw/omics/Biospecimen_Supplement/nationwidechildrens.org_auxiliary_hnsc.txt", sep="\t", skiprows=[1])
    aux = aux.set_index("bcr_patient_barcode")["hpv_status"]
    return pd.DataFrame(dict(hpv=hpv, oral=oral, site_name=c["anatomic_organ_subdivision"], hpv_aux=aux.reindex(c.index)))


def sub_gain(P, ids_sub, scheme, sites_map, min_n):
    d = P[(P.scheme == scheme) & P.patient.isin(ids_sub)]
    pt = d.groupby(["arm", "patient"]).hit5.mean().unstack("arm")
    if "frozen" not in pt or "diagnostic" not in pt:
        return None
    g = (pt["frozen"] - pt["diagnostic"]).dropna()
    groups = None if scheme == "random" else g.index.map(sites_map).to_numpy()
    b = R13.boot(g.to_numpy(), groups=groups)
    return dict(n=int(len(g)), gain=float(g.mean()), ci=[float(x) for x in np.atleast_1d(b)[-2:]] if np.ndim(b) else b,
                underpowered=bool(len(g) < min_n))


def main():
    out, smoke = Path(sys.argv[1]), "--smoke" in sys.argv
    out.mkdir(parents=True, exist_ok=True)
    seeds = (0,) if smoke else range(5)
    q = pd.read_csv(H / "dx" / "manifests" / "hnsc_queue.csv")
    planned = q.head(250).patient.tolist()
    gene = gene_matrix()
    fz, dx = pooled("keep", "features_backbone", "frozen"), pooled("keep", "features_backbone", "diagnostic")
    ids = [p for p in planned if p in gene.index and p in fz.index and p in dx.index]
    dropped = sorted(set(planned) - set(ids))
    drop_df = pd.DataFrame(dict(patient=dropped, site=[p[5:7] for p in dropped],
                                no_frozen=[p not in fz.index for p in dropped], no_dx=[p not in dx.index for p in dropped],
                                no_rna=[p not in gene.index for p in dropped]))
    safe_io.write_csv(drop_df, out / "dropped_patients.csv", index=False)
    compromised = len(dropped) > 25
    print(f"HD1: {len(ids)} of {len(planned)} planned; dropped {len(dropped)} (compromised: {compromised})", flush=True)
    sites = np.array([p[5:7] for p in ids])
    folds = [sorted(len(te) for _, te in A.make_splits(np.arange(len(ids)), sites, "site", 5, seed=s)) for s in seeds]
    held_out_ok = all(min(f) >= 30 for f in folds)
    hosp = pd.Series(sites).value_counts().to_dict()
    xa = gene.loc[ids].to_numpy(np.float64)
    xf, xd = fz.loc[ids].to_numpy(np.float64), dx.loc[ids].to_numpy(np.float64)
    T = pd.concat([R15.fold_rule(ids, sites, xa, xf, xd, seeds, m) for m in ("direct", "cca")], ignore_index=True)
    fu, du = pooled("uni", "features", "frozen").loc[ids].to_numpy(np.float64), pooled("uni", "features", "diagnostic").loc[ids].to_numpy(np.float64)
    T = pd.concat([T, R15.fold_rule(ids, sites, xa, fu, du, seeds).assign(method="direct_uni")], ignore_index=True)
    safe_io.write_csv(T, out / "folds.csv", index=False)
    V = R15.verdict(T); safe_io.write_csv(V, out / "HD1_verdict.csv", index=False)
    g = T[T.pool == "20"].pivot_table(index=["scheme", "seed", "fold", "method"], columns="arm", values="top5")
    seedavg = (g.frozen - g.diagnostic).groupby(["scheme", "method", "fold"]).mean().round(4).reset_index(name="gain")
    safe_io.write_csv(seedavg, out / "seed_averaged_fold_gains.csv", index=False)
    hd1 = V[V.method == "direct"].set_index("scheme").passes
    passed = bool(hd1.get("random", False) and hd1.get("site", False))
    print(T.groupby(["method", "scheme", "pool", "arm"]).lift.mean().unstack("arm").round(2).to_string())
    print(V.round(3).to_string(index=False))
    P = R13.run_pairs("hd1", ids, sites, xa, {"frozen": (xf, False), "diagnostic": (xd, False), "frozen_shuffled": (xf, True)},
                      ("random", "site"), seeds, 5, out)
    R13.summarise(P, [("frozen", "diagnostic"), ("frozen", "frozen_shuffled")], out, "hd1")
    clin = clinical().reindex(ids)
    smap = dict(zip(ids, sites))
    subs = {}
    for name, sel, min_n in (("hpv_negative", clin.index[clin.hpv == "negative"], 100), ("oral_cavity", clin.index[clin.oral], 80)):
        subs[name] = {sch: sub_gain(P, set(sel), sch, smap, min_n) for sch in ("random", "site")}
    hpv_counts = clin.hpv.value_counts().to_dict()
    tm = []
    for s in seeds:
        rng = np.random.default_rng(700 + s); a, b = [], []
        files = {k: {p.stem[:12]: p for p in (FEAT / "features" / "keep").glob("*.h5") if stype(p.stem) == k} for k in ("frozen", "diagnostic")}
        for pid in ids:
            with h5py.File(files["frozen"][pid], "r") as f1, h5py.File(files["diagnostic"][pid], "r") as f2:
                n = min(len(f1["features_backbone"]), len(f2["features_backbone"]), 500)
                a.append(f1["features_backbone"][np.sort(rng.choice(len(f1["features_backbone"]), n, replace=False))].mean(0))
                b.append(f2["features_backbone"][np.sort(rng.choice(len(f2["features_backbone"]), n, replace=False))].mean(0))
        tm.append(R15.fold_rule(ids, sites, xa, np.stack(a), np.stack(b), (s,)).assign(match_seed=s))
    TM = pd.concat(tm, ignore_index=True); safe_io.write_csv(TM, out / "tile_matched_folds.csv", index=False)
    summ = dict(n_planned=len(planned), n_analysed=len(ids), dropped=len(dropped), compromised=compromised,
                hospitals=hosp, held_out_fold_sizes=folds, held_out_folds_ok=held_out_ok,
                HD1_pass=passed, verdict=V.round(4).to_dict("records"),
                tile_matched_verdict=R15.verdict(TM).round(4).to_dict("records"),
                hpv_counts=hpv_counts, subgroups=subs,
                fail_reading="no frozen advantage of about 0.07 or more in HNSC; frozen claim restated as 2 of 3 cancers")
    safe_io.dump_json(summ, out / "run25_summary.json", indent=1, default=str)
    print(json.dumps({k: summ[k] for k in ("n_analysed", "dropped", "compromised", "held_out_fold_sizes", "HD1_pass", "hpv_counts", "subgroups")}, indent=1, default=str))
    print("RUN 25 COMPLETE" + (" (SMOKE)" if smoke else ""))


if __name__ == "__main__":
    main()
