"""Run 27 Part B add-on (user request, Dec 1): Part A's A1 edge tests repeated in the other cohorts, descriptive.
Edges vs all non-edges (co-carrier lift, mean of the mutation / copy-number / disease-clinical groups, bootstrap interval) and the
lift by cosine bin, with the same code and settings as Part A (run27_partA.a1: average degree 10, 1,000 draws).
usage: python run27_partB_a1.py <kirc|cptac|htmcp> <out dir>
"""
import json, os, sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run27_partA as PA
import run27_partB as PB
import safe_io


def main():
    cohort, out = sys.argv[1], Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
    ids, sites, arr, mask, F, grp, C = {"kirc": PB.cohort_kirc, "cptac": PB.cohort_cptac, "htmcp": PB.cohort_htmcp}[cohort]()
    C2 = {(PA.ARM, sc, s, f, 0, sh): v for (sc, s, f, sh), v in C.items()}
    Y = F.to_numpy(float); Y0, K = np.nan_to_num(Y), np.isfinite(Y).astype(float)
    schemes = ("site", "random") if len(set(sites)) > 2 else ("random",)
    n_folds = max(f for (_, _, f, _) in C) + 1
    res, rows, bins = {}, [], []
    for sc in schemes:
        r, b, x = PA.a1(C2, Y0, K, grp, sites, ids, sc, (0, 1, 2, 3, 4), n_folds, 1000, np.random.default_rng(27))
        rows.append(r.assign(cohort=cohort)); bins.append(b.assign(cohort=cohort)); res[sc] = x
        print(cohort, sc, json.dumps(x, default=float), flush=True)
    safe_io.write_csv(pd.concat(rows), out / f"{cohort}_A1_lift_by_set.csv", index=False)
    safe_io.write_csv(pd.concat(bins), out / f"{cohort}_A1_lift_by_cosine_bin.csv", index=False)
    safe_io.dump_json(res, out / f"{cohort}_A1_summary.json", indent=1, default=float)
    print("DONE", cohort)


if __name__ == "__main__":
    main()
