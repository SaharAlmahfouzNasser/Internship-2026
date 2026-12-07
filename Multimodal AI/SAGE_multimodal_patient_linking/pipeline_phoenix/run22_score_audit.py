"""Run 22: score the blinded mapping audit against the key (rules: run22_kg_mapping_plan.md, Final version)."""
import json, os, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import norm as N

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "sage_phoenix_notebooks"))
import safe_io
V11 = os.environ.get("R22_VERSION", "1") == "1.1"
AD = ROOT / ("phoenix_results/run22/audit_v1.1" if V11 else "phoenix_results/run22/audit")
REL = ROOT / ("phoenix_results/run22/kg_map_blca_v1.1_20261128" if V11 else "phoenix_results/run22/kg_map_blca_v1_20261128")


def wilson(k, n, z=N.ppf(0.975)):
    if n == 0:
        return (np.nan, np.nan, np.nan)
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return (round(p, 3), round(c - h, 3), round(c + h, 3))


key = pd.read_csv(AD / "precision_key.csv")
rat = pd.read_csv(AD / "precision_ratings.csv")
P = key.merge(rat, on="item", how="left", validate="1:1")
assert P.rating.notna().all(), "unrated items"
P["rating"] = P.rating.str.strip().str.lower()
P["right_strict"] = P.rating.eq("right")
P["right_lenient"] = P.rating.isin(["right", "partial"])

RULED = {"exact", "phospho_exact", "relation"} if V11 else {"exact", "relation", "curated"}
rule_set = P[P.is_primary & P.tier.isin(RULED)]
res = {}
for lab, sub in [("ruled: primary exact/relation/curated", rule_set),
                 ("all primaries", P[P.is_primary]),
                 ("all audited mappings", P)]:
    res[lab] = dict(n=len(sub), strict=wilson(sub.right_strict.sum(), len(sub)),
                    lenient=wilson(sub.right_lenient.sum(), len(sub)))
strata = (P.groupby("stratum").agg(n=("item", "size"), right=("right_strict", "sum"), right_or_partial=("right_lenient", "sum"),
                                   wrong=("rating", lambda s: (s == "wrong").sum())).reset_index())
flags = P.assign(short=P.flag.eq("short")).groupby(["short", "degree_choice"]).agg(
    n=("item", "size"), right=("right_strict", "sum"), wrong=("rating", lambda s: (s == "wrong").sum())).reset_index()
lb = res["ruled: primary exact/relation/curated"]["strict"][1]
ACCEPT = bool(lb >= 0.90)
if V11:
    # combined exact count over every strict v1.1 primary rated so far (v1 ratings reused where the pair is unchanged)
    v1 = pd.read_csv(ROOT / "phoenix_results/run22/audit/precision_scored.csv")
    mp11 = pd.read_csv(REL / f"{REL.name}_entity_kg_map.csv")
    strict = mp11[mp11.is_primary & mp11.tier.isin(list(RULED)) & ~mp11.added_from_audit]
    old = strict.merge(v1[["entity", "kg_node_id", "rating"]], on=["entity", "kg_node_id"], how="inner")
    new = strict.merge(P[["entity", "kg_node_id", "rating"]], on=["entity", "kg_node_id"], how="inner")
    allr = pd.concat([old.rating.str.lower(), new.rating])
    combined = dict(strict_primaries=len(strict), rated=len(allr), right=int((allr == "right").sum()),
                    partial=int((allr == "partial").sum()), wrong=int((allr == "wrong").sum()),
                    unrated=len(strict) - len(allr))

# recall
rk = pd.read_csv(AD / "recall_key.csv")
rr = pd.read_csv(AD / "recall_ratings.csv")
R = rk.merge(rr, on="item", how="left", validate="1:1")
ents = pd.read_csv(REL / f"{REL.name}_entities.csv").set_index("entity")
import networkx as nx
G = nx.read_graphml(ROOT / "external/sage_repo/UI/default_graphs/bladder_cancer_kg_latest.graphml")
deg = dict(G.degree())
def truth(r):
    t = [] if str(r.true_nodes).strip().lower() in ("none", "nan", "") else [x.strip() for x in str(r.true_nodes).split(" | ")]
    if "extra_true_nodes" in r and isinstance(r.extra_true_nodes, str):
        t += [x.strip() for x in r.extra_true_nodes.split(" | ") if x.strip() and x.strip().lower() != "none"]
    return [x for x in dict.fromkeys(t) if x in G]
R["truth"] = [truth(r) for _, r in R.iterrows()]
R["mapped"] = [[] if not isinstance(m, str) else [x.strip() for x in m.split(" | ")] for m in R.mapped_nodes]
R["primary"] = [ents.kg_node_id.get(e) for e in R.entity]
head = R[R.item.str.startswith("R")].copy()
head["top_true"] = [max(t, key=lambda x: deg[x]) if t else None for t in head.truth]
head["top_true_captured"] = [tt in m if tt else np.nan for tt, m in zip(head.top_true, head.mapped)]
head["primary_is_true"] = [p in t if t else np.nan for p, t in zip(head.primary, head.truth)]
head["true_captured_share"] = [len(set(t) & set(m)) / len(t) if t else np.nan for t, m in zip(head.truth, head.mapped)]
unm = R[R.item.str.startswith("U")].copy()
unm["missed"] = unm.truth.map(bool)
ht = head.dropna(subset=["top_true"])
rec = dict(headline_with_true_node=int(len(ht)), headline_top_true_captured=wilson(int(ht.top_true_captured.sum()), len(ht)),
           headline_primary_is_true=wilson(int(ht.primary_is_true.sum()), len(ht)),
           headline_mean_share_of_true_nodes_captured=round(float(ht.true_captured_share.mean()), 3),
           unmapped_sampled=int(len(unm)), unmapped_with_true_node=wilson(int(unm.missed.sum()), len(unm)))
out = dict(precision=res, accept=ACCEPT, version="v1.1" if V11 else "v1",
           rule="Wilson 95% lower bound >= 0.90, ruled set, partial = wrong", recall=rec)
if V11:
    out["combined_exact_count"] = combined
print(json.dumps(out, indent=1))
print(strata.to_string(index=False)); print(flags.to_string(index=False))
print(P[P.rating != "right"][["entity", "kg_node_id", "tier", "is_primary", "rating", "note"]].to_string(index=False))
print(head[["entity", "primary", "top_true", "top_true_captured", "true_captured_share"]].to_string(index=False))
print(unm[unm.missed][["entity", "truth"]].to_string(index=False))
safe_io.dump_json(out, AD / "audit_summary.json", indent=1)
safe_io.write_csv(P, AD / "precision_scored.csv", index=False)
safe_io.write_csv(head.drop(columns=["truth", "mapped"]).assign(truth=head.truth.map(" | ".join)), AD / "recall_headline_scored.csv", index=False)
safe_io.write_csv(unm.drop(columns=["truth", "mapped"]).assign(truth=unm.truth.map(" | ".join)), AD / "recall_unmapped_scored.csv", index=False)
safe_io.write_csv(strata, AD / "precision_by_stratum.csv", index=False)
