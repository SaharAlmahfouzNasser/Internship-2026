"""Run 23 scoring (rules: run23_resolver_roundtrip_plan.md, Final version).

  python run23_score.py packet --run <out dir>   # builds the blind rating sheet + key (R2 misses, R3, reported misses)
  python run23_score.py score  --run <out dir>   # needs <out>/rating/ratings.csv (item,rating,note)
"""
import argparse, json, random, sys
from pathlib import Path
import numpy as np, pandas as pd, networkx as nx
from scipy.stats import norm as N

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "sage_phoenix_notebooks"))
import safe_io

ap = argparse.ArgumentParser(); ap.add_argument("stage", choices=["packet", "score"]); ap.add_argument("--run", required=True)
a = ap.parse_args()
RUN = Path(a.run); RD = RUN / "rating"; RD.mkdir(exist_ok=True)
REL = ROOT / "phoenix_results/run22/kg_map_blca_v1.1_20261128"; tag = REL.name
GRAPH = ROOT / "external/sage_repo/UI/default_graphs/bladder_cancer_kg_latest.graphml"
R2_TIERS = {"exact", "phospho_exact", "relation"}
SEED = 20261129

man = json.load(open(RUN / "manifest.json"))
Q = pd.read_csv(RUN / "resolver_queries.csv")
ents = pd.read_csv(REL / f"{tag}_entities.csv").set_index("entity")
mp = pd.read_csv(REL / f"{tag}_entity_kg_map.csv")
prim = mp[mp.is_primary].set_index("entity")


def wilson(k, n, z=N.ppf(0.975)):
    if n == 0:
        return (np.nan, np.nan, np.nan)
    p = k / n; c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return (round(p, 3), round(c - h, 3), round(c + h, 3))


r2_ents = set(prim[prim.tier.isin(R2_TIERS) & ~prim.added_from_audit.astype(bool)].index)
assert len(r2_ents) == 140, len(r2_ents)
unmapped = set(ents.index) - set(prim.index)
qe = Q[Q.form == "entity"].set_index("entity")
r2 = qe.loc[sorted(r2_ents)]
r3 = qe.loc[sorted(unmapped)]

if a.stage == "packet":
    G = nx.read_graphml(GRAPH); deg = dict(G.degree())
    items = []
    for e, r in r2[~r2.hit_same_entity].iterrows():
        items.append(dict(entity=e, node=r.top1, source="R2_entity_miss"))
    for e, r in r3.iterrows():
        items.append(dict(entity=e, node=r.top1, source="R3_unmapped_entity"))
    rel = Q[(Q.form == "relation") & ~Q.hit_same_entity]
    for _, r in rel.iterrows():
        items.append(dict(entity=r.entity, node=r.top1, source="reported_relation_miss"))
    nm = Q[(Q.form == "name") & ~Q.hit_same_entity & Q.entity.isin(r2_ents)]
    for _, r in nm.iterrows():
        items.append(dict(entity=r.entity, node=r.top1, source="reported_name_miss"))
    K = pd.DataFrame(items)
    K = K.groupby(["entity", "node"], as_index=False).source.agg(lambda s: " ".join(sorted(set(s))))
    K = K.sample(frac=1, random_state=SEED).reset_index(drop=True)
    K.insert(0, "item", [f"T{i:03d}" for i in range(len(K))])

    def desc(e):
        r = ents.loc[e]
        d = dict(entity=e, entity_kind=r.entity_type, genes=r.genes_corrected if isinstance(r.genes_corrected, str) else "")
        d["phospho_site"] = e.split("_p", 1)[1] if bool(r.phospho) and "_p" in e else ""
        rels = [x for x in str(r.relations).split() if x.startswith("has_")]
        d["relation"] = " ".join(rels)
        return d

    def nb(n):
        if n not in G:
            return ""
        ns = sorted(set(G.neighbors(n)) | (set(G.predecessors(n)) if G.is_directed() else set()), key=lambda x: -deg[x])[:8]
        return "; ".join(x.split("||")[0] for x in ns)

    sheet = pd.DataFrame([{**dict(item=r["item"]), **desc(r.entity), "kg_node_id": r.node,
                           "kg_name": r.node.split("||")[0], "kg_type": r.node.split("||")[1] if "||" in r.node else "",
                           "kg_neighbours": nb(r.node)} for _, r in K.iterrows()])
    safe_io.write_csv(K, RD / "rating_key.csv", index=False)
    safe_io.write_csv(sheet, RD / "rating_sheet_blind.csv", index=False)
    print(len(K), "items;", K.source.str.split().explode().value_counts().to_dict())
    sys.exit()

# score
assert man["gate_pass"], "gate failed: nothing is read"
K = pd.read_csv(RD / "rating_key.csv")
rt = pd.read_csv(RD / "ratings.csv"); rt["rating"] = rt.rating.str.strip().str.lower()
K = K.merge(rt[["item", "rating", "note"]], on="item", how="left", validate="1:1")
assert K.rating.isin(["right", "partial", "wrong"]).all(), "unrated or bad ratings"
rate = {(r.entity, r.node): r.rating for _, r in K.iterrows()}


def rated(df, col="top1"):
    return [rate.get((e, t)) for e, t in zip(df.index if df.index.name == "entity" else df.entity, df[col])]


out = dict(gate=dict(pass_=man["gate_pass"], replication_cos_min=man["replication_cos_min"],
                     replication_absdiff_max=man["replication_absdiff_max"], cpu_top1_agreement=man["cpu_top1_agreement"],
                     cpu_disagreements=man["cpu_disagreements"]),
           self_resolution=man["self_resolution"], model_revision=man["model_revision"], device=man["device"],
           versions=dict(torch=man["torch"], transformers=man["transformers"]))

# R1: distinct reachable primary IDs as pins
pins = Q[(Q.form == "pin") & Q.primary_reachable].drop_duplicates("primary")
out["R1"] = dict(distinct_reachable_primaries=len(pins), resolve_to_self=int(pins.hit_primary.sum()),
                 failures=pins[~pins.hit_primary][["primary", "top1", "sim1", "sim2"]].to_dict("records"),
                 unreachable=sorted(Q[(Q.form == "pin") & ~Q.primary_reachable].primary.unique().tolist()),
                 rule="147/147", pass_=bool(len(pins) == 147 and pins.hit_primary.all()))

# R2
r2 = r2.copy(); r2["rating"] = rated(r2)
r2["lands_right"] = r2.hit_same_entity | r2.rating.eq("right")
k = int(r2.lands_right.sum())
w = wilson(k, len(r2))
out["R2"] = dict(n=len(r2), hit_same_entity=int(r2.hit_same_entity.sum()), hit_primary=int(r2.hit_primary.sum()),
                 miss_rated_right=int((~r2.hit_same_entity & r2.rating.eq("right")).sum()),
                 miss_rated_partial=int((~r2.hit_same_entity & r2.rating.eq("partial")).sum()),
                 miss_rated_wrong=int((~r2.hit_same_entity & r2.rating.eq("wrong")).sum()),
                 lands_right=k, wilson=w, rule="Wilson 95% lower bound >= 0.90",
                 pass_=bool(w[1] >= 0.90),
                 margin_median_hit=float(r2[r2.lands_right].margin.median()) if k else None,
                 margin_median_miss=float(r2[~r2.lands_right].margin.median()) if k < len(r2) else None,
                 by_low_degree={str(b): wilson(int(g.lands_right.sum()), len(g)) for b, g in
                                r2.join(prim[["low_degree"]], how="left").groupby("low_degree")},
                 by_entity_type={t: wilson(int(g.lands_right.sum()), len(g)) for t, g in r2.groupby("entity_type")},
                 top1_degree_median_miss=float(r2[~r2.lands_right].top1_degree.median()) if k < len(r2) else None)

# R3
r3 = r3.copy(); r3["rating"] = rated(r3)
nw = int(r3.rating.eq("wrong").sum())
w3 = wilson(nw, len(r3))
out["R3"] = dict(n=len(r3), rated_right=int(r3.rating.eq("right").sum()), rated_partial=int(r3.rating.eq("partial").sum()),
                 rated_wrong=nw, wrong_wilson=w3, rule="Wilson 95% upper bound of rated-wrong <= 0.10",
                 pass_=bool(w3[2] <= 0.10),
                 by_entity_type={t: dict(n=len(g), right=int(g.rating.eq("right").sum()), wrong=int(g.rating.eq("wrong").sum()))
                                 for t, g in r3.groupby("entity_type")})

# reported: every form
rep = {}
for f, g in Q.groupby("form"):
    gg = g[g.primary.notna()] if f != "sentence_token" else g
    rr = rated(gg)
    rep[f] = dict(n=len(gg), hit_primary=int(gg.hit_primary.sum()), hit_same_entity=int(gg.hit_same_entity.sum()),
                  primary_in_top5=int(gg.primary_in_top5.sum()),
                  miss_rated_right=int(sum(1 for h, x in zip(gg.hit_same_entity, rr) if not h and x == "right")))
out["reported_by_form"] = rep
# partial-tier primaries, Q-entity
pt = qe.loc[sorted(set(prim[~prim.tier.isin(R2_TIERS)].index))]
out["reported_partial_tier_primaries"] = dict(n=len(pt), hit_primary=int(pt.hit_primary.sum()),
                                              hit_any_mapped=int(pt.hit_any_mapped.sum()))
# sentence route: does any token of the entity's sentence resolve to a same-entity node?
st = Q[(Q.form == "sentence_token") & Q.entity.isin(r2_ents)]
anyhit = st.groupby(["entity", "sentence"]).hit_same_entity.any()
out["reported_sentence_route_r2"] = dict(sentences=int(len(anyhit)), any_token_hits_same_entity=int(anyhit.sum()))
safe_io.dump_json(out, RUN / "run23_summary.json", indent=1)
safe_io.write_csv(K, RD / "ratings_scored.csv", index=False)
print(json.dumps(out, indent=1, default=str))
