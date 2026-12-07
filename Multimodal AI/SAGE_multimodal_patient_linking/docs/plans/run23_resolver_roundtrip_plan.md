# Run 23: round trip of the run 22 entity IDs through SAGE's own node resolver (plan and rules)

Nov 28 2026, written before any code runs. Three judges review it; changes adopted where at least two agree; the final rules go in "Final version" at the end and supersede the draft above it.

## Why
Run 22 mapped 193 of 313 patient-graph entities to node IDs (`name||Type`) in SAGE's bladder literature graph. SAGE does not look nodes up by ID. It turns any keyword into a node by embedding similarity:
- `GraphReasoning/graph_tools.py` `find_best_fitting_node_list`: the keyword is tokenized, run through `BAAI/bge-large-en-v1.5`, and the last hidden state is averaged over all tokens (special tokens included, no normalization); the node with the highest cosine similarity wins (`[0][0]`, `graph_analysis.py:117`).
- Node embeddings are the same pooling of `str(node)`, i.e. the full ID string `name||Type`, for the giant component only (36,431 nodes; `run_pipeline.py` steps 2-3).
- There is no exact-match shortcut: a pinned `FGFR3||Gene` is also resolved by similarity.

Question: when we hand SAGE an entity, does the resolver land on the node run 22 chose? This decides how patient-graph links are passed to SAGE: as free text, or pinned as `name||Type`.

## What runs (ICE, one job)
1. Load the graph exactly as `run_pipeline.py` (graphml, giant component, undirected view); assert 36,431 nodes.
2. Embed every node string with SAGE's pooling. Batched on GPU with an attention-mask mean, which equals SAGE's unbatched mean; checked on 200 random nodes against SAGE's own function on CPU (cosine >= 0.9999 each).
3. For each query, top-5 nodes and similarities with SAGE's rule (cosine over all giant-component nodes). Top-1 on CPU with SAGE's own function for 200 random queries must agree with the GPU top-1 (reported; disagreements listed).

## Queries (for each of the 193 entities with a v1.1 primary, plus the 120 unmapped)
- **Q-pin:** the primary node ID as SAGE's docs say to pin it (`FGFR3||Gene`).
- **Q-name:** the node's name only (`FGFR3`).
- **Q-entity:** our entity key as it appears on a patient edge (`FGFR3`, `PDK1_pS241`, `hsa-mir-21`, `Papillary`).
- **Q-relation (non-input entities only):** the edge as a phrase: `FGFR3 mutation`, `CDKN2A deep deletion`, `E2F3 amplification`, the clinical concept string.

## Outcome per query
- `hit_primary`: top-1 is the v1.1 primary.
- `hit_same_entity`: top-1 is any node run 22 lists for this entity in a same-entity tier (exact, phospho_exact, relation, curated).
- `hit_top5`: primary in top 5.
- Otherwise `miss`. Each miss's top-1 is rated blind by an independent rater (right / partial / wrong, same rubric as run 22), because run 22's recall is low and a miss may land on a true node run 22 did not list.
- Margin: top-1 minus top-2 similarity, reported.

## Rules (fixed before running)
- **R1 (sanity of the replication):** Q-pin top-1 = primary for at least 99% of the 193 primaries. If it fails, the embedding replication is wrong and nothing else is read.
- **R2 (decision on hand-off):** on the 140 strict primaries (same-entity tiers, audit-added aliases excluded), Q-entity "lands right" = `hit_same_entity` or the miss rated right. If the Wilson 95% lower bound of "lands right" is >= 0.90, free-text hand-off is acceptable; otherwise SAGE must be given pinned `name||Type` IDs (which R1 shows work).
- Reported, not ruled: the same for Q-name and Q-relation; the 51 partial-tier primaries; for the 120 unmapped entities, the share whose Q-entity top-1 is rated right (recall SAGE's resolver would add) and rated wrong (silent wrong links if passed as free text).

## Release
`phoenix_results/run23/resolver_rt_blca_v1_20261128/`: per-query table (entity, form, query, top-5 nodes and similarities, outcome, rating), summary JSON, README, manifest with code hash and model revision. The node-embedding pickle is written in SAGE's cache format and name (`embeddings-bladder_cancer_kg_latest-bge_large_en_v1.5.pkl`) so `run_pipeline.py` can reuse it; kept on ICE and Phoenix, not in the local repo.

## Cost
Model download about 1.3 GB to ICE (covered by the ICE download approval). GPU about 5 minutes for 36k short strings; CPU fallback under an hour. Space checked before download.

## Final version (after the judges, Nov 28; supersedes the draft above)
All three judges: "run with changes". Adopted where at least two agreed. Verified facts that correct the draft are also adopted (marked "fact").

**Corrections to the draft.**
- 4 of the 193 primaries are outside the giant component and can never be returned by SAGE: `RELA||Protein` (NF-kB-p65_pS536), RAB25, UPK3A, `miR-141-3p||Gene`. They are reported as "unreachable" and excluded from R1. They stay in R2's denominator as not landing right unless the rater rates another node right (A, B, C).
- (fact, A; checked in `utils.py:2522`) SAGE's agent has two tools. `find_related_entities(source_entity)` passes the string unchanged to the resolver. `generate_path_from_sentence` first runs `extract_keywords`: it lowercases, splits on anything outside `[A-Za-z0-9+-_/]` (so `||` splits `FGFR3||Gene` into `fgfr3`, `gene`), drops stop words and tokens of 2 characters or fewer, and keeps the 5 longest. So a pin survives only through `find_related_entities`. Added form **Q-sentence**: each entity's Q-relation (or Q-entity) phrase inside a fixed template, "Discover research idea between <phrase> and bladder cancer", put through `extract_keywords`, with each token resolved. Reported.
- R2's denominator stays 140 (139 exact + 2 phospho_exact + 1 relation = 142 strict primaries; 2 of them use audit-added aliases). Judge A's 136 counted all 6 audit-added primaries, but 4 of those are in partial tiers.

**Gate (replaces R1 as the replication test; A, B, C).** Nothing is read unless:
- the device embedding matches SAGE's own unbatched CPU function on 200 random nodes (cosine ≥ 0.9999 each, max absolute difference reported);
- on 200 random queries, CPU top-1 under SAGE's own scoring equals the device top-1. Any disagreement is allowed only when the margin is < 1e-3 (C), and each one is listed.

The run is in fp32 with `model.eval()`. The model revision hash and the transformers and torch versions are recorded. SAGE loads the model with no revision pinned; that drift risk is stated in the README (A, C).

**R1 (pinning works at the resolver; renamed, A, B, C).** All 147 distinct reachable primary IDs, passed as pins, resolve to themselves (147/147). Any failure is diagnosed. The README says that this shows the resolver step only, not that SAGE's agent passes the pin through.

**Self-resolution of every node (A item 5 targets, C near-duplicates).** Each of the 36,431 giant-component IDs is resolved as a query. Reported: the share that resolve to themselves, and the failures. These include case and Type collisions (207 case-insensitive ID collisions and 2,051 names under more than one Type in the full graph). This covers the target nodes `find_paths_to_label` re-resolves.

**R2 (free-text hand-off for mapped entities).** As in the draft: Q-entity on the 140 strict primaries, "lands right" = top-1 in the same-entity set or rated right; free text is acceptable if the Wilson 95% lower bound is ≥ 0.90.
- A fail means "free text not shown to be safe", not "free text is bad". The point estimate and interval are reported (B).
- Default when R2 fails: pin.
- Reported next to it (B, C): `hit_primary`, margin, the top-1 node's degree, and the split by `low_degree` and by entity type.

**R3 (unmapped entities; new, B and C).** For the 120 unmapped entities, Q-entity top-1 is rated blind. Free text may be used for unmapped entities only if the Wilson 95% upper bound of the rated-wrong share is ≤ 0.10. Otherwise unmapped entities are not handed to SAGE.

**Blind rating.** A fresh agent that has never seen run 22 does the rating. For each item it sees only the entity description (type, gene list, phospho site, relation) and the candidate node with its graph neighbours' names. It does not see the query form, the rank, the similarity, or whether the item was a hit. Same right / partial / wrong rubric as run 22.

**LLM hop (A, C; needs the user's OK because it spends OpenAI API credit).** About 10 live SAGE queries, pinned and free text, with the agent's tool arguments logged through `instrument` / `tool_events`. It shows what string SAGE's agent actually sends. Run only after the user approves; reported, not ruled.

**Cache (A, adapted).** The node-embedding pickle is written in SAGE's format under a distinct name, `embeddings-bladder_cancer_kg_latest-bge_large_en_v1.5.run23_gpu.pkl`, so `run_pipeline.py` never picks it up silently. It can be renamed after a full CPU check.

**Not adopted (one judge only):** decoy hits mixed into the rating (B), Q-wrongtype (C), dropping Q-name (C), and per-type rules (B; reported instead). Noted for the meeting: a 2-line exact-ID bypass in SAGE's resolver (`if kw in G: return kw`) would remove the problem; it is a SAGE code change, not tested here (C).
