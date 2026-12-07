# Run 23: run 22 entity IDs through SAGE's own node resolver (BLCA, v1, Nov 29 2026)

Rules: `run23_resolver_roundtrip_plan.md` (Final version, fixed before the run). Inputs: SAGE bladder graph `bladder_cancer_kg_latest.graphml` (md5 `0e59362d…`, giant component 36,431 nodes), run 22 mapping release `kg_map_blca_v1.1_20261128`.

## What was tested
SAGE turns any keyword into a graph node by embedding similarity (`find_best_fitting_node_list`: BGE-large, mean of the last hidden state over all tokens, cosine against every node-ID string `name||Type`). There is no exact-ID lookup. We passed each patient-graph entity to this resolver in several forms and checked which node came back.

## Results
| Check | Result | Rule | Verdict |
|---|---|---|---|
| Gate: replication of SAGE's embedding | cosine ≥ 0.9999998 on 200 nodes; CPU vs GPU top-1 200/200 | ≥ 0.9999; disagreements only at margin < 1e-3 | pass |
| R1: pinned IDs (`name||Type`) resolve to themselves | 147/147 reachable primaries | 147/147 | pass |
| R2: free-text entity key lands on the right node (140 strict primaries) | 113/140 = 0.807 (95% CI 0.734–0.864) | lower bound ≥ 0.90 | **fail**: pin |
| R3: unmapped entities (120) passed as free text | rated wrong 102/120 = 0.85 (CI 0.775–0.903); right 6, partial 12 | wrong upper bound ≤ 0.10 | **fail**: do not hand to SAGE |
| Self-resolution of all node IDs | 36,244/36,431; all 187 failures are near-duplicate strings (175 differ only in case, 12 in spacing/accents) | reported | — |

Robustness: counting every R2 partial as right gives 122/140 (0.871), lower bound still below 0.90. The R3 verdict would hold with every partial counted as right.

**Decision (default fixed in the plan):** patient-graph links are handed to SAGE as pinned `name||Type` IDs through `find_related_entities`, passed in code. Free text is not shown to be safe. Unmapped entities are not handed to SAGE.

## How free text goes wrong
The resolver picks the most similar string, so misses land on a different entity with a similar name, with no warning:
- genes: CDKN1A → CDKN2A, ENO2 → ENO3, Cyclin E1 → cyclin D1, HSP70 → HSP27, Rab25 → RAB35, HER3 → "HER2 score 3+";
- abbreviations: ACC → adrenocortical carcinoma, PR → a non-protein "PR" node;
- miRNAs: almost all collapse onto a few unrelated miRNA nodes (e.g. hsa-mir-31, -200a, -335 → hsa-miR-320a). The R2 rate for miRNA precursors is 1/7; R3 has 0 right of 40.

Misses have a small margin (median top-1 minus top-2 similarity 0.006, against 0.067 for hits) and land on low-degree nodes (median degree 2). Entities whose primary is a low-degree node land right less often (0.69 against 0.85).

## Reported, not ruled
- Name only (`FGFR3`): primary returned 161/193.
- Relation phrase (`FGFR3 mutation`), non-input entities: same-entity node returned 20/27.
- Partial-tier primaries (51, Q-entity): any mapped node returned 33/51.
- **Sentence tool** (`generate_path_from_sentence`): it splits text on non-alphanumerics, so `FGFR3||Gene` becomes `fgfr3`, `gene` and a pin cannot survive it. Through the template "Discover research idea between <phrase> and bladder cancer", at least one token reached a same-entity node for 69 of 167 sentences.

## Caveats
- R1 tests only the resolver step.
- Four primaries are outside the giant component and can never be returned: `RELA||Protein`, `Ras-related protein 25 (RAB25)||Protein`, `miR-141-3p||Gene`, `uroplakin III gene||Gene`.
- SAGE loads `BAAI/bge-large-en-v1.5` with no revision pinned; this run used revision `d4aa6901…`. A model update would change the embeddings.
- The ratings were done by one blind agent rater, using the run 22 rubric.
- The node-embedding cache (`embeddings-…bge_large_en_v1.5.run23_cuda.pkl`, SAGE format, 152 MB) is kept on ICE `~/scratch/run23/out/`, not here.
- Not tested: a 2-line exact-ID bypass in SAGE's resolver (`if keyword in G: return keyword`) would make pinning independent of embeddings.

## Files
`resolver_queries.csv` (every query: form, top-5 nodes and similarities, margin, hit flags), `run23_summary.json`, `manifest.json` (versions, model revision, md5s), `self_resolution_failures.csv`, `rating_sheet_blind.csv` / `rating_key.csv` / `ratings.csv` / `ratings_scored.csv`, `rater_brief.md`, code (`run23_resolver_roundtrip.py` md5 matches the manifest, `run23_score.py`).
