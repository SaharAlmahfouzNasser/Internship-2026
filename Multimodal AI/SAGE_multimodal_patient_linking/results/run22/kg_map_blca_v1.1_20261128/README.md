# kg_map_blca_v1.1_20261128: entity link → SAGE bladder KG node IDs

Maps the 313 entities of the entity link `el_blca_v1_20261127` (run 21) to nodes of SAGE's bladder literature graph:
- KG file: `external/sage_repo/UI/default_graphs/bladder_cancer_kg_latest.graphml`, SAGE repo commit ae6fa07 (the remote HEAD on 28 Nov);
- size: 41,053 nodes; the giant component has 36,431.

The node ID is `name||Type`, the form SAGE uses to pin a query entity. Built 28 Nov 2026 by `sage_phoenix_notebooks/run22_kg_mapping.py` with `R22_VERSION=1.1`. Rules, judges and amendments are in `run22_kg_mapping_plan.md`.

## Files
| File | What it holds |
| --- | --- |
| `*_entity_kg_map.csv` | One row per (entity, KG node): tier, rule, degree, `in_giant_component`, `low_degree` (degree ≤ 2), `is_primary`, `added_from_audit` |
| `*_entities.csv` | The run 21 entity table, with these filled: `kg_node_id` (one primary), `kg_primary_tier`, `kg_equivalent_nodes`, `kg_relation_nodes`, `genes_corrected`, and the nearest KG name if unmapped |
| `*_coverage.csv`, `*_manifest.json` | Coverage by entity type; KG hash, rule version, code hash |

## Tiers (read the tier before using a link)
| Tier | Meaning | Same entity? |
| --- | --- | --- |
| `exact` | Name, alias or `name (SYMBOL)` form matches a molecular node | Yes |
| `phospho_exact` | Phospho-specific node (e.g. `pS6`) for a phospho antibody | Yes |
| `relation` | `<gene> mutation / amplification / deletion` node | Yes, for that relation |
| `phospho_to_total`, `cleaved_to_total` | Modified-form antibody → total-protein node | **No: related node** |
| `family_partial` | Family antibody → one member, or member → family node (e.g. miR-200 family) | **No: related node** |
| `shared_mature` | Several miRNA precursors share one mature node | Partly |
| `curated_partial` | Clinical concept → a generic node | **No: generic** |
| `mention` | Name appears inside a longer node name | Context only, never primary |

## Coverage (primary node)
| Entities | With a primary | Same-entity tier | Related / generic tier |
| --- | --- | --- | --- |
| All (313) | 193 (62%) | 142 | 51 |
| Genes (43) | 40 | 40 | 0 |
| Protein antibodies (215) | 140 | 95 | 45 |
| miRNA precursors (50) | 10 | 7 | 3 |
| Clinical concepts (5) | 3 | 0 | 3 |
| Non-input entities (33, carrying run 21's 34 fair-test features) | 28 | 26 | 2 |

- **Unmapped non-input entities:** ASXL2, ELF3, STAG2, stage III-IV and pT3-4. No node of the same entity was found; the stage concepts exist only for other cancers or for T3 alone.
- **Giant component:** 98% of primaries are in it.
- **Low degree:** 51 primaries have degree ≤ 2, so SAGE paths through them are thin.

## Audit (blinded, independent agent raters, rubric fixed before rating)
- **v1 failed** its pre-registered rule: 78/82, Wilson lower bound 0.881, below 0.90. See `../kg_map_blca_v1_20261128/README.md`.
- **v1.1 changes:**
  - **Rule changes, agreed by three judges:**
    - source-label fixes: PDK1 → PDPK1; pan-AMPKα and pan-JNK get family gene lists;
    - cleaved and curated mappings move to partial tiers;
    - new rules for the failure types the audit found: parenthetical names, `<name> protein/gene`, phospho-node forms, miRNA `-N` forms, and a relation node as primary when there is no exact node;
    - synonyms found by the audit (RB, Erb-B2 Receptor Tyrosine Kinase 2, ribosomal protein S6, S6K1, P70 S6 kinase, AMPKalpha1) are tagged `added_from_audit` and excluded from every precision figure. Six primaries use them, ERBB2 → `HER2 protein||Protein` among them.
  - **Two bugs found by the v1.1 audit, fixed by removal only:**
    - the miRNA `-N` rule read `mir-9-3` as miR-93; it now applies only when the base ends in a letter;
    - the PDK1 antibody's own name bypassed the label fix.
- **v1.1 re-audit:** a census of the 64 strict primaries not rated in v1. 63/64 right = 0.984 (0.917 to 0.997). **Passes** the limit fixed before rating (at most 1 non-right). The one wrong was the `mir-9-3` bug above, now removed.
- **All 140 current strict primaries have been rated, and all 140 are right.** This is an exact count, not a sample; 77 of the ratings come from the v1 audit.
- **Recall (the main weakness):**
  - headline entities (v1 audit): the primary is a true node 18/18, and the highest-degree true node is captured 17/18;
  - but only 59% of all true nodes of an entity are captured, because many are phrasings such as `expression of N-cadherin`;
  - of randomly sampled unmapped entities, 20% (10 to 35%) in v1 and 15% (7 to 29%) in a fresh v1.1 sample do have a true node in the KG;
  - **so "no mapping" does not mean "absent from the KG".**

## Limits
- **Not checked: a round trip through SAGE's own resolver.** SAGE finds the node for a keyword by BGE-large embedding similarity (`find_best_fitting_node_list`), not by exact ID. Pass `kg_node_id` as an exact pin, or check that the resolver returns the same node. That check needs the BGE-large model and embeddings of the 36k giant-component nodes, and has not been run.
- **The KG is free text with no gene IDs.** One gene can be several unconnected nodes (e.g. `TP53||Gene`, `p53||Protein`, `p53||Gene`); `kg_equivalent_nodes` lists them. Mouse-cased nodes (`Kdm6a`, `Gata3`, `Kmt2c`) are kept as right.
- **The KG also holds off-topic nodes** (e.g. retinal imaging), so it is not bladder-only.
- **Sources of the alias table and label corrections:** the alias table was written by hand, and antibody targets were checked from knowledge, not against a vendor sheet.
- **Not tested:** whether these links improve SAGE's hypotheses.
