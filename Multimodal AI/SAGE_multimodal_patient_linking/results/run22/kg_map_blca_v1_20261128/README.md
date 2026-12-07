# kg_map_blca_v1_20261128 (FROZEN: failed its pre-registered audit)

First mapping of the run 21 entities (`el_blca_v1_20261127`) to SAGE bladder-KG node IDs. Rules: `run22_kg_mapping_plan.md`, "Final version". **Use v1.1 instead** (`../kg_map_blca_v1.1_20261128/`).

- **Pre-registered rule:** the Wilson 95% lower bound of precision on ruled primaries must be ≥ 0.90, with partial counted as wrong. Result: 78/82 = 0.951 (0.881 to 0.981). **Failed.** n = 82 allowed at most 2 non-right items.
- **The 4 non-right items:**
  - one wrong: the PDK1 antibody, which targets PDPK1 (a source-label error), was mapped to a pyruvate dehydrogenase kinase node;
  - three tier mismatches: two curated clinical concepts (generic nodes) and cleaved PARP mapped to total PARP.
- **With partial counted as right:** 0.988 (0.934 to 0.998).
- The audit is in `../audit/`, rated blind by an independent agent. The `.bak` files there come from re-running the scoring script after a parsing bug: a recall split on `|` cut the `||` inside node IDs. Ratings and keys were not changed.
