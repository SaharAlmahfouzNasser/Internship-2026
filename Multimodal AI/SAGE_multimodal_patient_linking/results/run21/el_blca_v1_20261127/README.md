# Entity link el_blca_v1_20261127 (TCGA-BLCA, patient graph pg_blca_v1_20261127)

Links patients to literature-graph entities through explicit edges (decision of 6 Nov), not by putting patient vectors into the text space. Built 27 Nov 2026 by `run21_entity_link.py`; plan, rules and the pre-run amendment in `run21_entity_link_plan.md`. **Entity keys are provisional:** HGNC gene symbol, RPPA antibody name, miRNA precursor name or a clinical concept string, until the literature graph's node names are confirmed.

## Contents
| File | What it holds |
| --- | --- |
| `*_patient_entity_edges.csv` | 16,000 patient -> entity edges: patient, entity, relation, evidence, `circular`, `hospital_concentrated`, source |
| `*_neighbourhood_enrichment.csv` | Per patient, entities over-represented among its graph neighbours (all tests with q < 0.20; `called` = q < 0.10 and at least 3 carriers), with the patient's own value for reference |
| `*_entities.csv` | 313 entities: type, relations, patients, Entrez ID (genes), gene list (protein antibodies), phospho flag, miRNA-precursor flag; `hgnc_id`, `aliases`, `kg_node_id` empty, to fill when the literature graph's names are known |
| `*_manifest.json` | Rules, settings, validation results, code hashes |

## Relations (patient -> entity)
| Relation | Meaning | Circular? |
| --- | --- | --- |
| `has_mutation` | Non-silent mutation (genes mutated in >= 3% of sequenced patients) | No |
| `has_deep_deletion`, `has_amplification` | GISTIC -2 / +2 | No |
| `has_clinical_finding` | Papillary, stage III-IV, pT3-4, positive nodes | No |
| `high_immune_stromal_in_cohort` | Top tertile of 10 immune/stromal marker genes | Yes (from expression) |
| `high_/low_expression_in_cohort` | Top / bottom 5% within this cohort, hospital-centred | Yes |
| `hyper/hypomethylated_in_cohort` | Same, gene-level beta (probe most anti-correlated with expression) | Yes |
| `high_/low_protein_in_cohort` | Same, RPPA antibody (phospho-forms are their own entity) | Yes |
| `high_/low_mirna_in_cohort` | Same, 50 most variable miRNA precursors | Yes |

"Circular" = derived from a modality that is an input to the shared space, so neighbourhood agreement on it is partly built in. Not profiled = no edge (never "absent").

## Validation (held-out pools, the released edge rule rebuilt in each pool, hospitals resampled)
Only the 34 non-input entities are used. Score per entity: normalized lift = (precision - prevalence) / (1 - prevalence) of the enrichment calls.

| Rule (fixed before the run) | Result | Passes |
| --- | --- | --- |
| L1: aligned macro lift > 0 | 0.30 (0.16 to 0.38), 17 entities with >= 5 calls | Yes |
| L1 sanity: random-neighbour graph's pooled lift interval includes 0 | -0.10 (-0.19 to -0.03) | **No** |
| L2: aligned minus shuffled-pair space (pooled lift) > 0 | +0.14 (0.02 to 0.26) | Yes |

**L1 fails as pre-registered.** The random control should be about 0 but is negative. Cause (checked, exploratory): with the patient's own value hidden, the reference is "pool minus the patient", so chance calls fall more often on non-carriers (a leave-one-out bias of about -0.1 in pools of about 80). With the reference prevalence taken from the fold's training patients instead, the random control is +0.03 (-0.04 to +0.10), the aligned lift 0.26 (0.14 to 0.35), and aligned beats shuffled by +0.12 (0.01 to 0.24). Not a rule; reported so the failure is understood.

Other numbers (pre-registered reference): pooled lift aligned 0.45, raw-feature graph 0.43 (aligned minus raw +0.03, -0.06 to +0.11: a tie), shuffled 0.31. Correct calls above prevalence per 100 held-out patients: aligned 7.5, raw 5.5, shuffled 1.6, random -0.3. Strongest entities: RB1 and FGFR3 mutation, E2F3 amplification, ARID1A, KDM6A, CDKN2A deletion.

## Limits (read before using)
- **Coverage is low:** about 15% of held-out patients get at least one call at q < 0.10 (22% at q < 0.20, precision 0.52); 10 neighbours give little power, and two of the 34 entities cannot be called at all (power table). Most patients get no enrichment call; absence of a call is not evidence of absence.
- **Enrichment is a hypothesis prompt, not a diagnosis,** and nothing here tests whether SAGE's hypotheses get better with it.
- The aligned graph ties a raw-feature graph here too; its case is the shared space (missing modalities, cross-modal retrieval).
- Calls in `neighbourhood_enrichment.csv` are made on the released graph (all 411 patients, reference = cohort minus the patient; the leave-one-out bias is about five times smaller at 411 than in the pools of 80). Their own-value agreement (0.67 vs prevalence 0.25) is in-sample and optimistic; use the held-out numbers above.
- Enrichment inherits the graph's sensitivity to the cohort sample (edge Jaccard 0.28 on 80% subsamples).
- Extremes are relative to this cohort, not tumour vs normal; methylation is gene-level, not promoter-specific; 128 extreme edges are concentrated in one hospital (flagged).
- miRNA names are precursors (hsa-mir-...), while papers usually name mature forms (5p / 3p): matching needs a precursor -> mature map. Pan-specific antibodies map to several genes (gene list kept).
