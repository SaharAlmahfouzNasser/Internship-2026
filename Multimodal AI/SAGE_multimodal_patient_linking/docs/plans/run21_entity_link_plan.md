# Run 21: link the patient graph to the literature graph through entities (plan and rules)

Nov 27 2026, written before any code runs. Reviewed by three judges (all: "run with changes"); changes adopted where at least two agreed; the final rules are in "Final version" at the end and supersede the draft sections above them. Builds on the released patient graph `pg_blca_v1_20261127` (run 20). Decision of 6 Nov: keep the two graphs separate and link them through explicit entities, not by putting patient vectors into the text space. The literature graph's node names are not confirmed yet, so entities are keyed by **HGNC gene symbol / miRBase name / concept string** for now; a mapping file is added once the names are known.

## What SAGE gets
1. **Patient -> entity edges (measured facts).** Each edge says "this patient has this measured property", with the evidence and the rule that produced it.
   - Mutation, deletion, amplification, clinical concept, immune/stromal: from `patient_features.csv` (value = 1, status = called).
   - CLEP-style extreme-value edges: for each feature of a continuous modality, the patient's empirical CDF within the cohort; an edge `high_<modality>` if >= 0.95, `low_<modality>` if <= 0.05. Modalities: gene expression (the 2,000 most variable genes plus every gene named in a mutation/CNA feature), gene-level methylation (same genes), protein (RPPA antibodies mapped to gene symbols; phospho-forms kept as their own entity), miRNA (the 300 most variable).
2. **Neighbourhood -> entity enrichment (population-conditioned hypotheses).** For each patient, the entities over-represented among its graph neighbours compared with the cohort (one-sided hypergeometric, Benjamini-Hochberg within the patient, q < 0.10, at least 3 neighbours carrying the entity). This is what SAGE would query: "patients like this one are enriched for X".
3. **Entity list for mapping:** every distinct entity with type, number of patients, and an empty `kg_node_id` column.

## Validation (held-out pools from run 1's cross-validated embeddings, released edge rule rebuilt inside each pool, as run 20)
Only entities that are **not inputs to the space** test the link fairly: mutations, deletions, amplifications, clinical concepts (gene expression, methylation, protein and miRNA extremes are inputs, so their neighbourhood agreement is partly circular and is reported only).
- **Primary (calibration of enrichment):** for held-out patients, the entities called "enriched in the neighbourhood" (rule above, computed with the patient's own value hidden) vs that patient's own status. Score = precision lift = share of enriched (patient, entity) pairs where the patient carries the entity, divided by the cohort prevalence of those entities.
- **Controls:** the same from the space trained on shuffled pairs; a cohort-prevalence baseline (no graph); random neighbours with the same degrees.
- **Secondary:** per relation type, AUC of the neighbour share against the patient's own edge (circular types reported separately); coverage (patients with at least one enriched non-input entity); how often the enriched sets repeat known bladder-cancer associations is NOT scored here (needs the literature graph).

## Pass rules (fixed before running)
- **L1:** precision lift on non-input entities >= 1.5 with the hospital-resampled 95% interval above 1, held-out hospitals.
- **L2:** L1's lift is higher than the shuffled-pair space's, interval of the difference above 0.
- **L3 coverage:** at least 50% of held-out patients get at least one enriched non-input entity.

## Release files (version tag `el_blca_v1_20261127`, written atomically)
`patient_entity_edges.csv` (patient, entity, entity_type, relation, value, evidence (eCDF or call), rule, source), `neighbourhood_enrichment.csv` (patient, entity, relation, neighbours with it, neighbours, cohort prevalence, odds ratio, q), `entities.csv` (entity, type, n_patients, kg_node_id empty), `manifest.json`, `README.md` (relation meanings; enrichment is a hypothesis prompt, not a diagnosis; circular relation types flagged).

## Cost
ICE CPU, under an hour. Smoke test first.

## Final version (after the judges; supersedes the draft above)
**Entity groups.**
- *Non-input (the fair test):* mutations, deep deletions, amplifications, clinical concepts from `patient_features.csv` (34 features). Reported in three strata: mutation, copy number, clinical.
- *Circular (input-derived, reported only):* immune/stromal (built from expression genes), and all extreme-value edges (expression, methylation, protein, miRNA).

**Extreme-value edges (smaller set).** Computed on hospital-centred values, empirical CDF with mid-rank ties, tails 5% / 95%. Expression and methylation only for the genes in the mutation/CNA features plus a fixed bladder subtype marker set (luminal: KRT20, UPK1B, UPK2, UPK3A, GATA3, FOXA1, PPARG, FGFR3; basal/squamous: KRT5, KRT6A, KRT14, KRT16, CD44, DSC3; neuroendocrine: CHGA, SYP, ENO2; immune: CD274, PDCD1, CTLA4); all 225 protein antibodies (gene list kept; phospho-forms their own entity); miRNA: the 50 most variable precursors. Methylation = cBioPortal gene-level beta (probe most anti-correlated with expression). An extreme edge is flagged `hospital_concentrated` if over half of its carriers come from one hospital.

**Relation vocabulary (patient -> entity).** `has_mutation`, `has_deep_deletion`, `has_amplification`, `has_clinical_finding`, `high_expression_in_cohort` / `low_expression_in_cohort`, `hypermethylated_in_cohort` / `hypomethylated_in_cohort`, `high_protein_in_cohort` / `low_protein_in_cohort`, `high_mirna_in_cohort` / `low_mirna_in_cohort`, `neighbourhood_enriched_for`. Not profiled = no edge and status `not profiled` in the features table, never "absent".

**Enrichment.** For patient i, entity e: neighbours under the released edge rule; one-sided hypergeometric with the population = the pool (or cohort) minus i, among patients with a known status; Benjamini-Hochberg within the patient over the non-input family only; called if q < 0.10 and at least 3 neighbours carry e. Circular families are tested in their own BH family, reported only.

**Primary score.** Per entity: normalized lift = (precision - prevalence) / (1 - prevalence), precision = share of calls where the patient carries e; macro-average over entities with at least 5 calls. Intervals: hospitals resampled. Controls: degree-matched random neighbours (expected about 0), the space trained on shuffled pairs, the raw-feature graph (reported alongside).

**Pass rules.**
- **L1:** macro normalized lift (held-out hospitals) > 0, lower bound > 0; and the random-neighbour graph's interval includes 0 (sanity).
- **L2:** aligned minus shuffled-pair macro normalized lift, lower bound > 0.
- Coverage (patients with at least one call) is reported as a curve over q (0.05, 0.10, 0.20) together with the precision at each q, not ruled. A power table (smallest attainable q per prevalence at the observed neighbour counts) is computed and reported before reading L1. Number of hospitals per held-out pool reported.

**README warnings.** Extremes are relative to this cohort, not tumour vs normal; input-derived relation types are circular; methylation direction is gene-level, not promoter-specific; enrichment inherits the graph's sensitivity to the cohort sample (edge Jaccard 0.28); entity keys are provisional until the literature graph's node names are confirmed; enrichment is a hypothesis prompt, not a diagnosis; nothing here tests whether SAGE's hypotheses get better.

**Identifiers.** `entities.csv`: entity, type, Entrez ID where the source file has it, gene list (protein), precursor flag (miRNA), n_patients; `hgnc_id`, aliases and `kg_node_id` columns left empty to fill offline.

**Amendment (27 Nov, after the smoke test, before the full run; three judges, two agreed).** The smoke test (one split seed, numbers not read) showed the controls make too few calls (12-21) for any entity to reach 5, so their macro lift is undefined and L1's sanity check and L2 cannot be evaluated. Fix: the primary (L1 first clause) stays the aligned graph's macro normalized lift. **L1's random-neighbour sanity check and L2 use the pooled (micro) normalized lift for every variant: sum over calls of (own - prevalence) / sum of (1 - prevalence)**, hospital bootstrap with the same resamples; L2 = aligned micro minus shuffled micro, lower bound > 0. A variant or bootstrap draw with no calls counts as not evaluable (never as passing); dropped draws are counted and reported. Reported, not ruled: excess correct calls per 100 held-out patients (sum of (own - prevalence) per patient-pool) for every variant, micro lift by stratum.

**Exploratory check after the full run (27 Nov; NOT a rule, does not change L1).** The full run's random-neighbour control came out below 0 (micro -0.10, -0.19 to -0.03), so L1 failed its sanity clause. Suspected cause: with the patient's own value hidden, the reference is "pool minus the patient", which makes chance calls fall more often on non-carriers (a leave-one-out bias). Check: the same scoring with the reference prevalence taken from the fold's training patients (outside the pool; binomial test), so the patient's own value never enters it. Reported as exploratory; L1 stays failed.
