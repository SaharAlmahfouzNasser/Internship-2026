# Patient graph pg_blca_v1_20261127 (TCGA-BLCA)

Static patient-to-patient graph for SAGE. Built 27 Nov 2026 by `run20_patient_graph.py`; plan and pass rules in `run20_patient_graph_plan.md` (fixed before running, reviewed by three judges). Hashes of the code and inputs are in the manifest.

## Contents
| File | What it holds |
| --- | --- |
| `*_nodes.csv` | 411 patients: hospital (tissue source site code), modalities present (`has_gene`, `has_meth`, `has_mirna`, `has_rppa`, `has_slide`), `n_modalities`, degree, clinical fields |
| `*_edges.csv` | 2,057 undirected edges: cosine, rank of the other patient at each end, `forced` |
| `*_patient_features.csv` | Long table for the entity link: patient, feature, entity (HGNC symbol or concept), entity type, event, value (1/0), status, rule, source, `kg_node_id` (empty until the literature graph's node names are confirmed) |
| `*_outcomes.csv` | Survival fields, kept apart so they are not used as node attributes by accident; `exclude_from_survival` marks the one patient with a negative time |
| `*_embeddings.npy`, `*_embedding_ids.csv` | 411 x 64 unit vectors, row order in the ids file |
| `*_graph.graphml` | Convenience copy of nodes and edges (the CSVs are the source of truth) |
| `*_manifest.json` | Configuration, threshold, validation results, code and input hashes |

## How it was built
- Shared space: gene expression as hub; frozen H&E slide (KEEP backbone), methylation, miRNA and protein (RPPA) as spokes; hospital centering; PCA 64; one linear head per modality; direct contrastive training. Fitted on all 411 patients without any outcome or label; 5 training seeds.
- Patient vector: mean of the unit vectors of the modalities the patient has, averaged over seeds, rescaled to unit length. Nothing is filled in for missing modalities.
- Edges: all pairs with cosine >= 0.409, the threshold that gives an average degree of 10, plus the nearest neighbour of any patient left without an edge (2 edges, `forced = True`).
- Patients with a slide are those with both a frozen and a diagnostic slide (383), as in run 1, so that the validated and released graphs match.

## What an edge means
- **An edge means two patients have similar profiles in the hospital-centred shared space** (gene expression, methylation, miRNA, protein and the frozen slide, as available).
- It does **not** mean a shared outcome, a shared treatment response or a causal relation. Survival was not used and is not a goal of the graph.
- Cosine values are comparable only within this version.
- Forced edges are low confidence: they exist only so no patient is isolated.
- Patients with fewer modalities have slightly fewer edges (degree 7-8 with 3 modalities vs 10 with 5); every patient here has at least two modalities.

## Validation (held-out patients; the released edge rule rebuilt inside each held-out pool)
| Test (rule fixed beforehand) | Result | Passes |
| --- | --- | --- |
| R1 usable: beats the space trained on shuffled pairs | mean feature AUC 0.610 vs 0.579, difference +0.031 (0.012 to 0.049, hospitals resampled) | Yes |
| R1: features recovered (bar 0.60 random / 0.58 held-out hospitals, at least 8) | 16 of 35 (shuffled space 10; random vectors 95th percentile 1) | Yes |
| R2 hospital: same-hospital share of neighbours vs chance, held-out hospitals (<= 1.5) | 1.05 | Yes |
| R3 stability: neighbour overlap between two training seeds (>= 0.5) | 0.89 | Yes |
| R4 not worse than a raw-feature graph (lower bound > -0.02) | +0.001 (-0.009 to +0.016) | Yes |

Recovered features: mutations TP53, KDM6A, RB1, FGFR3, TSC1, CDKN1A; CDKN2A and RB1 deletion; E2F3, PPARG and MYC amplification; papillary; stage III-IV; pT3-4; positive nodes; immune/stromal high.

## Limits (read before using)
- **The aligned graph is not better than a graph on raw features** (same 16 features, mean AUC 0.610 vs 0.609). Its case is that one space holds all modalities, so a patient with a missing modality is still placed (missing-modality runs 10 and 19) and modalities can be retrieved from each other (runs 1 and 7), not that neighbours carry more biology.
- **Edges depend on which patients are in the cohort:** rebuilding on a random 80% of patients keeps 28% of the edges among them (Jaccard). Neighbourhoods are stable across training seeds (0.87-0.89), not across cohort samples. Treat single edges as suggestions, neighbourhoods as the unit.
- The 35 features shaped earlier design choices, so the feature AUCs are optimistic.
- Hospital centering of a new patient needs the patient's hospital; held-out hospital centering is transductive (uses the hospital's own mean).
- Hubness is mild (k = 10 occurrence skew 0.76, most frequent neighbour of 33 patients).
- One cohort (TCGA-BLCA). The four-cohort graph follows once CHIMERA is encoded.

## Feature calls in `patient_features.csv`
- Mutation: non-silent mutation in the TCGA-BLCA MAF, genes mutated in at least 3% of sequenced patients; patients outside the sequenced case list are `not profiled`, not wild-type.
- Copy number: GISTIC discrete calls; deletion = deep deletion (-2), amplification = high-level amplification (+2).
- Clinical: from the clinical table (papillary vs non-papillary; stage III-IV vs I-II; pT3-4 vs pT2; N1-3 vs N0).
- Immune/stromal: top vs bottom tertile of the mean z-score of 10 marker genes; the middle tertile is `middle tertile` (not called).
- Source: cBioPortal `blca_tcga_pub_2017`. Only features with at least 30 patients on each side are included (35).
