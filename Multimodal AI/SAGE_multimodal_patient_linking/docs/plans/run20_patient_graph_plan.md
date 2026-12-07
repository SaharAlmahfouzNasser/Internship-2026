# Run 20: build the static patient graph (plan and rules)

Nov 27 2026, written before any code runs. Reviewed by three judges (all: "run with changes"); changes adopted where at least two agreed. Final version below supersedes the draft rules (draft kept in the file history only).

## Goal
A finished patient-to-patient graph that SAGE can load, built on the space our tests support, with the evidence for each design choice and honest limits. The link to the literature graph (entities) comes next and uses this graph's node attributes; it is not part of this run. Survival is not a goal for the graph (runs 1, 11, 14).

## What is already decided (from earlier runs, not re-tested)
- Space: gene-hub star space, spokes frozen slide, methylation, miRNA, protein; KEEP backbone, hospital centering, PCA 64, linear heads, direct contrastive (run 9 reference table; run 1 frozen > diagnostic).
- Patient vector: mean of the unit vectors of the modalities a patient has, re-normalized to unit length; no filling in (runs 10, 19).
- Edge rule: one global cosine threshold; each patient's modality count stored as a node flag (run 19: per-count thresholds not adopted).
- Harmonization across cohorts: per-cohort / hospital standardization, not Harmony (run 17, H3).

## Scope
- **G-BLCA (primary):** TCGA-BLCA, 411 patients, five modalities, frozen slide. The bladder literature graph is the link target, so this is the graph SAGE uses first.
- **G-X (four cohorts):** moved to a separate run after CHIMERA is encoded (judges).

## Build (the deliverable)
- Heads fitted on all patients (no outcomes or labels used), 5 training seeds; the released vector = mean over seeds, re-normalized (reduces seed noise).
- Edges: cosine above a global threshold set for an average degree of 10, plus each patient's single nearest neighbour so nobody is isolated (flagged as `forced`). Undirected; weight = cosine; also store each edge's rank for both ends.
- Files: see "Release files" below.

## Validation (honest numbers come from held-out graphs, not the released one)
Held-out pools from run 1's cross-validated embeddings (frozen-slide arm; 5 folds x 5 split seeds, random and held-out hospitals; heads, PCA and standardization fitted on training patients only; hospital centering of held-out patients uses their own hospital mean, which is transductive). In each pool the **released edge rule** is rebuilt: global threshold for average degree 10 within the pool plus a forced nearest neighbour for isolated patients. k = 5 nearest neighbours is reported as a bridge to earlier numbers only.
1. **Biology:** each patient's neighbour mean for each of the 35 explicit features of notebook 17, averaged over split seeds, against the patient's own value (AUC per feature). Intervals: patients resampled for random splits, hospitals resampled for held-out hospitals (as run 13).
2. **Hospital:** same-hospital share of neighbours vs chance (ratio).
3. **Stability:** neighbour overlap between two training seeds; 80%-subsample edge overlap of the released graph (descriptive).
4. **Controls:** space trained on shuffled pairs (main null, keeps each modality's own structure); random vectors (null for the feature count); raw-feature graph (same edge rule; similarity = per-modality cosine of the unit PCA vectors, averaged over the modalities both patients have, i.e. concatenated unit vectors; clarified before running: PCA spaces of different modalities cannot be averaged as vectors). The degree-preserving rewired graph is dropped (about 0.5 by construction).
5. **Reported:** degree and share of forced edges by modality count; biology with forced edges excluded; hubness (skew of how often each patient is a neighbour).

## Pass rules (fixed before running)
- **R1 usable:** mean feature AUC on held-out hospitals beats the shuffled-pair space (interval of the difference above 0), **and** at least 8 features recovered by the 07b bar (0.60 random, 0.58 held-out hospitals), **and** that count above the 95th percentile of the count from random vectors (100 draws).
- **R2 hospital:** same-hospital ratio <= 1.5 on held-out hospitals.
- **R3 stability:** mean neighbour overlap between two training seeds >= 0.5 (the released graph averages 5 seeds, so this is a floor).
- **R4 not worse than raw features:** lower bound of (aligned minus raw-feature graph) mean feature AUC on held-out hospitals > -0.02. If the aligned graph is not better, the README says so: then the case for the aligned graph is missing-modality tolerance and cross-modal retrieval, not neighbour biology.

## Release files (all names carry the version tag; written atomically)
`nodes.csv` (patient, hospital, modalities present and count, clinical fields), `outcomes.csv` (survival fields, kept apart so they are not used by accident), `patient_features.csv` (long: patient, feature, entity symbol, entity type, value, status called / not profiled, rule, source; the table the entity link will use; KG node IDs to be mapped once the KG's names are confirmed), `edges.csv` (source, target, cosine, rank at each end, forced), `embeddings.npy` + ids, `graph.graphml`, `manifest.json` (config, code and input hashes, seeds, threshold), `README.md` with an **edge meaning** section: an edge = similar profile in the hospital-centred shared space, not shared outcome or cause; forced edges are low confidence; slide-only patients have weaker edges.

## Limits stated up front
The 35 features shaped earlier design choices, so feature AUCs are optimistic. The four-cohort graph (G-X) moves to a separate run after CHIMERA is encoded.

## Cost
ICE CPU, about 1-2 h (validation reuses run 1's cached cross-validated embeddings). Smoke test first.
