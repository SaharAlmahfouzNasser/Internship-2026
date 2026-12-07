# Run 19: missing modalities across cohorts (plan and rules)

Nov 27 2026, written before running. Reviewed by three judges (all: "run with changes" or a trimmed run); changes adopted where at least two agreed.

## Setting
One gene-hub star space (spokes: frozen/diagnostic-type H&E slide as in run 17, miRNA) trained across TCGA-BLCA, TCGA-KIRC, CPTAC-LUAD and HTMCP-CC, hospital-level standardization inside each cohort (best for transfer in run 17). Methylation and protein are left out here: each cohort measures them on a different platform (gene-level, 27K/450K, EPIC; different protein panels), so they cannot share one spoke without a separate harmonization. Units: log2(TPM+1) and log2(RPM+1). Patient-level 5-fold split stratified by cohort, 5 seeds; held-out patients are never seen in training. CHIMERA (slide + gene only) is added as a confirmation row once re-encoded.

## Primary: simulated drops within the same patients
Held-out patients with all three modalities; each subset (slide, gene, miRNA, slide+gene, slide+miRNA, gene+miRNA, all) forms the patient's vector as the mean of the present modality vectors, **re-normalized to unit length**, compared by cosine with the other held-out patients' full vectors. Score: tumour-state agreement of the 10 nearest neighbours (immune/stromal, proliferation, EMT; rank scores within each cohort, top vs bottom third; marker genes held out of the input), as **retained = (AUC_subset - 0.5) / (AUC_full - 0.5)**. Reported per cohort and pooled; neighbours from all cohorts and from other cohorts only. Baselines: random neighbours (0) and own-cohort-only neighbours.
**Usable** (as run 10): retained >= 0.70 with patient-bootstrap lower bound > 0.60, per cohort.

## Secondary
- **Real missingness:** patients who truly lack miRNA, their slide+gene vector, compared with the simulated slide+gene drop (a check of the simulation, not pooled with it).
- **Distance calibration:** nearest-neighbour cosine by number of modalities, with and without re-normalization.
- **Graph-entry thresholds:** each held-out patient is given a random modality count (1 = slide only, 2 = slide+gene, 3 = all). Edges = pairs above a cosine threshold. Global threshold: average degree 10 on calibration folds. Per-pair threshold by min(k): equal false-neighbour rate across min(k) on calibration folds. False neighbour = opposite state on an interferon signature (STAT1, IRF1, CXCL9, CXCL10, GBP1, IDO1, ...), held out of the input and **not** one of the scoring sets. Evaluated on disjoint test folds. Per-k thresholds are preferred if they lower the slide-only false-neighbour rate by >= 0.05 (absolute, bootstrap interval above 0), slide-only patients keep >= 50% of their edges (and at least one), and full patients change by <= 0.01.
- Retrieval of the missing modality itself: dropped (imputation by another name; it failed in run 10).

## Cost
ICE CPU, about 1-2 h. Smoke test first.
