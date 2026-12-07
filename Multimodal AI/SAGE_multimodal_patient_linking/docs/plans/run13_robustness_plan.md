# Run 13: patient-level intervals, PTRC one slide per patient, purity (plan)

Nov 27 2026, written before running. Reviewed by three judges (all: "run with changes"); changes adopted where at least two agreed. Descriptive: no new pass rule except for C.

## A. Patient-level intervals for the headline retrieval claims
- Claims: BLCA gene↔frozen vs gene↔diagnostic slide; KIRC gene↔frozen vs shuffled; PTRC protein↔slide vs shuffled. Later also KIRC frozen vs diagnostic (same code).
- Per held-out patient and seed: own top-5 hit rate and reciprocal rank in 100 random pools of 20 (both directions). **The same pools for both arms** of each paired comparison. Patients averaged over seeds.
- Intervals: patient bootstrap (2,000, percentile) on random splits; **hospital cluster bootstrap** on held-out-hospital splits, with the number of hospitals reported; PTRC (3 sites): per-site values, no cluster interval.
- Reported: top-5 (lift) and reciprocal rank (top-5 is near its ceiling); fold-level mean and spread next to each interval. Intervals are conditional on the trained fold models.
- Settings as before: KEEP backbone, hospital centering (PTRC also not centered, as its headline), PCA 64, direct contrastive, 5 folds x 5 seeds. KIRC uses direct pairwise gene↔slide (K1 used the shared space), labelled.

## B. PTRC with one slide per patient
- One slide per patient drawn at random (per seed), used for training and testing; compared with the two-slide mean on the same patients, folds and pools.
- How alike a patient's two slides are: cosine and slide-to-slide retrieval.

## C. Tumour purity (BLCA; KIRC when its diagnostic slides are done) — runs after the lead's stability tests
- Purity: TCGA PanCanAtlas ABSOLUTE (open download).
- Unadjusted frozen-minus-diagnostic gain on the patients with purity (missing N reported); Spearman of per-patient gain with purity; gain after purity is regressed out of gene expression and both slide vectors inside training folds.
- **Rule (fixed now):** "purity explains the frozen gain" if, after adjustment, the gain falls by at least 50% AND its interval includes 0; otherwise "not explained by purity".
- Noted limit: purity also drives RNA, so adjustment removes real shared signal under either explanation.

## Order
A and B now; then the stability tests the lead asked for; then C.
