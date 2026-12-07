# Run 11: text-anchored alignment and fusion on the reference folds (plan and rules)

Nov 27 2026. Fills the two gaps of the run 9 reference table. Design reviewed by three judges before any code ran (all three: "run with changes"); changes adopted where at least two agreed. Nothing has been run.

## Part A: text-anchored alignment (retrieval)

Same 378 TCGA-BLCA patients, folds (5 folds x 5 seeds, random and held-out hospitals), pools (20 and 76), centering and reduction as run 9. Pairs: gene with frozen slide (judged), gene with diagnostic slide, gene with methylation (guard), gene with miRNA (descriptive).

Arms (one primary, fixed now):
1. **Reference:** direct contrastive (recomputed on the same folds).
2. **Text-anchored, BGE (primary):** gene and the other modality are each trained only to a frozen BGE-large embedding of the patient's base clinical sentence (age, sex, race, subtype, stage, grade, T/N/M, sample type, TMB, smoking; missing fields are left out of the sentence). Text centered with the training-patient mean, reduced to 64 PCA components fitted on training patients, re-normalized. Same epochs, learning rate, weight decay and dropout as the reference; no tuning for either.
3. **Shuffled-text control:** as 2, with sentences permuted across training patients.
4. **Structured clinical anchor:** as 2, but the anchor is the same fields as numbers (age and log TMB z-scored with training statistics, missing = training median plus a missing flag; categories one-hot with an "unknown" level), no language model.
5. **Text ceiling (no training):** retrieval with the test patients' text embeddings on both sides (ties broken at random). Shows how far a perfect text anchor could separate patients.

Cut by majority: GatorTron, the trainable text projection, a direct + text auxiliary-loss hybrid (possible later, exploratory).

Also reported: number of distinct sentences and the effective rank of the text matrix; **stage-matched pools** (distractors from the query's own pathologic stage, groups of at least 10 test patients, pool min(20, group)); held-out hospitals separately.

**Rule (run 9's, unchanged):** an arm replaces the reference if its top-5 gain is >= 0.03, positive in >= 80% of folds, pool 20, random AND held-out hospitals, on gene-frozen slide, and it does not lose >= 0.03 on gene-methylation. Only arm 2 can replace; arms 3-5 are controls. Any winner needs a fresh-split confirmation.

## Part B: fusion (survival)

Same Cox benchmark as before: 377 patients, 169 deaths, clinical = age, stage, high grade, sex; penalized Cox (1.0); 5 folds x 5 repeats (same KFold seeds). **Every alignment and reduction is fitted inside each outer training fold** (no patient in a test fold is seen by any embedding step). Every row except late fusion adds the first 10 principal components of its fused vector (equal budget).

Rows:
1. Clinical only
2. Gene alone (site-centered)
3. Frozen slide alone (site-centered)
4. **Mean of the aligned gene and slide vectors (current method)**
5. Concatenation of gene PCA 64 and slide PCA 64 (standardized)
6. Late fusion: per-modality Cox on 10 components (no clinical), training risks from an inner 5-fold split; final model = clinical + the mean of the two standardized risk scores (clinical counted once)
7. Random 64-d control
8. Mean of aligned vectors fitted on all patients (the old way; shows what transductive fitting changes)

CoMM dropped (never beat the aligned vector; already on the page).

**Rules:** a fusion row replaces row 4 if it beats it by >= 0.02 C-index in >= 80% of the 25 folds (conservative: per-fold noise is about 0.04). A row "adds signal" only if it beats clinical only AND the random control by that rule. **Simplicity rule:** if concatenation or late fusion is within 0.01 of row 4, the simpler method is preferred. Paired mean differences are reported with a 95% interval from a bootstrap over folds (approximate, folds overlap across repeats).

## Cost

ICE CPU, about 1-3 h. Smoke test on one seed first, not read against the rules. Results `~/scratch/runs_nov27/run11`, saved with `safe_io`.
