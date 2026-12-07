# Pair-consistency score: test plan and pass rules (v2)

Nov 25 2026. Nothing has been run. Freeze the rules before the first run.
v2 applies the four "must" fixes: HEST comparison groups; a tumour-matched control in CHIMERA; power, patient bootstrap and one primary outcome per test; simple baselines and a new name.

## What the score is, and is not

It measures whether a patient's RNA and slide **fit together**. It is not a probability, and it does not prove they come from the same region. We may call it evidence of region match only where Tests A and B pass.

Two parts, kept separate:

1. **Documented tier (metadata).** 1 same section (HEST); 2 adjacent section or same block (TCGA frozen, PTRC); 3 same slide with RNA region marked (CHIMERA); 4 same tumour, different or unknown block (TCGA diagnostic); 5 undocumented.
2. **Learned score (data).** For undocumented cases, only if it passes.

## Computing the score

1. Train the gene-slide aligner on training patients only (five folds x five seeds, whole patients held out).
2. For each held-out patient, z-score their RNA-slide similarity against other held-out patients **in the same comparison group and the same fold and seed**. Do it in both directions and average.
3. Average over seeds. One score per pair, then **one unit per patient group** for all inference.

z-scores replace percentiles, which tie and are too coarse in small groups.

**Comparison group:** same organ and same preparation type. An organ needs at least 15 patient groups overall **and** at least 5 in the held-out fold; folds are stratified by organ. Smaller organs are excluded from the primary test and reported separately. Report how many sections remain **before** looking at scores. **Stop and redesign if fewer than 80 patient groups remain.**

## Statistics used throughout

- Primary inference: **bootstrap over patient groups** (2,000 resamples), 95% interval. Fold counts are descriptive only, because folds reuse patients.
- Shuffled control: 200 permutations of the training pairs, compared with their own distribution. No fixed 0.45-0.55 window.
- One primary outcome per test. Everything else is secondary and reported.
- Tests run in the order A, B, C. Each is read only if the one before passed.
- A formal pass on A and B is a conjunction, so no extra correction is applied.

### Approximate power (80% power, one-sided 5%)

| Test | Units | Smallest effect we can expect to see |
|---|---|---|
| A, paired | about 160 patient groups (fewer after exclusions) | right in about 60% of groups |
| A, single pairs | 160 vs 160 | AUC about 0.58 |
| B, paired | 162 patients | higher inside in about 60% of patients |
| C, correlation | about 300 patients | partial correlation about 0.14 |
| D, survival | 169 deaths | not adequately powered for a small gain |

These are normal approximations that ignore fitted-model variability. With 80 groups, A needs about 64% (paired) or AUC 0.61.

## Baselines (every test)

The score must beat each of these on the same units:
- tile count or tissue area
- tumour content where available (TCGA purity; HEST/CHIMERA if annotated)
- raw PCA features with CCA instead of contrastive training
- slide "typicality": similarity of the slide to the group mean, ignoring RNA

**Baseline rule:** the bootstrap interval for (score minus best baseline) excludes 0 on the primary outcome.

## Test A: HEST

- **Primary (paired):** for each patient group, score(same half) - score(other half of the same section), averaged over its halves. **Pass:** positive in >= 65% of groups, bootstrap lower bound > 50%, baseline rule met, permutation p < 0.05.
- Secondary: single-pair AUC same vs other half; AUC same half vs other patient of the same organ; other sections of the same patient if at least 30 patients have them.

The existing 87% compared two complete pairings per section and counted sections, not patients. It is not evidence that a single pair can be judged.

## Test B: CHIMERA

Same slide, same RNA, same tile count (10 draws); only the tiles change. One aligner trained on all-tissue vectors.

| Arm | Tiles |
|---|---|
| Inside | RNA region |
| **Tumour outside (control)** | tumour tiles outside the RNA region |
| Any tissue outside | secondary |

- **Primary:** inside vs tumour outside, paired. **Pass:** inside higher in >= 62% of patients, lower bound > 50%, baseline rule met.
- **If tumour annotation is not available, Test B is inconclusive on region.** Inside vs any tissue may only show tumour vs non-tumour. Do not build a tumour label from the same UNI features used in the score.
- First step: check what masks CHIMERA provides.

## Test C: does it predict something it was not built from? (TCGA)

- Score from gene-slide only. Outcome: the patient's protein (RPPA)-slide retrieval rank from a separately trained aligner on different folds.
- All patients, continuous: regression of rank on score, adjusted for hospital, tile count, stage and purity. Frozen and diagnostic separately.
- **Primary:** partial correlation in **frozen** slides. **Pass:** >= 0.15 and lower bound > 0. Diagnostic is secondary.
- RNA and protein are correlated, so circularity is reduced, not removed.

## Test D: is it useful? (exploratory)

Cohort-level first: does the mean score per cohort track the documented tier and the lift? Descriptive, few cohorts.

Per-patient gating is exploratory only, because it cannot be powered here and a low score may be real heterogeneity. If run, the primary outcome is C-index, gated minus always, with random gate and never as controls. Slides are **flagged**, not removed, in any clinical-facing output.

## Thresholds

0.75 and 0.5 are placeholders from discussion and are not used.

## Decision table

| Result | Action |
|---|---|
| Too few groups in A | Redesign before reading any score |
| A fails | Documented tier only; report lift by tier |
| A passes, B inconclusive or fails | Pair-consistency diagnostic; no region claim |
| A and B pass, C fails | Region diagnostic per cohort; not used per patient |
| A, B and C pass | Report next to each patient; confirm once on a locked cohort (candidate: a TCGA cancer not used here; PTRC was used for replication on Nov 26, so it is no longer untouched) |

## Still to do (the "should" list)

Pathologist input on tumour and region labels; noise test; second modality pair (protein-slide in PTRC); slide-quality check for frozen sections; a stated use in SAGE.

## Cost

CPU on ICE, no new downloads expected. Confirm HEST `st` and feature files are still there. Save with `safe_io`; smoke test on two folds, not read against the rules.

---

## Log, Nov 25: Test A stopped before any score was read

Step 0 counts (HEST, 194 sections, 160 patient groups):
- Organ + preparation with >= 15 groups: bowel FFPE 51, kidney (preparation not recorded) 24. Total **75, below the minimum of 80: stop rule triggered.**
- Organ alone: bowel 59, kidney 24, brain 20 = 103, but kidney and brain have about 4 groups per fold with five folds (minimum 5).
- Preparation is blank for 49 sections. 101 sections have no patient ID and were treated as separate patients; their independence is unverified.

Second problem, found on review: the paired primary (same minus other half, averaged over a section's two halves) is the same statistic as the earlier 87% result, so it would pass by construction.

**v3 (signed off Nov 25, before any score was read; folds are stratified by patient group):**
1. Organs: bowel, kidney, brain; matched on organ only; **four** folds stratified by organ. Bowel FFPE alone as a sensitivity check.
2. Primary: **single-pair AUC**, same half vs other half, on z-scored scores. Pass: AUC >= 0.62, lower bound of a patient-group bootstrap > 0.55, baseline rule and permutation test as in v2.
3. Report a second bootstrap by **study**; if it crosses 0.50, call the result study-dependent.
4. The paired result is reported as already known, not as a test.
5. Blank-ID sections: repeat the primary without them if at least 40 groups remain.

### Result, Nov 25 (job 7306313): TEST A FAILED
Single-pair AUC 0.571 (patient-group interval 0.547-0.600; by study 0.526-0.636). Needed >= 0.62 and lower bound > 0.55. Permutation p = 0.005 (null mean 0.500) and better than CCA (0.540; difference interval +0.010 to +0.052): both met.
Same half vs other patient 0.966, other half vs other patient 0.966: the score recognises the section/patient, not the region within it.
By organ: bowel 0.634, kidney 0.537, brain 0.512 (descriptive). Without blank IDs 0.547 (44 groups). UNI 0.552. Paired share correct 0.85 (already known).
Decision table row: A fails -> use the documented tier, report lift by tier; no per-patient score. Tests B-D are not run.
