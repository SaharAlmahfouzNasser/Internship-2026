# Run 27i: does the shared space help a patient who has only a slide? (plan and rules)

Dec 1 2026, written before any code runs. Three judges reviewed the draft. All three said "run with changes" and agreed the test is worth running, because either outcome changes the SAGE design for cohorts without omics. Changes are adopted where at least two judges agreed. **The Final version supersedes the draft below it.**

## Final version (after 3 judges)
**Reference set (all three judges).** The cache holds only held-out pools (about 80 patients in BLCA), so every primary arm uses the same reference set: the other patients in the held-out pool who have a slide, excluding the query patient.
- **Arms 1 and 1b** search those candidates.
- **Arm 2** searches those candidates.
- **Arms 3 and 3b** are trained leave-one-out on those candidates.
- A version of arm 3 trained on the fold's training patients (about 330) is reported as a **practical ceiling** only, never as a test of the space.

**Arms (fixed settings, chosen now, no tuning):**

| Arm | Representation | Readout | Role |
| --- | --- | --- | --- |
| 1 | patient's shared-space slide embedding vs candidates' full patient vectors | 10 nearest, share carrying the call | the claim for the space (cross-modal matching) |
| 1b | shared-space slide embedding vs candidates' shared-space slide embeddings | 10 nearest | isolates the RNA-trained slide projection |
| 2 | raw slide PCA (the cached whitened PCA 64) vs candidates' raw slide PCA | 10 nearest | same readout, no shared space |
| 3 | raw slide PCA | L2 logistic regression, C = 0.1, class-balanced, leave-one-out on the candidates | strongest simple baseline |
| 3b | shared-space slide embedding | same logistic regression | isolates the space under a classifier readout |
| ceiling | raw slide PCA, training patients | same logistic regression | practical ceiling, reported only |
| upper | patient's full patient vector vs candidates | 10 nearest | upper reference, reported only |

**Checks before scoring:**
- The ceiling arm's training data are rebuilt with `J.prep_fold` on the same `A.make_splits` folds.
- The rebuilt test slide PCA must equal the cached `Xte["slide"]` (and `ite["slide"]`) in every fold, or the run stops.
- KIRC's cache (`run_kirc_k1.py`: frozen slides, the same `fold_record`, random and held-out-hospital folds) is checked for the same keys.
- Hospital centering runs on the whole cohort before splitting (transductive). This affects all arms equally and is stated in the write-up.

**Calls:**
- Rule calls: BLCA mutations and deep copy number; KIRC mutations and deep copy number.
- Only calls with at least 10 positives among profiled patients with a slide are used.
- Mutation and copy-number groups are reported separately; the pooled mean is primary.

**AUC:** per call, on per-patient scores averaged over the 5 split seeds, pooled across held-out patients (as run 20). The within-fold AUC averaged over folds and the spread over seeds are also reported.

**Rules (held-out hospitals, hospital bootstrap, 1,000 draws):**
- **Moot check:** if arm 3's mean AUC lower bound is ≤ 0.5, the slide carries no usable molecular signal in this setting, and the question is moot.
- **S1 (BLCA), arm 1 minus arm 2 and arm 1 minus arm 3:**
  - **helps:** both lower bounds > 0;
  - **no added role:** both upper bounds < +0.02;
  - otherwise **inconclusive**.

  Requiring both differences is an intersection test, so no multiplicity correction is applied; per-call AUCs are uncorrected and labelled as such.
- **S2 (KIRC): descriptive.** Same differences with intervals. KIRC has few calls, so a fail reads "not replicated / underpowered", not "bladder-specific".
- **RNA-visibility caveat (all three judges):**
  - The slide head was trained to match RNA, and copy-number and some mutation states show up in RNA.
  - A pass means the slide gains RNA-derived signal through alignment: legitimate transfer, not leakage.
- **Descriptive:**
  - arms 1 and 2 with neighbours restricted to other hospitals;
  - arm 3b vs arm 3;
  - arm 1 vs arm 1b;
  - the ceiling and upper references;
  - random splits.

**If the result is "no added role":** the slide-only path in the SAGE design note and topic 6 on the Dec 3 page change. Cohorts without omics would use a plain slide classifier, with no shared space.

---

# Draft (superseded by the Final version above)

## Why
SAGE's main input will be the patient's own measured features (mutation and copy-number calls, pathology). A patient with only a slide has none of the molecular ones. The one remaining argument for the shared space is that it puts such a patient next to well-measured patients, whose measured features can then be used. If a plain classifier from the slide does as well, the shared space adds nothing for this use.

## Data
- **TCGA-BLCA (primary):** run 1's cached cross-validated embeddings (frozen slide arm, 5 folds × 5 split seeds, random splits and held-out hospitals; heads, PCA and centering fitted on training patients only).
- **TCGA-KIRC (replication):** `TCGA-KIRC/results/full/embeddings.pkl`, same recipe.

Patients are held out in each fold, and each held-out patient's own calls are never used to predict that patient.

## Targets
The patient's own measured calls:
- **BLCA:** 23 mutations and 7 deep copy-number calls (run 20 / run 27 Part A features).
- **KIRC:** 4 mutations and 1 deep copy-number call (run 27 Part B), plus the 6 shallow arm-level calls, reported separately.

Unprofiled patients are excluded per feature.

## Arms
All arms use the patient's frozen slide only, and are evaluated on the same held-out patients (those with a slide).
1. **Shared space:** the patient's slide embedding in the shared space is compared with every other pool patient's full patient vector (all the modalities they have). The prediction for each call is the share of the 10 most similar patients who carry it.
2. **Raw slide neighbours:** the same, but similarity is the cosine between raw slide PCA vectors (fitted on training patients), against other pool patients' slides. This is the same procedure without the shared space.
3. **Direct classifier:**
   - one L2 logistic regression per call (C = 1, class-balanced);
   - trained on the fold's training patients: slide PCA 64 fitted on training slides, with centering as in the space;
   - applied to the held-out patient's slide.

   This is the strongest simple baseline.
4. **Base rate:** prevalence among the fold's training patients (AUC 0.5 by construction; reported for calibration).
5. **Upper reference (not a comparator):** arm 1 with the patient's full patient vector instead of the slide only.

## Metric
Per call, AUC of the prediction against the patient's own value. Per-patient predictions are averaged over split seeds first, as in run 20.

**Summary:** mean AUC over the rule calls (mutations and copy number). Intervals by hospital bootstrap (held-out hospitals, primary) or patient bootstrap (random), 1,000 draws.

## Rules (fixed now)
- **S1 (primary, BLCA, held-out hospitals):** the shared space beats both raw slide neighbours and the direct classifier. Each difference (arm 1 minus arm 2, and arm 1 minus arm 3) needs a lower bound above 0.
- **S2 (replication, KIRC, held-out hospitals):** the same two differences, with lower bounds above 0.
- **Reading:**
  - S1 and S2 pass: the shared space does help slide-only patients. It earns a place in the SAGE design for cohorts without omics.
  - S1 fails: a plain slide classifier is enough. The shared space has no role for this use, and topic 6 is answered without it.
  - S1 passes and S2 fails: bladder-specific, reported as such.

## Reported, no rules
- per-call AUCs for every arm;
- the upper reference;
- random splits;
- the KIRC shallow calls;
- how far each arm is from the upper reference.

## Cost
CPU only, cached embeddings. The direct classifier needs slide PCA refitted per fold from the stored slide matrix: 50 folds × about 30 calls of logistic regression. Under an hour on ICE.
