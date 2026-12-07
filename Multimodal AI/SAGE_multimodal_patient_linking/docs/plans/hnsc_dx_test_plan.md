# TCGA-HNSC frozen vs diagnostic slides (HD1): plan and rules

Written 2026-11-30, before any HNSC file is downloaded. Three judges review it; changes adopted where at least two agree; the final rules go in "Final version" at the end and supersede the draft.

## Why
BLCA (run 9) and KIRC (run 15, KD1 passes) showed that frozen slides align better with RNA than diagnostic (FFPE) slides. A frozen slide is cut from the same tissue block as the RNA sample. HNSC is the third TCGA cancer, chosen by the judges on Nov 27 (after KIRC). It adds a cancer with a strong biological split (HPV-positive vs negative), anatomical sites (oral cavity, oropharynx, larynx), and many hospitals.

## Data (GDC, open; queried Nov 30)
- Slides:
  - 791 frozen ("Tissue Slide") files, 93 GB, 520 patients;
  - 472 diagnostic files, 456 GB, 450 patients;
  - 447 patients have both.
- RNA: STAR gene counts (one primary-tumour aliquot per patient, as for KIRC), plus clinical and biospecimen files.

## Patients and slides (fixed now)
- Queue: the 447 patients with both slide types and a primary-tumour RNA aliquot, shuffled once (seed 0) and stratified by hospital (tissue source site). The analysis set is the **first 250** in the queue. N = 250 is locked and is not changed after any result.
- Slides:
  - **frozen:** one per patient, the slide whose barcode matches the RNA sample's portion (same sample, e.g. `-01A`), or else the smallest file;
  - **diagnostic:** one per patient, the first by sorted file name.
- Failed downloads, segmentations or encodings are dropped, not replaced, and listed.

## Pipeline (same as KIRC)
- TRIDENT (same checkout), hest segmenter with artefact and pen-mark removal.
- 20x / 256 px, max 20,000 tiles, no stain normalisation.
- UNI and KEEP, offline weights.
- V100 with the stain_enc_v100 environment.
- Native magnification and microns per pixel recorded per slide.

## Analysis (same as KD1)
Gene vs frozen slide and gene vs diagnostic slide on the same 250 patients, folds and seeds:
- 5 folds x 5 seeds;
- random and held-out hospitals (hospitals grouped into 5 folds);
- hospital centering inside each training fold;
- KEEP; PCA 64; direct contrastive;
- pools of 20 and the whole test fold.

**Primary rule (HD1):** frozen minus diagnostic top-5 gain ≥ 0.03 at pool 20, positive in ≥ 80% of folds, for both random and held-out hospitals, with KEEP. Same rule as KD1.

Reported with it:
- paired bootstrap 95% interval of the gain (over patients);
- shuffled-pairs null;
- UNI and CCA;
- top-1 and whole-fold pool;
- frozen and diagnostic lift over chance.

Confound checks (secondary):
- tile-count-matched subsampling (5 seeds, at most 500 tiles);
- RNA-plate centering and held-out plates;
- HPV status (from the clinical files or the TCGA PanCancer HPV calls, if available without a new account) and anatomical site: the gain reported within HPV-negative patients, and site as a stratifier;
- tile counts, magnification, percent tumour nuclei.

## Execution and space (ICE scratch: 86 GB free of 300 GB on Nov 30)
- RNA, clinical and biospecimen first (about 2 GB).
- Pilot: the first 10 queue patients, both slide types (about 12 GB), to time the V100 and test verify-then-delete.
- Batches of about 50 GB: download (CPU job, md5 checked) → segment + encode (GPU) → verify features (one file per slide, shapes, no NaN, tile count matches coordinates) → delete that batch's raw slides (originals stay public on the GDC) → next batch.
- Total download for 250 patients is about 300 GB, never more than about 60 GB on disk at once.
- Nothing else in scratch is deleted.

## Release
`phoenix_results/run25/` with HD1 verdict, per-fold tables, bootstrap, confound checks, dropped list, tile table, README.

## Final version (after the judges, Nov 30; supersedes the draft above)
All three judges: "run with changes". Adopted where at least two agreed; verified facts marked "fact".

**Facts.**
- (fact, B; checked `run15_kirc_dx.py:56`, `bridge_utils.py:33`) Hospital centering subtracts each hospital's mean over **all** analysed patients before the folds are made, held-out hospitals included. Hospitals with fewer than 5 patients are left uncentered. It uses no labels. HNSC keeps this exactly, for comparability with KIRC. The draft's "inside each training fold" was wrong, and the KIRC plan carries the same wrong wording, which is to be corrected.
- (fact, B; `run15_kirc_dx.py:74`) **HD1 as code:** per scheme, `mean gain ≥ 0.03 AND share(fold gain > 0) ≥ 0.80`, with KEEP, direct, pool 20. Must pass for both random and held-out hospitals. It is not "each fold ≥ 0.03".

**Changes adopted.**
1. **Slide and RNA choice, fixed on the queue before any download (A, B, C).**
   - RNA: a primary-tumour aliquot (`-01`, never `-06`/`-11`); if several, by vial, then plate, then barcode.
   - Frozen slide:
     - same sample and vial as the RNA (`-01A`);
     - then section TS1, then BS1, then any other TS/BS;
     - ties broken by file name.
   - No "smallest file" fallback, and never a normal (`-11`) slide.
   - Diagnostic slide: `-01`, first by file name.
   - The rule that chose each slide is logged.
   - A patient with no matching tumour frozen slide is excluded before the queue is cut, and listed.
2. **What a fail means, fixed now (A, B, C).**
   - Detectable effect: at N = 250, about 60% power at a true gain of 0.05 and over 90% at 0.07 or more (simulated from KIRC's fold spread; optimistic, because the 25 fold-seeds are near 5 independent folds).
   - A fail is reported as "no frozen advantage of about 0.07 or more in HNSC". The frozen claim is then restated as cancer-dependent, 2 of 3 cancers (BLCA, KIRC pass; HNSC does not). A fail does not mean frozen and diagnostic are equal.
3. **HPV and site: one fixed source, descriptive estimates only (A, B, C).**
   - HPV source, in this order:
     1. the TCGA PanCancer Atlas HPV calls from the GDC publication page (no account needed);
     2. else GDC clinical p16/ISH.
   - Missing status stays missing.
   - Two pre-registered descriptive estimates, each with a bootstrap 95% interval and no pass/fail:
     - (a) the gain in HPV-negative patients;
     - (b) the gain in oral-cavity patients, the TCGA baseline for the collaborator's oral-cavity data (C).
   - HPV-positive patients (about 10–15%) are counted and listed, with no estimate.
   - If fewer than 100 HPV-negative or 80 oral-cavity patients can be evaluated, that estimate is labelled underpowered.
   - Site is otherwise a stratifier only.
   - The primary rule never moves to a subgroup.
4. **Hospital balance (A, B, C).**
   - Before locking, report hospital counts and the held-out fold sizes.
   - Every held-out-hospital fold must have at least 30 test patients (grouped split by size). If not, the held-out scheme is reported as underpowered, and HD1 rests on the random scheme with that caveat.
   - The 5 seeds are stated to be near-replicates in the held-out scheme.
   - Per-fold gains are also reported averaged over seeds (5 values per scheme).
5. **Bootstrap level (A, B).** The verdict's interval for the held-out scheme is the hospital-cluster bootstrap; for the random scheme, the patient bootstrap.
6. **Drops (B, C).**
   - No replacement.
   - If more than 10% of patients (more than 25) are dropped, HD1 is reported as compromised, with dropped vs kept compared on hospital, HPV and site.
   - Drop and no-tissue rates are reported by hospital and slide type.
7. **Disk safety (C; the user's standing rule on space).**
   - Hard stop: no new download while free scratch is under 25 GB, checked before each file.
   - Each batch's features are verified and copied to Phoenix before that batch's raw slides are deleted.
   - A manifest of every deleted file (GDC UUID, md5, verification result) is kept, so any slide can be downloaded again.
   - Features are budgeted (up to about 140 MB per slide for UNI + KEEP).
   - Nothing else in scratch is touched.

**Kept from the draft:** N = 250 locked (judge C: justified now that the oral-cavity estimate is pre-registered); tile-count-matched check; RNA-plate centering; tumour content and magnification as recorded covariates; pilot of 10 patients.

**Not adopted (one judge only):**
- an "uninformative" outcome if both arms are near chance (A; partly covered by change 2);
- tumour-content tertiles as a pre-registered split (A);
- magnification as a stratifier (A);
- encoding both TS and BS (A);
- encoding frozen slides for all 520 patients (C);
- going to N = 447 (B);
- the HNSC confidence-score retest (C).

## Addendum (Nov 30, before any HNSC analysis; definitions only)
- **HPV source:** per the fixed order, PanCancer Atlas calls first. A search did not find a per-patient PanCancer Atlas HPV file on the GDC publication page (the cBioPortal "Subtype" column's source is undocumented), so the fallback applies: **GDC clinical `hpv_status_p16` and `hpv_status_ish`** (nationwidechildrens clinical_patient_hnsc).
  - HPV-positive: either test Positive.
  - HPV-negative: at least one test Negative and none Positive.
  - Otherwise missing.
  - Across all 528 patients only about 130 have a result, so the HPV-negative estimate is expected to fall under the 100-patient floor and be labelled underpowered.
  - The biospecimen auxiliary `hpv_status` field is reported as a descriptive cross-check only.
- **Oral cavity** (`anatomic_organ_subdivision`): Oral Tongue, Floor of mouth, Oral Cavity, Buccal Mucosa, Alveolar Ridge, Hard Palate, Lip. Oropharynx, base of tongue and tonsil are not oral cavity.
- **RNA matrix:** GDC STAR `tpm_unstranded`, log2(TPM + 1), protein-coding genes, as for KIRC.
- **Slide types:** frozen and diagnostic features share one folder. The type is read from the barcode: TS/BS sections are frozen, DX is diagnostic.
