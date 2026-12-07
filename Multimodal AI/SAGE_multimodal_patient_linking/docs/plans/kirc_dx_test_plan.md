# TCGA-KIRC frozen vs diagnostic slides (KD1): plan and rules

Written 2026-11-26 23:33 EST, before any diagnostic slide was downloaded or encoded. Design reviewed by three judges (all: "run with changes"); changes adopted where at least two agreed.

## Patients and slides (fixed now)
- Queue: the 493 KIRC patients with encoded frozen slides, shuffled once (seed 0) stratified by hospital (`kirc_dx_queue.csv`). The analysis set is the **first 250** in the queue with a diagnostic slide. N = 250 is locked: it is not changed after any diagnostic result. (Continuing to 493 is allowed only if decided before any diagnostic result, on throughput alone.)
- One diagnostic slide per patient; if several, the first by sorted file name (not by size).
- Failed downloads, segmentations or encodings are **dropped, not replaced**, and listed. The analysis uses patients with both slide types.

## Pipeline (same as the frozen slides)
TRIDENT (same checkout) hest segmenter with artefact and pen-mark removal, 20x / 256 px, max 20,000 tiles, no stain normalisation; UNI and KEEP, offline weights. Run on a V100 with the stain_enc_v100 environment (same torch version, CUDA 12.6 build). Native magnification and microns per pixel recorded per slide.

## Analysis (same as BLCA region match)
Gene vs frozen slide and gene vs diagnostic slide on the **same 250 patients, folds and seeds** (5 folds x 5 seeds; random and held-out hospitals, hospitals grouped into 5 folds). Hospital centering inside each training fold; KEEP; PCA 64; direct contrastive; pools of 20 and the whole test fold.

**Primary rule (KD1):** frozen minus diagnostic top-5 gain >= 0.03 at pool 20, positive in >= 80% of folds, random AND held-out hospitals, KEEP.

Reported with it: paired bootstrap 95% interval of the gain (over patients); shuffled-pairs null; UNI and CCA; top-1 and whole-fold pool; frozen lift on the 250 next to the 493-patient value (3.52 / 3.39).

Confound checks (secondary):
- **Tile-count matched:** each patient's two slides subsampled to the same number of tiles (the smaller of the two, at most 500), 5 subsampling seeds, mean-pooled again.
- **RNA-plate centering** (GDC aliquot plate) instead of hospital, and plates held out, as in BLCA.
- Tile counts and native magnification of both slide types; percent tumour nuclei from the biospecimen files as a stratifier if available.

## Execution
- Pilot: first 10 queue slides (~10 GB), to time the V100 and test verify-then-delete.
- Then batches of about 50 GB: download (CPU job, md5 checked) -> segment + encode (GPU) -> verify features (one file per slide, shapes, no NaN, tile count matches coordinates) -> delete that batch's raw diagnostic slides (originals stay public on the GDC) -> next.
- Space: raw KIRC frozen slides (about 88 GB) are deleted only after their UNI and KEEP features are verified for all 493 encoded slides; the 15 slides with no tissue found are kept.

## Correction (Nov 30, found by a judge during the HNSC plan review; no result changes)
Line "Hospital centering inside each training fold" was wrong. The code (`run15_kirc_dx.py:56`, `bridge_utils.site_center`) subtracts each hospital's mean over **all** analysed patients before the folds are made, held-out hospitals included (hospitals with fewer than 5 patients left uncentered). It uses no labels, and it is the same for both slide arms, so the frozen-minus-diagnostic contrast is unaffected. The held-out-hospital numbers are transductive in this sense. The text is corrected here rather than edited above, so that the pre-registered version stays visible.
