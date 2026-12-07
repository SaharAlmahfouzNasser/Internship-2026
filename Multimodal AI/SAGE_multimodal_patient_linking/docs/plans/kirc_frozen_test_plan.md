# TCGA-KIRC frozen slides: download and pass rules (option A)

Nov 25 2026. Download approved (about 99 GB, GDC to ICE scratch). Nothing has been run. K1 approved Nov 25, before any analysis run. Download done Nov 25 (job 7326778: 4,736 files, md5 checked, 0 failed).

## Data (fixed list: `sage_phoenix_notebooks/kirc_manifest.json`)

- 508 patients: primary tumour with a frozen (TS/BS) slide, a diagnostic slide in the GDC (not downloaded), RNA and methylation.
- One frozen slide per patient, the **smallest** file (91.9 GB in all). Picking by size keeps the download near the approved size but can favour slides with less tissue (smallest file 14 MB). Checked at encoding: tile count per slide, reported before any result.
- Omics and clinical: RNA (STAR counts), methylation beta, miRNA, RPPA, mutations (MAF), clinical and biospecimen supplements: 6.8 GB.
- Total 4,736 files, 98.7 GB. Saved to `~/scratch/TCGA-KIRC/raw`, md5 checked, resumable.

## Found while building the list

- **Methylation is on two arrays:** of the 508 patients, 212 have only the 27K array, 293 only the 450K, 3 both. Primary: probes on both arrays (about 25,000). Sensitivity: 450K patients only.
- The BLCA loaders read cBioPortal files; KIRC comes in GDC format, so the run needs new loaders (RNA, methylation, miRNA, RPPA, clinical). The loaders are checked on counts and IDs before any score is read.

## Pipeline (same as run 1, frozen arm)

KEEP backbone, TRIDENT 20x/256 px, same encoder weights (offline `stain_ice/hf_cache`). Gene hub; spokes frozen slide, methylation, miRNA, RPPA; hospital centering; PCA 64; 64-d; 300 epochs; five folds x five seeds; random and held-out hospitals.

## Rules (K1 approved Nov 25, fixed before running)

1. **K1, alignment works (primary):** gene to frozen slide top-5 at pool 20 beats the shuffled-pairs control by >= 0.03 in >= 80% of folds, under random AND held-out hospitals.
   Read as in run 1 R1: mean gain >= 0.03 AND gain positive in >= 80% of folds (fixed Nov 25 before encoding finished). The share of folds with gain >= 0.03 is also reported.
2. **K2, survival (secondary):** same as run 1 R2: the aligned vector beats the random control by >= 0.02 C-index, positive in >= 80% of folds, and the same against omics only. Few deaths in KIRC (about 170 expected) so a fail is likely underpowered and is reported as such.
3. **Descriptive:** lift for every modality pair next to the BLCA frozen numbers; same-hospital ratio; tile counts.

**"A works" = K1 passes.** Only then do we propose downloading diagnostic slides for 250 of these patients (about 231 GB, batched) for frozen vs diagnostic.

## Steps and cost

1. Download: ICE CPU job, about 2-6 h depending on the GDC.
2. Segmentation, coordinates and encoding: ICE GPU, about 3 h (scaled estimate, not measured). Needs a GPU session.
3. Loaders and run: ICE CPU, about 1-2 h.
4. Slides stay until encoding is checked; deleting them afterwards needs a separate OK.

---

## Result, Nov 25 (encoding job 7328131, analysis job 7332632): K1 PASSED, K2 failed

- Encoding: 508 slides segmented, 15 with no tissue found (11 hospital B0, 4 BP; sizes 14-216 MB, so not mainly the smallest-file choice). 493 encoded; tiles per slide median 3,155, 5th percentile 559, 4 slides under 100.
- Patients 493 from 18 hospitals (gene 493, methylation 493, miRNA 475, RPPA 438).
- **K1:** gene <-> frozen slide top-5 at pool 20, star minus shuffled: random +0.632 (positive in 25/25 folds), held-out hospitals +0.609 (25/25). Lift 3.52 random, 3.39 held-out (shuffled 0.99 / 0.95). PASS by a wide margin; the 0.03 bar was low.
- Other pairs (lift, random / held-out): gene-meth 3.98/3.98, gene-miRNA 3.76/3.86, gene-RPPA 3.88/3.85, slide-meth 3.04/2.88, slide-miRNA 3.00/2.95, slide-RPPA 3.22/3.12. Pool 20 is near its ceiling (4) for omics pairs.
- **K2:** 489 patients, 156 deaths, clinical C-index 0.754. Aligned minus random +0.007 (52%), minus omics-only +0.000 (48%). FAIL, as expected for power.
- Decision: "A works". Next step by the plan: propose diagnostic slides for 250 of these patients (about 231 GB, batched) for frozen vs diagnostic; needs a new OK. ICE scratch is about 242/300 GB.
- Results: `phoenix_results/kirc_k1/` (Mac), `~/scratch/TCGA-KIRC/results/full` (ICE).
