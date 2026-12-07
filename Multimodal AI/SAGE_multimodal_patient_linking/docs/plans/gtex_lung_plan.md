# GTEx lung (non-cancer, same tissue sample): plan and rules (G1)

Written 2026-11-27 00:17 EST, before any GTEx slide was downloaded. Chosen by three judges (GTEx first; HNSC after KIRC; lungNENomics deferred; Symile-MIMIC needs the student's data use agreement).

## Data (open)
- Slides: GTEx H&E, Imaging Data Commons (DICOM, CC BY), lung. Fixed in PAXgene, paraffin-embedded (not formalin).
- RNA: GTEx v10 open gene TPM for lung; sample attributes (centre, autolysis score, ischemic time).
- **Same sample, not just same donor:** each GTEx tissue sample is split into a histology aliquot (code ending 25) and a molecular aliquot (ending 26) with the same leading digits. 589 donors have both for lung.
- Analysis set: **250 donors** drawn at random (seed 0), stratified by collection centre; one slide each (the sample's slide; if several, sorted by series UID). About 84 GB, two batches of 125. N is locked.

## Pipeline (unchanged)
TRIDENT hest segmenter, 20x / 256 px, max 20,000 tiles; UNI and KEEP; log(TPM+1), top 2,000 genes, PCA 64, direct contrastive, 5 folds x 5 seeds; no tuning.

## Rule (fixed now)
**G1:** gene↔slide top-5 at pool 20 beats the shuffled-pairs control by >= 0.03, positive in >= 80% of folds, under random splits AND whole collection centres held out (centres B1 and C1; D1 has 4 donors and stays in training).
Reported with it: lift next to the TCGA tier-2 cohorts (3.5-3.7) as a description only (normal tissue varies less between people, so a lower lift may mean less to find, not worse alignment); patient-bootstrap interval; RNA variance; sensitivity with autolysis score and ischemic time regressed out of both inputs inside training folds; UNI.
Limits: PAXgene fixation and normal tissue; no "different block" arm (GTEx has no second slide type), so G1 tests that same-sample pairs align outside TCGA, not the frozen-vs-diagnostic gap.
