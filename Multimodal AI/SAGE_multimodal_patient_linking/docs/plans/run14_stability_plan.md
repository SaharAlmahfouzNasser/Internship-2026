# Run 14: stability tests (lab lead, Nov 12): plan and rules

Nov 27 2026, written before running. Reviewed by three judges (all: "run with changes"); changes adopted where at least two agreed.

Setting: TCGA-BLCA frozen-slide shared space (run 1), patient vector = mean of the modality vectors present; Cox = clinical (age, stage, high grade, sex) + 10 components of the patient vector (fitted on training patients' full vectors), penalizer 1.0; patients with gene, frozen slide and survival time > 0. 5 folds x 5 seeds, held-out hospitals and random splits; per-modality counts reported.

- **S1 drop one modality at test** (Cox trained on full vectors, test vectors without that modality). Controls: clinical only, random embedding, each modality swapped with another test patient's. Paired bootstrap over test patients (200 per fold).
  **Rule:** stable if the worst single drop keeps >= 50% of the embedding's gain over clinical; the stricter version (loses <= 25%) is also reported. Read only if the swapped/random controls show the test can detect a loss.
- **S2 noise** on one modality's PCA inputs at test, sigma 0, 0.25, 0.5, 1, 2 x training SD, each modality; worst-case endpoint = swapped modality. Outcomes: gene↔slide lift (pool 20), C-index, cosine to the full vector. Reported: the noise level at which half the gene↔slide lift is lost.
- **S3 spread** on split seed 0: 5 training seeds and 10 subsamples of 80% of the training patients (no bootstrap with duplicates). **Rule:** stable if the SD over training runs is below half the fold-to-fold SD, for C-index and lift.
- **S4 movement** when one modality is dropped: (1 - cos(drop-one, full)) / (1 - cos(full, nearest other patient)), median; share of drop-one vectors closest to their own full vector among the test fold (chance 1/n); swapped control; split by number of modalities. Patients with one modality are excluded.

Not included (majority): noise at training (augmentation question), refitting Cox on dropped vectors, 200 bootstrap retrainings.
