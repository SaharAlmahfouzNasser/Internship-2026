# Methods and rules glossary

## Evaluation protocols
- **Cross-validated C-index:** freeze an embedding, fit a Cox model on it (PCA fit on the training fold only), score concordance on held-out folds. 0.5 is chance, 1.0 perfect. A single-field AJCC stage Cox model is the floor.
- **Setup A vs Setup B:** A = frozen encoder plus a separately fit probe (evaluation only). B = encoder and head trained together by backpropagation from one loss (this is what improves an encoder). Regularized Cox and gradient-boosted survival models are a third category: no embedding at all.
- **Leakage-free refit:** selection, imputation and scaling are refit inside each training fold. The first omics result (0.6888) failed this; the corrected one is 0.6265.
- **Retrieval lift:** top-5 retrieval accuracy divided by chance; ceiling is 1 over chance. **MRR** and **FOSCTTM** are alternative retrieval scores. **Shuffled-pairing control:** same pipeline with pairs scrambled; must sit near chance.
- **Site-held-out splits:** whole hospitals are held out (GroupKFold). **Random pools:** random patients; easier.
- **Errors-only same-site rate:** a correct top-1 match is same-site by definition, so same-site share rises with accuracy; use (same_site_top1 minus top1) over (1 minus top1) vs chance.
- **Winner's curse:** picking the best of many arms inflates its score; hence pre-specified confirmation runs on fresh split seeds and placebo (random-branch) controls.

## Slide-embedding site-signal probes
- **Hospital probe:** balanced accuracy of a logistic regression predicting hospital from the (whitened PCA-64) patient embedding, patient-split folds. Chance = 1 over the number of hospitals (0.05 for 20).
- **Scanner probe:** same for scanner ID (chance 0.11 to 0.17).
- **Top-5 same-hospital ratio:** share of the five nearest patients from the same hospital divided by chance. Bar 1.5. Whole-held-out-hospital pools are about four hospitals, so the ratio is easier to pass than in random pools.
- **Biology check:** mean cross-hospital AUC of explicit features (14 features in notebooks 19, 19b, 20b; 10 in the stain run because only features with at least 20 per class among 126 patients qualify).
- **Pass rule (notebook 19):** hospital probe within 0.05 of chance AND top-5 ratio at most 1.5 on whole held-out hospitals AND biology AUC drop at most 0.02 vs raw. 19b adds a scanner rule.
- **Stain study rules:** R1 = normalization alone passes the pass rule. R2 = adds at least 0.05 lower probe than the centered unnormalized arm (unreachable when the centered baseline is already at its floor of about 0.01).
- **Colour check:** variance between hospitals of per-slide mean tile Lab a and b (minus the chance floor) relative to unnormalized; must be under 0.5. Brightness (L) is shown but not checked.

## Fixes compared
- **Hospital centering:** subtract each hospital's mean (needs the hospital label; unsupervised at test time only if the hospital is known). **ComBat:** shift and scale per batch with empirical-Bayes shrinkage (about equal to centering). **Scanner centering:** same by scanner; the stored-means version uses only training means.
- **Morphology filter (as built):** hospital share = between-hospital variance over total; tissue share = (1 minus hospital share) times within-hospital out-of-fold ridge R squared from gene-expression PCs. Drop a component if its hospital share beats the 95th percentile of a shuffled-label null AND exceeds its tissue share.
- **Stain normalization:** Reinhard (Lab mean and std), Macenko (SVD plane, extreme-angle percentiles), Vahadane (sparse NMF). Fitted per slide, applied per tile, one frozen average reference per method.
- **Stability filter:** per dimension, the mean pairwise Pearson correlation across slides between the four arms; keep the top 25, 50 or 75 percent; controls: anti-filter (least stable) and random subsets with and without centering.
- **Adversarial site head:** train the embedding to fool a hospital classifier; did not beat centering.

## Alignment and fusion
- **Direct alignment:** per-modality linear head (dropout, linear, L2-normalize) with symmetric InfoNCE on patient pairs. **Text-anchored (LanguageBind style):** heads align only to a frozen text embedding. **CCA:** 16 components. **Hub or star space:** one hub modality (gene expression), spokes align to it. **Two-stage:** stage 2 projects the shared space into the literature text space.
- **Fusion operators** (`fusion_lib.py`): single, avg, gate, concat_linear, concat_mlp, product, late, mfb, cross_attn, kron. Partial coverage: mask-and-impute with training-fold mean and observed flags; optional modality dropout.
- **Missing-modality study:** 31 subsets of five modalities; cosine to the full vector; retained signal; neighbour overlap.

## Cross-cohort checks (18 to 19 Nov)
- **Fixed candidate pools:** top-5 retrieval is scored among a fixed number of candidates (the true partner plus random others), so cohorts of different sizes are comparable. Pool of 20 is common to all cohorts (chance 0.25, maximum lift 4); pool 76 (TCGA) or the whole test fold (smaller cohorts) separates strong pairs, because pool 20 saturates for gene↔methylation.
- **Region-match ladder:** the same gene↔slide test with the slide taken progressively closer to the sequenced tissue: a different block (TCGA diagnostic slide), the same frozen piece (TCGA frozen top / bottom), the marked RNA region (CHIMERA masks), the same section half (HEST-1k).
- **Replication vs transfer:** replication retrains the same recipe inside a new cohort (does the method generalize?); transfer applies the space trained on TCGA to a new cohort without retraining (does the trained model generalize?).
- **Pass rules (written before running):** method or arm comparisons pass with mean top-5 gain at least 0.03 and positive in at least 80 percent of folds (direct, pool 20); transfer needs +0.5 lift in every seed; HEST also needs half-matching accuracy above 0.5 with one-sided binomial p below 0.05; survival needs a C-index gain over the random-embedding control of at least 0.02, positive in at least 80 percent of folds; the plate control needs the frozen gain to survive plate centering and plates held out.
- **Random-embedding control (survival):** a 64-dimension Gaussian embedding run through the same Cox pipeline; adding any 10 columns can shift the C-index, so gains are read against it.
- **RNA-plate control:** the sequencing plate (from the GDC aliquot barcode) used for centering and for holding out whole plates, to rule out a shared processing batch between frozen slide and RNA.
- **Half-matching accuracy (HEST):** per held-out section, whether the trained model scores left-left + right-right pairing above the swapped pairing; chance 0.5.
- **SOTAlign:** CCA teacher + SigLIP pair loss + KLOT optimal-transport loss on unpaired samples. **TEMI-style (adapted):** InfoNCE + residual (AOD) term + masked gene reconstruction. **CoMM:** fusion, not alignment; one joint vector per patient trained so that augmented and single-modality views of a patient agree, aiming to keep information present only in the combination. Judged mainly by survival; its single-modality views give a secondary retrieval score.

## Classification check
- Standardize plus logistic regression (C=0.05, balanced class weights); stage by macro one-vs-rest AUC; text as 64 hospital-centered PCs per fold; stage text has stage, pT, pN, pM and grade removed; references: hospital only, four clinical variables, a leaky-text control, shuffled controls. Pick rule: simplest within 0.01 of the best mean AUC.
