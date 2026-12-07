# Experiment catalogue

Author: Ting-Ya Chang

This file lists every experiment in this folder, including early and abandoned work, in the order it was done. Each entry gives its status, the question, what was done, the result with the file each number comes from, the takeaway, and where the code and results live. Paths are relative to the folder root.

Status words:
- **Pass / Fail:** the experiment met or missed a rule written before it ran. For tests of alternatives, "Fail" means the existing choice was kept.
- **Negative result:** a clear finding that something does not help.
- **Exploratory / Descriptive:** no pass/fail rule.
- **Superseded:** replaced by later work, which the entry names.

Where a number in `docs/project_record/` disagrees with a result file, the result file wins. Entries note the known conflicts.

Contents:
- [Part A: Early exploration and the notebook era](#part-a-early-exploration-and-the-notebook-era-august-to-mid-november-2026)
- [Part B: Cross-cohort scripts and runs 1 to 19](#part-b-cross-cohort-scripts-and-runs-1-to-19-november-18-to-29-2026)
- [Part C: Runs 20 to 28](#part-c-runs-20-to-28-november-27-to-december-3-2026-from-a-patient-graph-to-sages-knowledge-graph)

## Part A: Early exploration and the notebook era (August to mid-November 2026)
### Overview

The work started in August with laptop-only checks: whether existing data and encoder libraries (MINDS, HoneyBee) could load TCGA-BLCA (bladder cancer) data, which modalities exist for which patients, and whether any CT or MR imaging exists for the cohort. A first pipeline on Georgia Tech's student cluster (PACE-ICE, notebooks 01 to 11) encoded clinical text (GatorTron), omics (SeNMo, then a small network trained from scratch), CT (Merlin, RadImageNet, RadCLIP) and a few slides, and fused them to predict overall survival. None of that beat a simple clinical baseline; the pretrained SeNMo checkpoint and every CT encoder were dropped, and an early omics result turned out to be inflated by data leakage. The pipeline was then rebuilt on the larger PACE-Phoenix cluster (notebooks 00 to 21b): all 457 diagnostic slides were encoded with four pathology encoders, and the main question became alignment, meaning whether one patient's modalities can be mapped close together in a shared space. What was kept: direct contrastive alignment with 64 PCA components and per-hospital centering, gene expression as the hub of a shared space, the plain clinical sentence as text, mean pooling, no stain normalization, and hospital centering as the default fix for site signal. What was abandoned: text-anchored alignment (it lost to direct alignment), unpaired alignment (it worked only for gene expression to methylation), richer clinical or pathology-report text (it added hospital signal), CT (it carries body size, age and sex but no tumour information), and every attempt to beat four clinical variables for survival or raw gene expression for tumour labels. The main finding of the period is that alignment works for cross-modal retrieval and finding similar patients, but adds nothing measurable for prediction at this sample size (about 410 patients).

### Terms used below

- **C-index:** how well a risk score orders patients by survival time; 0.5 is chance, 1 is perfect. Reported as mean +/- standard deviation over 5 cross-validation folds unless noted.
- **Top-5 retrieval:** for each held-out patient, is their own sample (e.g. their slide, given their gene expression) among the 5 nearest of a candidate pool? **Lift** = top-5 accuracy divided by chance. Pool sizes differ by notebook and are stated in each entry: in Phoenix notebooks 02 to 14 the pool is the whole held-out fold (about 75 to 82 patients, chance top-5 about 0.06 to 0.07, so the maximum lift is about 16); in the CT work the pool is about 21 patients (chance about 0.24).
- **Random vs held-out-site splits:** random splits hold out random patients; held-out-site splits hold out whole hospitals (tissue source sites), which is harder.
- **Centering:** subtracting each hospital's mean embedding before analysis, to remove hospital signal.
- **Direct alignment:** a small linear head per modality trained so that a patient's two modalities land close together (contrastive InfoNCE loss). **Text-anchored:** each modality is aligned only to a frozen text embedding. **CCA:** classical linear alignment, used as a reference. **Shuffled control:** the same training with patient pairing scrambled; must sit at chance.
- **Hospital probe:** balanced accuracy of a classifier predicting the hospital from an embedding; lower means less hospital signal.

---

### Early exploration (August, laptop)

#### local_dataset_inventory_report.md and scoped_ingest.py — Data inventory and scoped MINDS ingestion
- **Status:** Descriptive
- **Question:** What TCGA-BLCA data does a 5-patient laptop sample contain, and can MINDS load the cohort?
- **What was done:** MINDS' built-in ingestion pulls all of the GDC with no project filter, so `scoped_ingest.py` fed TCGA-BLCA-only clinical and biospecimen tables through MINDS' own loader; a 5-patient sample was inventoried file by file, with every claim tagged as confirmed by inspection or not found.
- **Result:** the cohort-wide clinical bundle and the local database cover 412 patients `early_exploration_aug/local_dataset_inventory_report.md`; RNA-seq present for 4 of 5 sample patients, one slide for 1 of 5, no radiology locally `early_exploration_aug/local_dataset_inventory_report.md`; 375 of 412 patients (91.0%) are muscle-invasive (T2 or higher) and only 3 (0.7%) are T1, so the dataset is effectively muscle-invasive only `early_exploration_aug/local_dataset_inventory_report.md`.
- **Takeaway:** The cohort cannot supply a non-muscle-invasive test set, and slides were too large for the laptop budget. Work moved to a cluster.
- **Code:** `early_exploration_aug/scoped_ingest.py`
- **Results:** `early_exploration_aug/local_dataset_inventory_report.md`

#### radiology_brca_subtype_report.md — Earlier radiology find, a BRCA pull, and the subtype field
- **Status:** Descriptive
- **Question:** Was real radiology ever found, can a second cancer (TCGA-BRCA) be pulled the same way, and is a molecular subtype field available?
- **What was done:** Checked the earlier radiology reference, pulled a 5-patient BRCA sample through MINDS (slides excluded for size), and searched both clinical sources for a subtype column.
- **Result:** the earlier find was 21 segmentation-mask series for 2 patients, not CT or MR pixel data `early_exploration_aug/radiology_brca_subtype_report.md`; BRCA ingestion loaded 1,098 patients and the 5-patient sample without slides was 74 MB `early_exploration_aug/radiology_brca_subtype_report.md`; the only subtype field is histologic (Non-Papillary 274, Papillary 133), not the molecular subtype `early_exploration_aug/radiology_brca_subtype_report.md`.
- **Takeaway:** Molecular subtype would have to be computed from expression; BRCA was not pursued further.
- **Code:** none (report only)
- **Results:** `early_exploration_aug/radiology_brca_subtype_report.md`

#### radiology_discrepancy_and_sizing_report.md and radiology_download_verification_report.md — Which patients have CT/MR, and a first real download
- **Status:** Kept (used downstream)
- **Question:** Which TCGA-BLCA patients have CT or MR, how large is it, and does a download open correctly?
- **What was done:** Queried the GDC (no radiology) and the Imaging Data Commons v3 SQL endpoint for the full cohort; downloaded one patient's CT and MR and verified every file header and the pixel data.
- **Result:** 0 radiology files on the GDC; 120 of 412 patients have radiology in the Imaging Data Commons `early_exploration_aug/radiology_discrepancy_and_sizing_report.md`; one patient's CT/MR download was 538 files, 243,425,276 bytes, an exact match to the manifest, with no corruption found `early_exploration_aug/radiology_download_verification_report.md`.
- **Takeaway:** The download route works; the full pull was done later on the cluster (ICE notebook 04).
- **Code:** none (reports only)
- **Results:** `early_exploration_aug/radiology_discrepancy_and_sizing_report.md`, `early_exploration_aug/radiology_download_verification_report.md`

#### idc_v3_and_shared_schema_report.md — Imaging API change and a shared BLCA/BRCA clinical schema
- **Status:** Descriptive
- **Question:** Does MINDS' imaging code still work, and which clinical fields do BLCA and BRCA share?
- **What was done:** Compared MINDS' hard-coded imaging API (v2, now retired) with the v3 SQL endpoint; diffed the two cancers' clinical column lists.
- **Result:** MINDS uses the retired v2 API, so imaging queries were made directly against v3 `early_exploration_aug/idc_v3_and_shared_schema_report.md`; the 5 sample patients have only slide-derived imaging, no CT/MR `early_exploration_aug/idc_v3_and_shared_schema_report.md`; 47 clinical columns are identical between BLCA (80 columns) and BRCA (112 columns) `early_exploration_aug/idc_v3_and_shared_schema_report.md`.
- **Takeaway:** Imaging access had to bypass MINDS; the shared schema was recorded for any later cross-cancer work.
- **Code:** none (report only)
- **Results:** `early_exploration_aug/idc_v3_and_shared_schema_report.md`

#### attention_fusion.py — Mask-aware attention fusion smoke test
- **Status:** Superseded by the fusion operators in `pipeline_ice/fusion_lib.py`
- **Question:** Can a fusion module give exactly zero weight to a missing modality?
- **What was done:** A small attention module over four modality slots (clinical text, two slide encoders, a 48-dimension omics embedding) masks missing modalities before the softmax.
- **Result:** correctness test only, no performance numbers `early_exploration_aug/attention_fusion.py`.
- **Takeaway:** The masking idea was carried into the later mask-and-impute fusion code.
- **Code:** `early_exploration_aug/attention_fusion.py`
- **Results:** printed by the script only

---

### First pipeline on PACE-ICE (September)

#### 01_eda.ipynb — Exploratory data analysis of the cBioPortal export
- **Status:** Descriptive
- **Question:** What does each data type look like, and how many patients have each?
- **What was done:** Loaded each file of the cBioPortal export `blca_tcga_pub_2017` and summarized shapes, value ranges and coverage.
- **Result:** clinical 411 patients by 77 fields; gene expression 408 samples by 20,437 genes; methylation 16,221 gene-level features; RPPA protein 344 samples by 225 antibodies; mutations 131,660 rows covering 412 patients; 181 deceased and 230 living `pipeline_ice/01_eda.ipynb`.
- **Takeaway:** RPPA (344 patients) is the limiting omics layer; miRNA is missing from the export and was later pulled from the GDC (notebook 08).
- **Code:** `pipeline_ice/01_eda.ipynb`
- **Results:** printed in the notebook only

#### 01_tcga_blca_clinical_gatortron_encode.ipynb — First GatorTron encoding run
- **Status:** Superseded by `02_gatortron_clinical_embeddings.ipynb`
- **Question:** Can the clinical table be encoded with the GatorTron clinical language model on a GPU?
- **What was done:** A first pass that turned each patient's clinical row into text and saved one 1,024-dimension vector per patient; it also lists the export's files.
- **Result:** 411 patient vectors of size 1,024 saved `pipeline_ice/01_tcga_blca_clinical_gatortron_encode.ipynb`.
- **Takeaway:** Replaced by notebook 02, which adds sanity checks and a survival evaluation.
- **Code:** `pipeline_ice/01_tcga_blca_clinical_gatortron_encode.ipynb`, `pipeline_ice/scripts/encode_clinical.py`
- **Results:** printed in the notebook only

#### 02_gatortron_clinical_embeddings.ipynb — Clinical sentence embedded with GatorTron
- **Status:** Kept (used downstream)
- **Question:** Does a language-model embedding of a short clinical sentence predict survival better than stage alone?
- **What was done:** Built one sentence per patient (age, sex, race, subtype, stage, TNM, grade, mutational burden, smoking), embedded it with GatorTron-base (mean pooling), then fit PCA and a Cox survival model inside 5-fold cross-validation.
- **Result:** C-index 0.6567 +/- 0.0443 on 409 patients `pipeline_ice/02_gatortron_clinical_embeddings.ipynb`, against a stage-only Cox baseline of 0.6267 +/- 0.0480 `pipeline_ice/03_senmo_multiomics_embeddings.ipynb`. A same-fields tabular Cox comparison was set up (341 patients, 32 covariates); its result is not recorded in the saved output (see notebook).
- **Takeaway:** The sentence carries survival signal, though possibly only because it holds more fields than stage. This "base sentence" stayed the clinical text for the rest of the project.
- **Code:** `pipeline_ice/02_gatortron_clinical_embeddings.ipynb`
- **Results:** printed in the notebook only

#### 03_senmo_multiomics_embeddings.ipynb — Pretrained SeNMo omics checkpoint
- **Status:** Negative result
- **Question:** Does the published pan-cancer SeNMo multi-omics checkpoint work on our rebuilt input vector?
- **What was done:** Rebuilt SeNMo's 80,697-feature input (the original feature list was never published), zero-padding methylation and protein where our data are narrower and miRNA entirely, then scored the checkpoint's hazard output and a stage-only Cox baseline.
- **Result:** checkpoint C-index (sign flipped) 0.6109 for one checkpoint and 0.6049 averaged over 3, against the paper's 0.609 `pipeline_ice/03_senmo_multiomics_embeddings.ipynb`; stage-only Cox 0.6267 +/- 0.0480 `pipeline_ice/03_senmo_multiomics_embeddings.ipynb`. Padding: 225 of 472 protein slots and 16,221 of 52,396 methylation slots are real `pipeline_ice/03_senmo_multiomics_embeddings.ipynb`.
- **Takeaway:** The checkpoint does not beat stage alone, and its feature columns cannot be matched exactly. Replaced by an omics encoder trained from scratch (notebook 08).
- **Code:** `pipeline_ice/03_senmo_multiomics_embeddings.ipynb`
- **Results:** printed in the notebook only

#### 04_radiology_idc_v3_pull.ipynb — Full CT/MR download
- **Status:** Kept (used downstream)
- **Question:** Can all available CT/MR for the cohort be pulled to the cluster and verified?
- **What was done:** Re-queried the Imaging Data Commons, downloaded every series in parallel, and verified counts, modality tags, patient IDs and pixel decoding for each series.
- **Result:** 120 patients (100 CT only, 13 MR only, 7 both), 1,004 series, 107,506 files, 55.65 GB by the manifest; all 1,004 series verified clean `pipeline_ice/04_radiology_idc_v3_pull.ipynb`.
- **Takeaway:** This is the CT data used by every later CT experiment (107 patients with CT).
- **Code:** `pipeline_ice/04_radiology_idc_v3_pull.ipynb`
- **Results:** printed in the notebook only

#### 05_wsi_uni_encoding.ipynb — First slide encoding (10 slides)
- **Status:** Superseded by `pipeline_phoenix/01_wsi_encoding.ipynb`
- **Question:** Does the HoneyBee slide pipeline with UNI / UNI2-h produce sensible slide embeddings?
- **What was done:** Encoded 10 slides with HoneyBee's tiler (224 px tiles, at most 2,000), Reinhard stain normalization and mean pooling.
- **Result:** 318 to 720 tiles per slide; cosine of one patient's two slides 0.9917 vs 0.9078 to another patient `pipeline_ice/05_wsi_uni_encoding.ipynb`.
- **Takeaway:** The pipeline ran, but the rebuild later found that HoneyBee's tiler works at about 2.5x magnification on these slides instead of the 20x the encoders expect, so slide encoding was redone on Phoenix.
- **Code:** `pipeline_ice/05_wsi_uni_encoding.ipynb`
- **Results:** printed in the notebook only

#### 06_align_multimodal.ipynb — Joining embeddings by patient ID
- **Status:** Superseded by the Phoenix cohort table and alignment notebooks
- **Question:** Can the clinical, omics and slide embeddings be joined per patient?
- **What was done:** Joined the three embedding tables on patient barcode, averaged multi-slide patients, and saved separate and concatenated forms.
- **Result:** only 7 patients had all three modalities (slides were the bottleneck) `pipeline_ice/06_align_multimodal.ipynb`.
- **Takeaway:** A plumbing check. Here "alignment" means a table join; the contrastive alignment studied later is a different thing.
- **Code:** `pipeline_ice/06_align_multimodal.ipynb`
- **Results:** printed in the notebook only

#### 07_radiology_encoding.ipynb — CT encoders: Merlin vs RadImageNet
- **Status:** Negative result
- **Question:** Which CT encoder carries more survival signal?
- **What was done:** Converted 717 CT series (MR excluded), encoded them with Merlin (3D) and RadImageNet (2D, 16 slices), averaged per patient, and fit PCA and Cox in 5-fold cross-validation.
- **Result:** 38 series failed conversion (no patient lost every series); 107 patients, 51 deaths; Merlin 0.5025 +/- 0.0841, RadImageNet 0.4835 +/- 0.0306 `pipeline_ice/07_radiology_encoding.ipynb`.
- **Takeaway:** Both are at chance. A third encoder was tried in notebook 10.
- **Code:** `pipeline_ice/07_radiology_encoding.ipynb`
- **Results:** printed in the notebook only

#### 08_omics_retrain.ipynb — Omics encoder trained from scratch (and a leakage correction)
- **Status:** Kept (used downstream in ICE notebooks 09 to 11 and Phoenix notebook 10)
- **Question:** Does a small network trained on our own omics with a Cox loss beat stage alone?
- **What was done:** Pulled miRNA from the GDC and mapped file IDs to patients; selected features per modality (univariate Cox screening for expression, methylation and miRNA; frequency filter for mutations); trained a 128-64-48 network with a Cox loss. Feature selection and imputation were first done on the whole cohort (leaky), then refit inside each training fold.
- **Result:** miRNA for 409 patients, 1,881 miRNAs `pipeline_ice/08_omics_retrain.ipynb`; leaky first result 0.6888 +/- 0.0786; leakage-free 750/750/500 features 0.5983 +/- 0.0353; leakage-free 6000/6000/1500 features 0.6211 +/- 0.0225 `pipeline_ice/08_omics_retrain.ipynb`; the configuration carried forward (gene 3000, methylation 3000, miRNA 1500) 0.6265 +/- 0.0249 `pipeline_ice/09_multimodal_fusion.ipynb` (note: the saved output of notebook 08 shows the 6000/6000/1500 run last; the 3000-feature number is quoted in notebook 09).
- **Takeaway:** The first number was inflated by leakage; the honest number ties stage alone. Wider feature panels helped, which suggests the omics signal is spread across many features.
- **Code:** `pipeline_ice/08_omics_retrain.ipynb`, `pipeline_ice/scripts/download_mirna.py`
- **Results:** printed in the notebook only

#### 09_multimodal_fusion.ipynb — Fusing clinical text, omics and CT for survival
- **Status:** Negative result
- **Question:** Does fusing GatorTron text with the omics encoder (and CT) beat either alone?
- **What was done:** Trained end-to-end fusion models with a learned per-patient gate, a fixed 50/50 average, a three-way version with CT (mask-and-impute for the 302 patients without CT), and every pair, on the same 5 folds.
- **Result:** gated fusion 0.6565 +/- 0.0374 (omics gate weight 0.544); fixed average 0.6481 +/- 0.0205; with CT 0.6423 +/- 0.0584; CT alone 0.5373 +/- 0.0399; omics + CT 0.6053 +/- 0.0469; text + CT 0.5920 +/- 0.0584 `pipeline_ice/09_multimodal_fusion.ipynb`.
- **Takeaway:** Fusion ties the clinical sentence alone (0.6567), and CT drags down every combination. These CT numbers use Merlin embeddings (corrected in notebook 11).
- **Code:** `pipeline_ice/09_multimodal_fusion.ipynb`
- **Results:** printed in the notebook only

#### 10_radclip_ct_encoding.ipynb — CT re-encoded with RadCLIP
- **Status:** Negative result
- **Question:** Is the weak CT signal a problem with the encoder?
- **What was done:** Encoded the same CT series with RadCLIP (2D CLIP model trained on radiology, using the same 16-slice sampling) and compared three encoders with PCA and Cox.
- **Result:** 622 series from 107 patients; RadCLIP 0.5554 +/- 0.0527 vs Merlin 0.5025 and RadImageNet 0.4835 `pipeline_ice/10_radclip_ct_encoding.ipynb`.
- **Takeaway:** All three CT encoders are near chance. RadCLIP became the default CT embedding for later notebooks; Phoenix 04c later showed CT carries body information but no tumour information.
- **Code:** `pipeline_ice/10_radclip_ct_encoding.ipynb`
- **Results:** printed in the notebook only

#### 11_fusion_ablation.ipynb — Ten fusion operators (ICE version)
- **Status:** Superseded by `pipeline_phoenix/10_fusion_ablation_phoenix.ipynb`
- **Question:** Which way of combining modalities works best when everything else is held fixed?
- **What was done:** Set up ten operators (single, average, gate, linear and MLP concatenation, product, late fusion, low-rank bilinear, cross-attention, Kronecker), 5 folds by 3 seeds, with RadCLIP as the CT branch.
- **Result:** no saved outputs on ICE; the grid was run on Phoenix with slides added (see Phoenix notebook 10) `pipeline_ice/11_fusion_ablation.ipynb`.
- **Takeaway:** The operator code moved to `fusion_lib.py` and was reused on Phoenix.
- **Code:** `pipeline_ice/11_fusion_ablation.ipynb`, `pipeline_ice/fusion_lib.py`
- **Results:** printed in the notebook only (not executed on ICE)

---

### Rebuilt pipeline on PACE-Phoenix (October to mid-November)

#### 00_data_setup.ipynb — Cohort table
- **Status:** Kept (used downstream)
- **Question:** Which patients have which modality?
- **What was done:** Checked the data pulled onto Phoenix and built one row per patient with a yes/no flag per modality, so each later notebook picks its own subset.
- **Result:** 412 patients: 411 with a clinical row, 409 with survival, 408 mRNA, 412 methylation, 408 copy number, 344 RPPA, 412 mutations, 409 miRNA, 107 CT, 385 with a slide (456 slides) `pipeline_phoenix/00_data_setup.ipynb` (note: the timeline and notebook 01 give 457 slides from 386 patients; the extra slide belongs to a patient with omics and a slide but no clinical row).
- **Takeaway:** No patient is dropped globally; one patient with omics and a slide has no clinical row.
- **Code:** `pipeline_phoenix/00_data_setup.ipynb`
- **Results:** printed in the notebook only (the cohort table is per patient and not published)

#### 01_wsi_encoding.ipynb — Slide preprocessing and encoding with four encoders
- **Status:** Kept (used downstream)
- **Question:** How should slides be tiled and encoded, and should stain normalization be part of the standard pipeline?
- **What was done:** Tissue segmentation and 20x tile coordinates with TRIDENT; encoded all 457 slides with UNI, UNI2-h, KEEP (256 px tiles) and CONCH (512 px), mean-pooled per slide; a pilot on 198 slides tested Reinhard stain normalization against a rule fixed before running; robustness checks E1 to E7.
- **Result:** 457 slides, 386 patients, 33 tissue source sites; median 17,370 tiles per slide, 162 slides capped at 20,000 `pipeline_phoenix/01_wsi_encoding.ipynb`. Pilot: Reinhard lowered site predictability (0.750 to 0.630) but cut papillary AUC by 0.030, above the 0.02 limit, so no stain normalization `pipeline_phoenix/01_wsi_encoding.ipynb` (pilot cell output not saved; numbers from the project results log). Same-patient slide retrieval top-1: UNI 0.897, UNI2-h 0.887, KEEP 0.876, CONCH 0.814 (chance top-5 0.011); hospital predictability: UNI 0.840, UNI2-h 0.834, KEEP 0.692, CONCH 0.481 (chance 0.05) `pipeline_phoenix/01_wsi_encoding.ipynb`. Split-half cosine about 0.9995; 250 random tiles already give cosine 0.9983 to the full-slide mean `pipeline_phoenix/01_wsi_encoding.ipynb`.
- **Takeaway:** These embeddings feed every later notebook. All encoders carry strong hospital signal, which became a recurring theme.
- **Code:** `pipeline_phoenix/01_wsi_encoding.ipynb`, `pipeline_phoenix/wsi_utils.py`, `pipeline_phoenix/encode_slides.py`, `pipeline_phoenix/encode_slides.sbatch`, `pipeline_phoenix/trident_run.py`, `pipeline_phoenix/qc_utils.py`
- **Results:** printed in the notebook only (per-slide files are not published)

#### 02_alignment_comparison.ipynb — First alignment comparison: direct vs text-anchored (gene expression to slide)
- **Status:** Superseded by notebooks 03 and 04 (tuned versions)
- **Question:** Can gene expression and slides be aligned directly, and does a text anchor work as a bridge?
- **What was done:** 381 patients, 5 folds by 2 repeats; direct contrastive heads, text-anchored heads (GatorTron text), CCA and a shuffled control, for six slide embeddings, with 128 PCA components; pools of about 76 test patients (chance top-5 0.066). Step 4 swept the PCA size.
- **Result:** top-5 on random splits, direct / anchored / CCA: KEEP backbone 0.360 / 0.278 / 0.318; UNI2-h 0.360 / 0.283 / 0.302; shuffled controls 0.056 to 0.076 `results/alignment/alignment_results.csv`. PCA sweep (KEEP backbone, random): 16 components 0.346, 32 0.465, 64 0.502, 128 0.341, 256 0.144 `results/alignment/pca_size_sweep.csv`.
- **Takeaway:** Alignment works above chance and survives held-out hospitals, but 128 components were too many. Tuning followed in notebook 03.
- **Code:** `pipeline_phoenix/02_alignment_comparison.ipynb`, `pipeline_phoenix/alignment_utils.py`
- **Results:** `results/alignment/alignment_results.csv`, `results/alignment/pca_size_sweep.csv`

#### 03_alignment_tuning.ipynb — What limits gene-to-slide alignment
- **Status:** Kept (used downstream: the tuned recipe)
- **Question:** Is alignment limited by too little data or by choices made before alignment?
- **What was done:** Learning curves, PCA size, per-hospital centering and nested tuning, then a confirmation on fresh splits (10 folds) of 64 components plus centering against the notebook 02 default.
- **Result:** tuned vs default top-5: KEEP backbone 0.340 to 0.529 (+0.188, 10 of 10 folds) on random splits and 0.261 to 0.451 (+0.190, 10 of 10) on held-out sites; UNI2-h +0.108 (9 of 10) and +0.069 (8 of 10) `pipeline_phoenix/03_alignment_tuning.ipynb`. Wrong matches are not driven by hospital (same-hospital rate among errors 1.04 times chance, KEEP backbone, tuned) `pipeline_phoenix/03_alignment_tuning.ipynb`. Learning curve still rising (see notebook).
- **Takeaway:** 64 PCA components plus centering became the standard recipe; alignment is data-limited.
- **Code:** `pipeline_phoenix/03_alignment_tuning.ipynb`, `pipeline_phoenix/tuning_utils.py`, `pipeline_phoenix/safe_io.py`
- **Results:** `results/alignment_tuning/tuning_results.csv`

#### 04_tuned_alignment_pairings.ipynb — Tuned alignment for every modality pair
- **Status:** Kept (used downstream)
- **Question:** With fair tuning, which method wins, and which of the 28 modality pairs align?
- **What was done:** Part 1 compared direct, anchored and CCA on six slide embeddings; Part 2 ran all 28 pairs of 8 modalities (gene, methylation, miRNA, RPPA, copy number, mutations, text, slide); Part 3 repeated on fresh splits and added site diagnostics, look-alike controls, learning curves and a CT block (pools of about 21, chance top-5 about 0.24). Pools of about 82 test patients for Part 2 (chance top-5 about 0.06).
- **Result:** lift random / held-out: gene-methylation 16.3 / 16.3, gene-miRNA 15.3 / 15.2, gene-RPPA 11.2 / 10.3, gene-slide 7.8 / 6.6, text-gene 4.9 / 4.6, text-slide 3.8 / 3.5, mutations-slide 1.5 / 1.1 `results/alignment_pairings/pair_table_actual_numbers.csv`. Direct beats text-anchored by 0.15 to 0.27 top-5 in all 12 encoder settings (see notebook, Part 1). With CCA tuned independently, direct and CCA tie on most pairs (22 ties per split type) `pipeline_phoenix/04_tuned_alignment_pairings.ipynb`. Mean lift by hub: gene 9.05, methylation 8.52, miRNA 7.62, slide 4.84, text 3.10 `pipeline_phoenix/04_tuned_alignment_pairings.ipynb`. CT: only CT-text links; CT with any omics or slide is at chance `pipeline_phoenix/04_tuned_alignment_pairings.ipynb`.
- **Takeaway:** Omics pairs align almost perfectly, slides moderately, text weakly. Direct alignment (or CCA) was kept; text anchoring was dropped as the main method; the KEEP backbone became the main slide encoder.
- **Code:** `pipeline_phoenix/04_tuned_alignment_pairings.ipynb`, `pipeline_phoenix/omics_loaders.py`
- **Results:** `results/alignment_pairings/pair_table_actual_numbers.csv`, `results/alignment_pairings/anchor_results.csv`

#### 04b_ct_followup.ipynb — Other CT encoders, and what the CT-text link is made of
- **Status:** Negative result
- **Question:** Do Merlin or RadImageNet align with anything, and what carries the CT-to-text link?
- **What was done:** Repeated the CT pairs with all three CT encoders (107 patients, pools of about 21, chance top-5 0.237), then split the clinical sentence into a demographics part (age, sex, race) and the rest.
- **Result:** no CT pair with omics or slide links for any encoder `pipeline_phoenix/04b_ct_followup.ipynb`. CT-text lift random / held-out, RadCLIP: full sentence 1.68 / 1.61, without demographics 1.27 / 0.94, demographics only 1.63 / 1.50; Merlin: 2.37 / 2.11, 1.39 / 1.32, 2.38 / 2.32 `pipeline_phoenix/04b_ct_followup.ipynb`.
- **Takeaway:** The CT-text link is carried by age, sex and race, not by the tumour.
- **Code:** `pipeline_phoenix/04b_ct_followup.ipynb`
- **Results:** printed in the notebook only

#### 04c_ct_probe.ipynb — Does CT carry any tumour information?
- **Status:** Negative result
- **Question:** Can a classifier read tumour labels from CT embeddings?
- **What was done:** Regularized logistic probes on the CT embeddings of 107 patients for body labels (positive controls) and tumour labels, with permutation p-values.
- **Result:** sex AUC 0.900 (RadCLIP), 0.998 (Merlin), 0.771 (RadImageNet); stage III-IV 0.477, 0.464, 0.391; papillary 0.400, 0.518, 0.330; best tumour hint Merlin positive nodes 0.603 (p 0.071) `results/alignment_pairings/ct_probe_results.csv`.
- **Takeaway:** CT carries body information, not tumour information, in this cohort. CT was dropped from the alignment work.
- **Code:** `pipeline_phoenix/04c_ct_probe.ipynb`
- **Results:** `results/alignment_pairings/ct_probe_results.csv`

#### 05_clinical_text_anchor.ipynb — A richer clinical sentence
- **Status:** Negative result
- **Question:** Does a longer clinical sentence, or the knowledge graph's text model, give a better text anchor?
- **What was done:** Built base (about 32 words), rich (about 89) and extended (about 110) sentences, embedded each with GatorTron and BGE (`bge-large-en-v1.5`, assumed to be the text model of SAGE's literature graph), and aligned them to gene expression and slides.
- **Result:** direct top-5 lift, gene random / held-out: base GatorTron 4.76 / 4.66, rich 3.80 / 3.98, extended 3.78 / 3.36; slide: base 3.60 / 3.26, extended 5.72 / 2.78 `pipeline_phoenix/05_clinical_text_anchor.ipynb`. Hospital predictable from the sentence embedding: base 0.210, rich 0.390, extended 0.562 (chance 0.048) `pipeline_phoenix/05_clinical_text_anchor.ipynb`. On held-out hospitals no richer tier beats base in any of 8 comparisons `pipeline_phoenix/05_clinical_text_anchor.ipynb`.
- **Takeaway:** Richer text adds hospital signal, not patient signal; gains on random splits track hospital predictability. The base sentence stayed.
- **Code:** `pipeline_phoenix/05_clinical_text_anchor.ipynb`, `pipeline_phoenix/clinical_text.py`
- **Results:** printed in the notebook only (the sentence files are per patient and not published)

#### 06_report_text_anchor.ipynb — Text extracted from pathology reports
- **Status:** Negative result
- **Question:** Can pathology reports, reduced to fixed fields, give a better text anchor without revealing the hospital?
- **What was done:** Raw reports reveal the hospital, so a small commercial LLM extracted closed-vocabulary fields from 378 reports; these were turned into standard sentences, embedded and aligned.
- **Result:** hospital from raw report text: balanced accuracy 0.951 (350 patients, 20 sites, chance 0.05) `pipeline_phoenix/06_report_text_anchor.ipynb`; extraction agreement with the clinical table: grade 0.997, nodes 0.987, depth vs pT 0.906 `pipeline_phoenix/06_report_text_anchor.ipynb`; hospital from the report sentence 0.311 vs base clinical sentence 0.172 `pipeline_phoenix/06_report_text_anchor.ipynb`. Direct lift random / held-out, base + reports: gene 4.72 / 4.52, slide 6.24 / 2.62; base sentence alone: gene 4.12 / 4.12, slide 3.76 / 2.78 `results/report_text/report_anchor_summary.csv`.
- **Takeaway:** The only gains are slides on random splits, which is consistent with hospital signal; nothing holds on held-out hospitals. Extracted fields were not used downstream.
- **Code:** `pipeline_phoenix/06_report_text_anchor.ipynb`, `pipeline_phoenix/report_extraction.py`
- **Results:** `results/report_text/report_anchor_summary.csv`

#### 07_joint_space_bge.ipynb — One shared space around a gene-expression hub, projected into the text space
- **Status:** Kept (used downstream)
- **Question:** Can all modalities share one space that is also comparable to the literature graph's text embeddings, and what does the projection cost?
- **What was done:** Stage 1: one linear head per modality aligned to gene expression (the hub); stage 2: one linear map into BGE text space. Compared with per-pair models and text-anchored alignment; Step 5 compared gene, methylation and miRNA as hub.
- **Result:** hub-pair lift random / held-out: per-pair 12.41 / 12.20, shared space 12.42 / 12.22, after the text projection 11.32 / 11.18, text-anchored 8.76 / 8.72; gene-text 2.80 / 2.68 after projection `pipeline_phoenix/07_joint_space_bge.ipynb` (values as recorded in the project results log). Hub comparison: gene 9.73, miRNA 9.66, methylation 9.47 (random); the pre-set rule for "gene is the best hub" was not met `pipeline_phoenix/07_joint_space_bge.ipynb`.
- **Takeaway:** One shared space costs nothing; projecting into text costs about 10 percent of retrieval; the patient-to-text link stays weak. Gene expression stayed the hub ("a good hub, not shown to be the best").
- **Code:** `pipeline_phoenix/07_joint_space_bge.ipynb`, `pipeline_phoenix/joint_space_utils.py`
- **Results:** `results/joint_space/joint_pairs.csv`, `results/joint_space/joint_gap.csv`, `results/joint_space/joint_ground.csv`, `results/joint_space/hub_meth/`, `results/joint_space/hub_mirna/`

#### 07b_neighborhood_test.ipynb — Do nearby patients share explicit features?
- **Status:** Descriptive
- **Question:** If patients are linked by similarity in the shared space, do neighbours share mutations, copy-number events, subtype or stage?
- **What was done:** For each query modality, predicted 35 explicit features from the 5 nearest patients and scored the AUC on random and held-out-hospital splits.
- **Result:** FGFR3 mutation from slide neighbours AUC 0.683 / 0.726, from methylation neighbours 0.759 / 0.767 (random / held-out) `pipeline_phoenix/07b_neighborhood_test.ipynb`; features recovered by the pre-set rule: slide 4, methylation 10, miRNA 7, RPPA 8 `pipeline_phoenix/07b_neighborhood_test.ipynb`.
- **Takeaway:** Neighbourhoods carry the main subtype features (FGFR3, RB1, E2F3, CDKN2A, papillary) but most mutations are near chance. This supported linking patients to the literature graph through explicit entities rather than embedding similarity.
- **Code:** `pipeline_phoenix/07b_neighborhood_test.ipynb`, `pipeline_phoenix/neighbor_utils.py`
- **Results:** `results/joint_space/neighborhood_auc.csv`

#### 07c_raw_target_test.ipynb — Raw vs centred text target for the projection
- **Status:** Negative result
- **Question:** Can the text projection be trained on raw BGE vectors, so graph entities need no shift?
- **What was done:** Retrained stage 2 against raw instead of centred text vectors and compared retrieval and zero-shot grounding.
- **Result:** hub-pair lift raw 10.26 vs centred 11.32 (random), raw better in 0 of 5 folds; mean grounding AUC centred 0.618, raw 0.634, unshifted prompts 0.620 `pipeline_phoenix/07c_raw_target_test.ipynb`.
- **Takeaway:** Raw targets cost about 1 lift on modality pairs, and the entity shift barely matters. The centred projection stayed.
- **Code:** `pipeline_phoenix/07c_raw_target_test.ipynb`, `pipeline_phoenix/raw_target_utils.py`
- **Results:** `results/joint_space/raw_vs_centered_pairs.csv`, `results/joint_space/raw_vs_centered_grounding.csv`

#### 08_gene_grounding.ipynb — A molecular text target, and grounding to gene names
- **Status:** Kept (used downstream: the clinical + molecular sentence as text target)
- **Question:** Does a sentence listing each patient's driver mutations and copy-number events strengthen the text link, and does a patient land near the right gene names?
- **What was done:** Built a molecular sentence (non-silent mutations in 32 bladder drivers, 12 amplifications, 5 deletions; 407 patients), used it alone and with the clinical sentence as the text target, and scored grounding against gene-name embeddings with a supervised ceiling.
- **Result:** gene-text lift random / held-out: clinical sentence 2.80 / 2.68, molecular 5.34 / 5.30, clinical + molecular 6.62 / 6.54 `pipeline_phoenix/08_gene_grounding.ipynb` (values as recorded in the project results log). Mean grounding AUC: mutations 0.53 to 0.58, amplifications 0.56 to 0.66, deletions 0.55 to 0.71, lowest for slides `pipeline_phoenix/08_gene_grounding.ipynb`.
- **Takeaway:** The molecular sentence roughly doubles the text link, but grounding to individual genes stays weak; the limit is the modality information, not the alignment heads.
- **Code:** `pipeline_phoenix/08_gene_grounding.ipynb`
- **Results:** `results/joint_space/molecular/`, `results/joint_space/clinical_molecular/`

#### 09_aligned_fusion_survival.ipynb — Fusion and survival from aligned embeddings
- **Status:** Negative result
- **Question:** Does fusing aligned embeddings predict survival better than fusing raw features, or better than four clinical variables?
- **What was done:** Neural Cox models over raw and aligned branches with three fusion operators (409 patients, 179 deaths, 5 folds, 3 seeds), then a penalized Cox model with clinical variables plus a few components, a confirmation on new split seeds, learning curves, and Kaplan-Meier / hazard-ratio metrics.
- **Result:** best fusion 0.660 (clinical sentence + omics + slide via one mean aligned vector, concatenation); shuffled control 0.455 `results/joint_space/survival/results.json`. Plain Cox on age, stage, grade and sex: 0.6567 +/- 0.0513 `pipeline_phoenix/09_aligned_fusion_survival.ipynb`. Pre-specified confirmation (15 folds): clinical + 10 aligned components minus clinical = +0.0038 `pipeline_phoenix/09_aligned_fusion_survival.ipynb`. Four metrics: Cox clinical C-index 0.661, hazard ratio high vs low 2.39 (1.75 to 3.27); adding the aligned components 0.665, 2.51; no model meets the "gain at least 0.02" rule `pipeline_phoenix/09_aligned_fusion_survival.ipynb`. Learning curve, Cox + 10 aligned components: 0.641, 0.661, 0.668, 0.673 at 25 to 100 percent of patients `results/joint_space/survival/learning_curve.json`.
- **Takeaway:** No demonstrated benefit over four clinical variables. The question was handed to a collaborator for a standard Cox / Kaplan-Meier analysis.
- **Code:** `pipeline_phoenix/09_aligned_fusion_survival.ipynb`, `pipeline_phoenix/survival_utils.py`
- **Results:** `results/joint_space/survival/results.json`, `results/joint_space/survival/results_clin4.json`, `results/joint_space/survival/learning_curve.json`, `results/joint_space/survival/learning_curve_cox_cv1.json` (and `_cv2`, `_cv3`), `results/joint_space/survival/step13_metrics_per_run.csv`, `results/joint_space/survival/step13_km_raw_vs_aligned.png`

#### 10_fusion_ablation_phoenix.ipynb — Nine fusion operators with CT and slides
- **Status:** Negative result
- **Question:** Which fusion operator works best, and do CT and slides add anything?
- **What was done:** 855 trainings (sets of omics O, clinical text G, CT C and KEEP slides; up to 9 operators; 5 folds by 3 seeds), a placebo control with random branches of the same coverage, and Kaplan-Meier / hazard-ratio metrics.
- **Result:** G alone 0.610, O alone 0.616, slide alone 0.594; O+G average 0.642; O+G+C+slide average 0.672, product 0.525, Kronecker 0.586 `results/fusion_ablation/fusion_ablation_radclip_g3000_m3000_mi1500_mut5_ep200.json`. Placebo: O+G + random "CT" 0.652, + random CT and slide 0.658 `results/fusion_ablation/placebo_control.json`. Plain Cox 0.657; best set +0.0156 over it, below the +0.02 rule `results/fusion_ablation/fusion_survival_metrics_summary_radclip.csv`, `results/fusion_ablation/fusion_survival_metrics_vs_cox_radclip.csv`.
- **Takeaway:** Operators tie within noise (averaging best or near-best; product and Kronecker collapse), and most of the gain from extra branches appears even with random branches. No set beats plain Cox.
- **Code:** `pipeline_phoenix/10_fusion_ablation_phoenix.ipynb`, `pipeline_phoenix/fusion_lib.py`
- **Results:** `results/fusion_ablation/` (JSON results, summary tables, `fusion_km_radclip.png`)

#### 11_unpaired_alignment_gate.ipynb — Does unpaired alignment work?
- **Status:** Negative result (route closed)
- **Question:** Can two modalities be aligned with no paired patients (an orthogonal map found from the shape of the two point clouds, after a 2026 "shared geometry" paper)?
- **What was done:** Ran the unpaired aligner on 5 pairs with a pre-set gate (lift at least 3, FOSCTTM at most 0.40, beats a random map); compared with a few true pairs.
- **Result:** passes only for gene to methylation (unpaired lift about 3.0 to 3.5); gene-slide fails `pipeline_phoenix/11_unpaired_alignment_gate.ipynb`. With 100 pairs or fewer, a plain orthogonal map beats contrastive alignment (gene-slide at 20 pairs: 3.41 vs 1.65) `pipeline_phoenix/11_unpaired_alignment_gate.ipynb`.
- **Takeaway:** Unpaired alignment works only where geometries are almost identical. The route was closed; a few true pairs are worth more.
- **Code:** `pipeline_phoenix/11_unpaired_alignment_gate.ipynb`, `pipeline_phoenix/unpaired_utils.py`
- **Results:** `results/unpaired_gate/unpaired_gate_results.csv`

#### 11b_cka_screen.ipynb — Which pairs could unpaired alignment work for?
- **Status:** Negative result
- **Question:** Does CKA (a measure of how similar two embedding sets' geometries are, 0 to 1) predict where unpaired alignment can work?
- **What was done:** Computed CKA with a shuffled null for 33 pairs.
- **Result:** pairs passing the bar (CKA at least 0.80): gene-text 0.977, gene-methylation 0.903, methylation-text 0.885; gene-slide (KEEP backbone) 0.642 `results/unpaired_gate/cka_screen.csv`.
- **Takeaway:** Only the two text pairs were left to test (notebook 11c).
- **Code:** `pipeline_phoenix/11b_cka_screen.ipynb`
- **Results:** `results/unpaired_gate/cka_screen.csv`

#### 11c_text_pair_gate.ipynb — Unpaired alignment on the text pairs
- **Status:** Negative result
- **Question:** Does the unpaired aligner work for gene-text and methylation-text?
- **What was done:** Same gate as notebook 11.
- **Result:** fails all four settings; unpaired lift 1.94 to 2.25 against a bar of 3 `pipeline_phoenix/11c_text_pair_gate.ipynb`.
- **Takeaway:** High CKA was not enough; the unpaired route was closed for good.
- **Code:** `pipeline_phoenix/11c_text_pair_gate.ipynb`
- **Results:** `results/unpaired_gate/unpaired_gate_results_text.csv`

#### 12_pooling_variants.ipynb — Richer slide pooling
- **Status:** Negative result
- **Question:** Does summarizing a slide's tiles by more than their mean help gene-to-slide alignment?
- **What was done:** Compared mean, mean+standard deviation, max and 90th percentile pooling (10 folds, pools of about 77).
- **Result:** KEEP backbone top-5, random splits: mean 0.527, mean+std 0.536, max 0.475, q90 0.513; mean+std gain on held-out sites -0.002 (KEEP backbone) and +0.003 (UNI2-h), below the +0.03 bar `pipeline_phoenix/12_pooling_variants.ipynb`.
- **Takeaway:** Plain mean pooling stays.
- **Code:** `pipeline_phoenix/12_pooling_variants.ipynb`, `pipeline_phoenix/pooling_utils.py`
- **Results:** `results/pooling/` (four alignment CSVs)

#### 13_text_native_encoders.ipynb — CONCH's and KEEP's own text encoders
- **Status:** Negative result
- **Question:** Was text anchoring weak only because the text encoder did not match the slide encoder's own text space?
- **What was done:** Embedded the sentences with CONCH's and KEEP's text towers and repeated zero-shot, trained text-to-slide and text-anchored gene-to-slide alignment.
- **Result:** text-anchored gene-to-slide top-5 (random): BGE 0.317, GatorTron 0.322, CONCH text 0.286, KEEP text 0.315; direct with no text 0.512 `results/text_native/anchored_base.csv` (note: the notebook's printed summary table gives BGE 0.336 and direct 0.530 for a different aggregation). Direct beats BGE-anchored by 0.194 (random) and 0.142 (held-out) in 10 of 10 folds `pipeline_phoenix/13_text_native_encoders.ipynb`.
- **Takeaway:** The text link is limited by what the sentences contain, whichever encoder embeds them.
- **Code:** `pipeline_phoenix/13_text_native_encoders.ipynb`, `pipeline_phoenix/text_encoder_utils.py`
- **Results:** `results/text_native/` (anchored and trained CSVs)

#### 14_text_bridge_no_pairs.ipynb — Text as a bridge between modalities never measured together
- **Status:** Negative result
- **Question:** If one dataset has slides and text and another has genes and text, can text link genes to slides?
- **What was done:** Split 377 patients into two disjoint cohorts, trained slide-to-text on one and gene-to-text on the other, and compared with a few true pairs.
- **Result:** bridge top-5 0.093 to 0.118 vs shuffled-text control (chance 0.066), gain below the +0.05 rule `pipeline_phoenix/14_text_bridge_no_pairs.ipynb`; orthogonal map from 10 true pairs 0.175, 25 pairs 0.244 `pipeline_phoenix/14_text_bridge_no_pairs.ipynb`.
- **Takeaway:** About 10 true pairs beat the text bridge.
- **Code:** `pipeline_phoenix/14_text_bridge_no_pairs.ipynb`, `pipeline_phoenix/bridge_utils.py`
- **Results:** `results/bridge/bridge_results.csv`

#### 15_chimera_uses.ipynb — Transfer to an external bladder cohort (CHIMERA)
- **Status:** Negative result
- **Question:** Does the gene-to-slide space trained on TCGA transfer to CHIMERA (176 public patients with one slide, RNA and clinical data each)?
- **What was done:** A dry run on a TCGA pseudo-cohort, then a development half, then a one-time score on a reserved half (88 patients, pool 76, chance top-5 0.066), with each CHIMERA sub-cohort centred separately.
- **Result:** dry-run transfer lift 5.01 `results/chimera/dry_run_step1_transfer.csv`; development half 3.12, held-out-TCGA-hospital reference 6.69, shuffled control 1.15 `results/chimera/step1_transfer.csv`; reserved half lift 1.83 vs control 0.83, rule failed `results/chimera/step5a_final_retrieval.csv`; per sub-cohort A 2.83, B 2.63 `results/chimera/step1b_per_cohort_bootstrap.csv`.
- **Takeaway:** Transfer is weak (about 2 to 3 times chance vs about 6.7 within TCGA). The reserved half is spent; CHIMERA was kept only as a generalization check.
- **Code:** `pipeline_phoenix/15_chimera_uses.ipynb`, `pipeline_phoenix/chimera_utils.py`, `pipeline_phoenix/prepare_chimera.py`
- **Results:** `results/chimera/` (step and dry-run CSVs, `final_score_done.json`)

#### 16_label_probes.ipynb — Do alignment or fusion help a tumour-label task?
- **Status:** Negative result
- **Question:** Do aligned or fused embeddings predict tumour labels better than a single raw modality?
- **What was done:** Regularized logistic probes for 8 labels (mutations, copy number, subtype, stage) on the cached folds of notebook 09.
- **Result:** mean AUC raw gene 0.758, methylation 0.734, protein 0.681, miRNA 0.645, slide 0.589; aligned gene 0.715; fused raw (five concatenated) 0.716; fused aligned 0.709; shuffled controls about 0.51 `results/joint_space/probe_auc_table.csv`.
- **Takeaway:** Alignment never beats raw; fusion beats only the weak modalities. Raw gene expression is the strongest single input.
- **Code:** `pipeline_phoenix/16_label_probes.ipynb`
- **Results:** `results/joint_space/probe_auc_table.csv`, `results/joint_space/probe_fold_results.csv`

#### 17_patient_graph_diagnostics.ipynb — Is a patient graph linked by biology or by hospital?
- **Status:** Superseded by the later released patient graph (run 20)
- **Question:** In a patient-to-patient similarity graph, are neighbours similar in biology or just from the same hospital?
- **What was done:** Five diagnostics (D1 same-hospital share, D2 feature recovery, D3 agreement between modalities, D4 stability across seeds, D5 hospital probe) for many graph variants; a per-entity reliability table; Step 14 tested graphs with missing modalities (31 subsets, no retraining).
- **Result:** centred mean-vector graph same-hospital neighbours 1.14 times chance (held-out hospitals); uncentred slide graph 2.04 (held-out) and 3.44 (random) `results/joint_space/graph_diag_d1_site_composition.csv`, `results/joint_space/adversarial_summary.csv`; hospital from uncentred slide embedding 0.548 vs guessing 0.109 `results/joint_space/graph_diag_d5_site_probe.csv`; FGFR3 from gene + methylation neighbours: precision 0.66, lift 4.7, recall 0.40 `results/joint_space/graph_cohort_reliability.csv`; 30 of 31 modality subsets usable `pipeline_phoenix/17_patient_graph_diagnostics.ipynb`.
- **Takeaway:** Centring removes most of the hospital structure; neighbours recover a few subtype features with low recall. The later released graph used a different design.
- **Code:** `pipeline_phoenix/17_patient_graph_diagnostics.ipynb`, `pipeline_phoenix/graph_diag_utils.py`
- **Results:** `results/joint_space/graph_*.csv`, `results/joint_space/graph_example_*.png`, `results/joint_space/missing_modality_degradation.png`; Step 14 rerun on ICE: `results/ice_pipeline/nb17_out/graph_missing_modality_table.csv`, `results/ice_pipeline/nb17_out/missing_modality_degradation.png`

#### 18_adversarial_site_head.ipynb — Adversarial removal of hospital signal
- **Status:** Negative result
- **Question:** Can training against a hospital classifier replace centring (which needs the hospital label)?
- **What was done:** Added an adversarial hospital head at four strengths (lambda 0 to 3) to the uncentred space and reran the graph diagnostics.
- **Result:** hospital from the mean vector 0.285 (lambda 0) to 0.212 (lambda 3) vs 0.036 with centring; slide graph same-hospital ratio 2.04 to 1.97 (held-out) `results/joint_space/adversarial_summary.csv`.
- **Takeaway:** The adversary removes little hospital signal; centring stays. Not tuned further.
- **Code:** `pipeline_phoenix/18_adversarial_site_head.ipynb`, `pipeline_phoenix/adversarial_utils.py`
- **Results:** `results/joint_space/adversarial_summary.csv`

#### 19_site_signal_in_slides.ipynb — Hospital and scanner signal in slide embeddings
- **Status:** Kept (used downstream: hospital centring stays the default)
- **Question:** How much of a slide embedding is hospital or scanner, and what removes it without removing biology?
- **What was done:** 353 patients from 20 hospitals, two encoders (KEEP backbone, UNI), 3 seeds; compared raw, hospital centring, ComBat (batch correction) and an RNA-based "morphology filter" against a pre-set rule (probe within 0.05 of chance, top-5 same-hospital ratio at most 1.5, biology AUC drop at most 0.02).
- **Result:** hospital probe raw 0.717 (KEEP) / 0.780 (UNI), centred 0.018 / 0.025, ComBat 0.015 / 0.025, filter 0.174 / 0.179 (chance 0.05); filter biology AUC 0.527 / 0.512 vs raw 0.644 / 0.621 `results/site_signal/site_signal_decision.csv`. Hospital is readable within one scanner and scanner within one hospital `results/site_signal/scanner_vs_hospital_probes.csv`.
- **Takeaway:** Centring and ComBat remove hospital signal at small biological cost; the filter strips biology. Hospital and scanner are confounded.
- **Code:** `pipeline_phoenix/19_site_signal_in_slides.ipynb`, `pipeline_phoenix/site_signal_utils.py`
- **Results:** `results/site_signal/site_signal_decision.csv`, `results/site_signal/site_signal_results_mean.csv`, `results/site_signal/site_signal_results_sd.csv`, `results/site_signal/site_filter_components.csv`, `results/site_signal/scanner_vs_hospital_probes.csv`, `results/site_signal/scanner_by_hospital.csv`, `results/site_signal/site_signal_arms.png`

#### 19b_scanner_centering.ipynb — Centring by scanner instead of hospital
- **Status:** Negative result
- **Question:** Does centring by scanner remove both scanner and hospital signal?
- **What was done:** 331 patients with a scanner label (17 hospitals, 9 scanners); scanner centring, scanner ComBat, and a stored-means version usable on new patients.
- **Result:** scanner probe falls to chance (0.107 / 0.108, chance 0.111) but hospital probe stays 0.525 (KEEP) / 0.593 (UNI); stored-means version hospital probe 0.566 / 0.636, top-5 ratio 1.99 / 2.01 `results/site_signal/site_signal_scanner_decision.csv`.
- **Takeaway:** Scanner centring leaves hospital signal and costs more biology; hospital centring stays.
- **Code:** `pipeline_phoenix/19b_scanner_centering.ipynb`
- **Results:** `results/site_signal/site_signal_scanner_decision.csv`, `results/site_signal/site_signal_scanner_results_mean.csv`, `results/site_signal/site_signal_scanner_results_sd.csv`, `results/site_signal/site_signal_scanner_arms.png`

#### 20_stain_normalization_study.ipynb and 20_encode_remaining.ipynb — Stain normalization study
- **Status:** Negative result
- **Question:** Does stain normalization remove the hospital pattern from slide embeddings?
- **What was done:** 198 pilot slides (126 scored patients), four arms (none, Reinhard, Macenko, Vahadane), two encoders, 3 seeds; a colour check first, then rules R1 (normalization alone passes) and R2 (adds at least 0.05 over the centred unnormalized arm). `20_encode_remaining.ipynb` is the same encoding cells run as a batch job to finish the slides; scoring ran as CPU jobs on ICE.
- **Result:** colour check passed (between-hospital colour variance ratio to unnormalized 0.17 to 0.22 for Lab a, 0.06 to 0.07 for Lab b) `results/stain_study/colour_check.csv`; hospital probe raw UNI 0.689 to 0.545 (Vahadane), KEEP 0.634 to 0.461; top-5 ratio still 2.10 to 2.65; R1 and R2 fail for every arm `results/stain_study/stain_study_decision.csv`.
- **Takeaway:** Normalization lowers the probe but leaves it about ten times chance; R2 was unreachable because centring already sits at its floor (a limit of the rule). Stain setting stays "none".
- **Code:** `pipeline_phoenix/20_stain_normalization_study.ipynb`, `pipeline_phoenix/20_encode_remaining.ipynb`, `pipeline_phoenix/stain_utils.py`, `pipeline_phoenix/run_20_encode.sbatch`
- **Results:** `results/stain_study/stain_study_decision.csv`, `results/stain_study/stain_study_results_mean.csv`, `results/stain_study/colour_check.csv`, `results/stain_study/stain_targets.json`, `results/stain_study/stain_study_arms.png`; ICE scoring copies `results/ice_pipeline/score_out/stain_study_decision.csv`, `results/ice_pipeline/score_out/stain_study_results_mean.csv`, `results/ice_pipeline/score_out/stain_study_arms.png`

#### 20b_invariance_filter.ipynb — Keeping only stain-stable dimensions
- **Status:** Negative result
- **Question:** If only embedding dimensions that stay stable across stain normalizations are kept, does hospital signal drop?
- **What was done:** Scored each dimension's stability across the four arms (no labels needed), kept the top 25, 50 or 75 percent on all slides (353 patients), and compared with random and least-stable subsets.
- **Result:** most stable 25 percent: hospital probe KEEP 0.631 vs random subset 0.688; UNI 0.688 vs 0.765; scanner probe KEEP 0.476 vs random 0.596 `results/stain_study/invariance_filter_decision.csv`, `results/stain_study/invariance_filter_results_mean.csv`.
- **Takeaway:** A small effect that fades at 50 and 75 percent and does not pass the rule.
- **Code:** `pipeline_phoenix/20b_invariance_filter.ipynb`
- **Results:** `results/stain_study/invariance_filter_decision.csv`, `results/stain_study/invariance_filter_results_mean.csv`, `results/stain_study/invariance_diagnostic.csv`, `results/stain_study/invariance_scatter.png`, `results/stain_study/invariance_filter_arms.png`; ICE copies in `results/ice_pipeline/score_out/`

#### 21_classification_check.ipynb — Which representation classifies best?
- **Status:** Descriptive
- **Question:** Before building a patient graph, which combination of modalities (raw or aligned) carries the most clinical signal?
- **What was done:** 84 representations (42 combinations of six modalities, raw and aligned) on 314 patients; logistic probes for stage, survival status and recurrence, 5 random folds; pick rule: simplest representation within 0.01 of the best mean AUC.
- **Result:** raw gene expression mean AUC 0.595; hospital-only reference 0.594; four clinical variables 0.707 (survival) and 0.691 (recurrence); all six fused 0.558 (raw) and 0.554 (aligned) `results/classification_check/classification_auc_table.csv`; only recurrence beats the hospital-only reference (pick 0.615 vs 0.568) `results/classification_check/classification_pick_by_task.csv`.
- **Takeaway:** Fusion and alignment add nothing here; signal is below standard clinical variables. Classification AUC was then dropped as the headline test in favour of time-to-event analysis.
- **Code:** `pipeline_phoenix/21_classification_check.ipynb`
- **Results:** `results/classification_check/classification_auc_table.csv`, `results/classification_check/classification_balanced_accuracy_table.csv`, `results/classification_check/classification_fold_results.csv`, `results/classification_check/classification_pick_by_task.csv`, `results/classification_check/classification_by_size.png`

#### 21b_hospital_heldout.ipynb — Classification check with whole hospitals held out (exploratory)
- **Status:** Descriptive
- **Question:** Does the signal survive when test hospitals are never seen in training?
- **What was done:** Same probes on raw representations, 32 hospitals, 5 to 8 held out per fold.
- **Result:** raw gene expression survival 0.614 and recurrence 0.609, above 0.5 in 14 and 12 of 15 folds; best recurrence miRNA + text 0.676 `results/classification_check/hospital_heldout/heldout_signal_by_task.csv`; four clinical variables survival 0.694, recurrence 0.699 `results/classification_check/hospital_heldout/heldout_auc_table.csv`.
- **Takeaway:** The signal survives held-out hospitals but stays below clinical variables, and the best pick changes with the split type.
- **Code:** `pipeline_phoenix/21b_hospital_heldout.ipynb`
- **Results:** `results/classification_check/hospital_heldout/` (AUC table, fold results, signal by task, `heldout_vs_random.png`)

---

### Shared helper modules (Phoenix)

`pipeline_phoenix/alignment_utils.py`, `tuning_utils.py`, `bridge_utils.py`, `pooling_utils.py`, `text_encoder_utils.py`, `unpaired_utils.py`, `joint_space_utils.py`, `neighbor_utils.py`, `raw_target_utils.py`, `graph_diag_utils.py`, `adversarial_utils.py`, `survival_utils.py`, `fusion_lib.py`, `clinical_text.py`, `report_extraction.py`, `omics_loaders.py`, `chimera_utils.py`, `prepare_chimera.py`, `qc_utils.py`, `safe_io.py` (atomic cache writes, added after an interrupted save emptied a results file), `site_signal_utils.py`, `stain_utils.py`, `wsi_utils.py`, `encode_slides.py`, `trident_run.py`, `export_embeddings.py`.

---

## Part B: Cross-cohort scripts and runs 1 to 19 (November 18 to 29, 2026)
### Overview

This period asked three questions. Does gene↔slide alignment hold outside TCGA-BLCA? Does it improve when the slide comes from the same piece of tissue as the RNA? And does the shared patient space stay useful when modalities are missing, when cohorts are mixed, or when it is used for survival?

The clearest result is about the slide. Frozen sections, which are cut next to the sequenced tissue, align with gene expression better than diagnostic slides from another block. This held in every fold and setting for bladder (TCGA-BLCA) and kidney (TCGA-KIRC). It survived controls for RNA sequencing plate and tumour purity, and it matched same-sample results in GTEx lung and HEST-1k. Gene↔slide and omics↔omics retrieval replicated in cervical (HTMCP-CC), lung (CPTAC-LUAD) and ovarian (PTRC-HGSOC, protein instead of RNA) cohorts.

Several things did not hold up:
- No alternative aligner (CCA, SOTAlign, TEMI-style, CoMM, text-anchored), gene filter, PCA size, encoder or nonlinear head beat the reference recipe: direct contrastive, KEEP backbone, log top 2,000 genes, PCA 64, linear heads, hospital centering.
- The aligned space adds prognostic signal beyond clinical variables and random noise in TCGA-BLCA. It does not reliably add signal beyond gene expression or omics alone, and survival gains did not replicate in other cohorts.
- A per-patient "pair-consistency" score failed on HEST-1k. It was replaced by a documented match tier, plus a frozen-vs-diagnostic pair score that passed in bladder.
- Averaging whatever modalities a patient has kept them usable. Filling in missing modalities, a dataset with no omics, and cross-cohort harmonization (per-cohort standardization, Harmony) did not meet their rules.

**Metric used throughout.** Retrieval is top-5 hit rate in fixed candidate pools: one true partner plus distractors from held-out patients. Lift = hit rate / chance.
- Pool of 20: chance 0.25, maximum lift 4.
- Pool of 76: chance about 0.066, maximum about 15.2.
- "Whole test fold" pools vary in size and are stated where used.
- "Random" means random 5-fold splits. "Held-out hospitals" means whole tissue-source sites are held out. Usually 5 folds × 5 seeds.

**Survival.** Penalized Cox (penalizer 1.0) on clinical covariates plus the first 10 principal components of an embedding, 5 folds × 5 repeats, C-index. Each embedding is compared with a random 64-dimension Gaussian embedding.

**Status words.** "Fail" means the tested change or claim did not meet its rule. For tests of alternatives, that means the existing choice was kept.

**Excluded patient.** From run 11 onward, patient TCGA-CF-A9FH (negative follow-up time) is excluded from survival analyses.

All pass rules below were fixed before the run unless marked exploratory.

---

### A. Cross-cohort scripts (Nov 18–19)

Shared recipe for this section (`pipeline_phoenix/crosscohort_utils.py`):
- centering, random or group splits, PCA, then direct contrastive, CCA or a shuffled-pairs control;
- top-5 in fixed pools;
- default rule: top-5 gain ≥ 0.03 and positive in ≥ 80% of folds.

#### TCGA preprocessing check — gene-input variants
- **Status:** Fail (pre-set rule not met)
- **Question:** Does a different gene input (number of genes, log or raw) improve gene↔slide alignment over log top 2,000 genes?
- **Pass rule:** A variant replaces the default if its top-5 gain is ≥ 0.03 and positive in ≥ 80% of folds.
- **What was done:** Eight gene-input variants (top 1,000 / 2,000 / 5,000 / all genes × log / raw) were compared on TCGA-BLCA gene↔diagnostic-slide retrieval, with random and held-out-hospital splits.
- **Result:** Pool-20 lift, random / held-out hospitals:
  - log top 2,000: 3.12 / 2.94
  - top 5,000: 3.20 / 2.99
  - all genes: 3.19 / 3.06
  - raw input was always slightly lower
  - top 5,000 and all genes gained +0.01 to +0.03 top-5 but were positive in only 67–93% of folds
  - gene↔methylation saturates at pool 20 (3.94–4.00), so later runs also report pool 76 or the whole test fold

  Source: `docs/project_record/02_findings.md`. The summary results file for this run is not among the available results, so these numbers could not be checked against a results file.
- **Takeaway:** Log top 2,000 genes stays, now as a tested choice. Later runs report a larger pool because pool 20 saturates for omics pairs.
- **Code:** `pipeline_phoenix/tcga_preproc_check.py`, `pipeline_phoenix/crosscohort_utils.py`. **Plan:** none (rule in `crosscohort_utils.py`). **Results:** not published (see note above).

#### CHIMERA RNA-region pooling — tiles inside the RNA-sampled region
- **Status:** Fail (pre-set rule not met)
- **Question:** In CHIMERA (non-muscle-invasive bladder cancer), does averaging only the slide tiles inside the region sampled for RNA improve gene↔slide alignment?
- **Pass rule:** Region-pooled beats tissue-only and random-tissue pooling by ≥ 0.03 top-5, positive in ≥ 80% of folds.
- **What was done:** CHIMERA coordinates and RNA-region masks were downloaded from the public bucket, with checksums verified. Five pooling arms were compared with within-CHIMERA cross-validation: whole slide, tissue only, inside the mask, outside the mask, and random tissue tiles. A separate Cox check compared the region-pooled and tissue-pooled vectors for progression.
- **Result:**
  - Retrieval (162 patients with a mask, pool-20 lift, direct, PCA 64): whole slide 2.10, tissue only 2.23, random tissue tiles 2.22, outside region 2.14, inside RNA region 2.40; shuffled 0.92–1.04. The region arm gained +0.04 top-5 over tissue and random tiles but was positive in only 60–72% of folds. Source: `docs/project_record/02_findings.md`; the mask-pooling results file is not among the available results.
  - Progression (Cox; clinical C-index 0.707): gene 0.717; slide, tissue only 0.671; slide, RNA region 0.686; aligned gene + tissue 0.694; aligned gene + region 0.690. Nothing beats random by the survival rule (best: gene, +0.034 vs random, 72% of folds). `results/crosscohort/chimera_surv/chimera_survival_summary.csv`
- **Takeaway:** The RNA region was the best arm but not consistently. Caveats: the challenge's own UNI features at 40x were used, not our pipeline, and the challenge tiles cover about 2.6× the tissue-mask area. CHIMERA was later re-encoded with our pipeline in a later run, outside this catalogue.
- **Code:** `pipeline_phoenix/download_chimera_s3.py`, `pipeline_phoenix/chimera_mask_pool.py`, `pipeline_phoenix/chimera_mask_pool.sbatch`, `pipeline_phoenix/chimera_mask_align.py`, `pipeline_phoenix/chimera_survival.py`. **Plan:** none. **Results:** `results/crosscohort/chimera_surv/chimera_survival_summary.csv`, `results/crosscohort/chimera_surv/chimera_survival_folds.csv`.

#### TCGA region match — frozen vs diagnostic slides
- **Status:** Pass (pre-set rule met)
- **Question:** Does gene↔slide alignment improve when the slide is the frozen section cut from the piece whose middle was sequenced, rather than the diagnostic slide from a different block?
- **Pass rule:** Frozen minus diagnostic top-5 gain ≥ 0.03, positive in ≥ 80% of folds.
- **What was done:** TCGA-BLCA patients with gene expression, diagnostic slide, tumour frozen slide and methylation were used: 380 patients from 33 hospitals. Normal and metastasis frozen slides were excluded. The comparison covered KEEP and UNI, PCA 32 and 64, direct and CCA, and random and held-out-hospital splits, with gene↔methylation as a reference pair.
- **Result:**
  - KEEP, PCA 64, direct, lift at pool 20 / pool 76:
    - diagnostic: random 3.15 / 8.04, held-out 2.96 / 6.91
    - frozen: random 3.64 / 11.15, held-out 3.61 / 10.78
    - gene↔methylation: 4.00 / 15.11 (random)

    `results/crosscohort/region_match/region_match_summary.csv`
  - Frozen minus diagnostic was +0.11 to +0.29 top-5 across all 16 encoder × PCA × method × split settings (pools 20 and 76), positive in 25 of 25 folds in every setting. With KEEP, PCA 64, direct, pool 20 it was +0.123 random and +0.164 held-out. `results/crosscohort/region_match/region_match_verdict.csv`
- **Takeaway:** Tissue proximity matters. This became the main design change of the period: frozen slides in the shared space.
- **Code:** `pipeline_phoenix/region_match_tcga.py`, `pipeline_phoenix/download_tcga_frozen.sbatch`, `pipeline_phoenix/crosscohort_utils.py`. **Plan:** none. **Results:** `results/crosscohort/region_match/region_match_summary.csv`, `results/crosscohort/region_match/region_match_verdict.csv`, `results/crosscohort/region_match/region_match_folds.csv`.

#### RNA-plate control — is the frozen gain a sequencing-batch artefact?
- **Status:** Pass (pre-set rule met)
- **Question:** Does the frozen-over-diagnostic gain survive centering on, and holding out, RNA sequencing plates?
- **Pass rule:** Frozen beats diagnostic by ≥ 0.03 top-5, positive in ≥ 80% of folds, in every centering × split setting.
- **What was done:** Each patient was mapped to an RNA plate using GDC aliquot barcodes: 378 patients, 28 plates. Plate and hospital overlap partly (normalized mutual information 0.52, from the run log). Centering by hospital, by plate, or by both was crossed with three split types: random, hospitals held out, and plates held out.
- **Result:**
  - Frozen minus diagnostic at pool 20 (direct): +0.121 to +0.155 top-5, positive in 100% of folds in all 9 settings. CCA gave +0.130 to +0.206. `results/crosscohort/plate_control/plate_control_verdict.csv`
  - Plate-centered, plates held out, pool 76: diagnostic 6.82 vs frozen 10.54. `results/crosscohort/plate_control/plate_control_summary.csv`
- **Takeaway:** The gain is not a sequencing-plate artefact. Purity was tested later (run 13C).
- **Code:** `pipeline_phoenix/region_match_plate.py`. **Plan:** none. **Results:** `results/crosscohort/plate_control/plate_control_summary.csv`, `results/crosscohort/plate_control/plate_control_verdict.csv`, `results/crosscohort/plate_control/plate_control_folds.csv`.

#### HEST-1k region test — same half vs other half of a section
- **Status:** Pass (pre-set rule met)
- **Question:** In spatial transcriptomics sections, does RNA align better with the image of the same half of the section than with the other half?
- **Pass rule:** Same-half minus other-half top-5 gain ≥ 0.03, positive in ≥ 80% of folds.
- **What was done:** 194 Visium / Visium HD human cancer sections (160 patient groups, many organs) were each split at the median x coordinate.
  - RNA = log counts-per-million of summed spot counts.
  - Image = mean spot feature (UNI and KEEP).
  - Retrieval used held-out patient groups.
  - Half-matching accuracy was also computed.
- **Result:**
  - KEEP, direct, pool 20: same half 3.66 vs other half 3.50. Whole test fold (about 78 candidates): 11.49 vs 10.10. `results/crosscohort/hest_region/hest_region_summary.csv`
  - Gain: +0.040 top-5 at pool 20 (92% of folds) and +0.089 on the whole fold (100%). This was recomputed from `results/crosscohort/hest_region/hest_region_folds.csv`.
  - Half-matching accuracy on held-out patients: KEEP 168/194 = 0.87, UNI 172/194 = 0.89, chance 0.5. Computed from `results/crosscohort/hest_region/hest_half_accuracy.csv` (per-section margins averaged over seeds).
- **Takeaway:** The region effect also appears within a single section. Retrieval across sections is driven mostly by organ and section identity, so the half comparison is the informative part.
- **Code:** `pipeline_phoenix/download_hest.py`, `pipeline_phoenix/encode_hest.py`, `pipeline_phoenix/hest_region.py`, `cluster_scripts/ice/hest_after_encode.sh`. **Plan:** none. **Results:** `results/crosscohort/hest_region/hest_region_summary.csv`, `results/crosscohort/hest_region/hest_region_folds.csv`, `results/crosscohort/hest_region/hest_half_accuracy.csv`.

#### HTMCP-CC replication — cervical cancer cohort
- **Status:** Descriptive (no pass rule)
- **Question:** Do gene↔methylation, gene↔miRNA and gene↔slide alignments replicate in an independent cohort (HIV-positive cervical cancer, Uganda)?
- **Pass rule:** none (descriptive).
- **What was done:**
  - GDC-format loaders were built for STAR TPM gene expression, miRNA, EPIC methylation (top 2,000 probes) and clinical data.
  - Slides were encoded with the same pipeline.
  - Splits were random, 5 folds × 5 seeds, with no hospital centering; test folds held about 24 patients.
  - TCGA-BLCA was rerun the same way for comparison.
- **Result:** Direct, PCA 64, lift at pool 20 / whole test fold (`results/crosscohort/htmcp/replication_summary.csv`):
  - gene↔methylation (120 patients): 3.91 / 4.65
  - gene↔miRNA (118): 3.78 / 4.41
  - gene↔slide, KEEP (123): 2.89 / 3.33
  - gene↔slide, UNI: 2.86 / 3.31
  - gene↔slide, KEEP with CCA: 2.53 / 2.87
  - shuffled: 0.84–1.15
  - TCGA-BLCA run the same way, not centered: gene↔methylation 4.00, gene↔slide KEEP 3.04
- **Takeaway:** Omics pairs come near the maximum and gene↔slide lands near 3 in a different cancer, population and lab, with test folds of only about 24 patients.
- **Code:** `pipeline_phoenix/download_htmcp_cc.py`, `pipeline_phoenix/download_htmcp_cc.sbatch`, `pipeline_phoenix/htmcp_loaders.py`, `pipeline_phoenix/htmcp_replication.py`. **Plan:** none. **Results:** `results/crosscohort/htmcp/replication_summary.csv`, `results/crosscohort/htmcp/replication_folds.csv`.

#### CPTAC-LUAD replication — lung adenocarcinoma
- **Status:** Descriptive (no pass rule)
- **Question:** Do the same pairs replicate in lung adenocarcinoma?
- **Pass rule:** none (descriptive).
- **What was done:** Slides were downloaded from IDC (DICOM), one primary-tumour slide per patient. GDC files were restricted to primary-tumour samples. Same recipe as HTMCP-CC; test folds held about 46 patients.
- **Result:** Direct, PCA 64, lift at pool 20 / whole fold (`results/crosscohort/cptac/replication_summary.csv`):
  - gene↔methylation (227 patients): 3.78 / 8.31
  - gene↔miRNA (228): 3.98 / 8.96
  - gene↔slide, KEEP (228): 3.21 / 5.79
  - gene↔slide, UNI: 3.10 / 5.64
  - shuffled: 0.97–1.11
- **Takeaway:** Replicates, with gene↔slide slightly above TCGA-BLCA diagnostic. Mutation and copy-number pairs were not run for this cohort.
- **Code:** `pipeline_phoenix/cptac_luad_ice.sh`, `pipeline_phoenix/cptac_replication.py`. **Plan:** none. **Results:** `results/crosscohort/cptac/replication_summary.csv`, `results/crosscohort/cptac/replication_folds.csv`.

#### PTRC-HGSOC replication — ovarian cancer, protein↔slide
- **Status:** Descriptive (no pass rule)
- **Question:** Does slide alignment replicate when the molecular side is a proteome instead of RNA?
- **Pass rule:** none (descriptive).
- **What was done:**
  - Data: 158 patients with a proteome (7,677 proteins after filtering) and FFPE slides, two per sample, from three contributing sites.
  - Slides were encoded with the same pipeline. One slide with a corrupt image tile was excluded; its sample kept its second slide.
  - Slide vector = mean of the patient's slides.
  - Settings: not centered or site-centered, with random splits or whole sites held out.
- **Result:** Direct, PCA 64, lift at pool 20 / whole fold (`results/ptrc/replication_summary.csv`):

  | Setting | KEEP | UNI |
  |---|---|---|
  | Not centered, random | 3.69 / 5.50 | 3.62 / 5.42 |
  | Site-centered, random | 3.65 / 5.46 | 3.52 / 5.16 |
  | Whole sites held out (test folds about 53) | 3.25 / 6.49 | 3.01 / 5.81 |

  CCA was similar (KEEP not centered 3.72). Shuffled: 0.91–1.06.
- **Takeaway:** This is the highest slide-pair lift of any cohort, and the first with protein. Caveat: two slides are averaged per patient, while other cohorts have one; run 13 tests this. There was no survival test (no follow-up times).
- **Code:** `pipeline_phoenix/ptrc_ice.sh`, `pipeline_phoenix/ptrc_replication.py`. **Plan:** none. **Results:** `results/ptrc/replication_summary.csv`, `results/ptrc/replication_folds.csv`.

#### Extra replication pairs — mutation, copy number, miRNA, protein
- **Status:** Descriptive (no pass rule)
- **Question:** How do gene↔mutation, gene↔copy-number, gene↔miRNA and gene↔protein (RPPA) align under the replication recipe?
- **Pass rule:** none (descriptive).
- **What was done:** Same recipe as the replications: not centered, random splits, PCA 64, direct, CCA and shuffled. Only the TCGA-BLCA part completed. The HTMCP-CC and CPTAC-LUAD mutation and copy-number pairs stopped on empty inputs and were not rerun.
- **Result:** TCGA-BLCA, direct, PCA 64, pool-20 lift:
  - gene↔mutation (408 patients): 1.42
  - gene↔copy number (404): 2.83
  - gene↔miRNA (405): 3.92
  - gene↔protein (340): 3.77
  - shuffled: 0.95–1.04

  Recomputed from `results/crosscohort/extra/replication_extra_folds.csv`.
- **Takeaway:** Sparse binary mutation calls align weakly. Copy number aligns moderately. miRNA and protein align strongly.
- **Code:** `pipeline_phoenix/replication_extra.py`. **Plan:** none. **Results:** `results/crosscohort/extra/replication_extra_folds.csv`.

#### Cross-cohort survival benchmark — does any embedding add prognostic signal?
- **Status:** Fail (pre-set rule not met)
- **Question:** Do single-modality or aligned embeddings add to clinical variables for overall survival in TCGA-BLCA, HTMCP-CC and CPTAC-LUAD?
- **Pass rule:** Beat the random-embedding control by ≥ 0.02 C-index in ≥ 80% of folds.
- **What was done:** The Cox benchmark (see overview) was run per cohort. The aligned vector is the mean of the two 64-dimension direct embeddings, fitted on all patients without outcomes. Clinical covariates were:
  - TCGA-BLCA: age, stage, high grade, sex
  - HTMCP-CC: age, FIGO stage, grade
  - CPTAC-LUAD: age, stage
- **Result:**
  - **TCGA-BLCA** (377 patients, 169 deaths): clinical 0.657; gene 0.673 (+0.024 vs random, 84% of folds, passes); diagnostic slide 0.665 (+0.016); frozen slide 0.651 (+0.002); aligned gene↔diagnostic 0.654 (+0.005); aligned gene↔frozen 0.679 (+0.030, 80%, passes); random 0.649. `results/crosscohort/survival/survival_summary.csv`
  - **HTMCP-CC** (116 patients, 72 deaths): clinical 0.600; gene 0.606 (+0.053, 64%); slide 0.561; aligned 0.569; random 0.553. Methylation subset (113 patients): clinical 0.588, methylation 0.584 (+0.055, 76%). Nothing passes. `results/crosscohort/survival/survival_summary.csv`
  - **CPTAC-LUAD** (205 patients, 55 deaths): clinical 0.636; gene 0.663 (+0.040, 68%); slide 0.658 (+0.034, 68%); aligned 0.635 (+0.012, 56%); random 0.623. Nothing passes. Recomputed from `results/crosscohort/cptac/survival_folds.csv`.
  - **CHIMERA progression:** see the CHIMERA entry.
- **Takeaway:** Only two TCGA embeddings meet the rule (gene, and aligned gene↔frozen). Nothing replicates in the smaller cohorts. Run 1 later showed that the TCGA aligned gain is not clearly beyond omics alone.
- **Code:** `pipeline_phoenix/survival_crosscohort.py`, `pipeline_phoenix/cptac_replication.py`. **Plan:** none. **Results:** `results/crosscohort/survival/survival_summary.csv`, `results/crosscohort/survival/survival_folds.csv`, `results/crosscohort/cptac/survival_folds.csv`.

#### Alternative aligners — SOTAlign and TEMI-style
- **Status:** Fail (pre-set rule not met)
- **Question:** Does a published alignment objective beat our direct contrastive alignment, within TCGA (E1) or when transferring TCGA → CHIMERA (E2)?
- **Pass rule:**
  - E1: gain ≥ 0.03 top-5, positive in ≥ 80% of folds.
  - E2: +0.5 lift in every seed.
- **What was done:**
  - SOTAlign was ported as a CCA teacher, a SigLIP pair loss and an optimal-transport loss on unpaired samples. Half of CHIMERA was given to it as unpaired data for E2.
  - TEMI-style = our heads + its residual term + masked gene reconstruction. Its label-dependent parts were not ported.
  - Both were run on the same folds, pools and controls as the reference.
- **Result:**
  - E1, gene↔slide (diagnostic), lift at pool 20 / 76 (`results/crosscohort/alt_methods/e1_summary.csv`):
    - random: direct 3.12 / 8.12, CCA 3.09 / 7.52, TEMI-style 3.16 / 8.14, SOTAlign 2.97 / 7.28
    - held-out hospitals: direct 2.94 / 6.87, TEMI-style 2.95 / 6.68, SOTAlign 2.74 / 6.03
    - gene↔methylation was at the ceiling (about 4.0 / 15.1) for all methods
  - Best E1 challenger: TEMI-style +0.011 top-5 (73% of folds). SOTAlign was never positive at pool 20. `results/crosscohort/alt_methods/e1_verdict.csv`
  - E2, pool 76, PCA 32 / 64: direct 2.68 / 2.60, SOTAlign 2.55 / 2.41, TEMI-style 2.37 / 2.33, CCA 2.52 / 1.91, shuffled 0.94 / 1.22. `results/crosscohort/alt_methods/e2_summary.csv`
- **Takeaway:** With frozen encoders these objectives recover the same shared signal. Weak transfer to CHIMERA is not an alignment-objective problem.
- **Code:** `pipeline_phoenix/alt_aligners.py`, `pipeline_phoenix/alt_align_run.py`. **Plan:** none. **Results:** `results/crosscohort/alt_methods/e1_summary.csv`, `results/crosscohort/alt_methods/e1_verdict.csv`, `results/crosscohort/alt_methods/e2_summary.csv`.

#### CoMM — a learned fusion method
- **Status:** Fail (pre-set rule not met)
- **Question:** Does CoMM, a synergy-aware fusion method (ICLR 2025) that learns one joint patient vector, beat our aligned vector for survival?
- **Pass rule:** CoMM beats the aligned vector by ≥ 0.02 C-index in ≥ 80% of folds.
- **What was done:** CoMM was ported onto our features with its loss unchanged and feature-vector augmentations. It was compared with the aligned vector, plain concatenation and the random control on the survival benchmark's folds. Retrieval from its single-modality views was a secondary check.
- **Result:**
  - C-index, clinical / aligned / concatenation / CoMM / random:
    - TCGA gene + frozen: 0.657 / 0.679 / 0.671 / 0.671 / 0.649
    - TCGA gene + diagnostic: 0.657 / 0.654 / 0.653 / 0.666 / 0.649
    - HTMCP-CC: 0.600 / 0.569 / 0.591 / 0.578 / 0.553
    - CPTAC-LUAD: 0.636 / 0.635 / 0.631 / 0.610 / 0.623

    `results/crosscohort/comm/comm_survival_summary.csv`
  - CoMM minus aligned: TCGA frozen −0.008 (32% of folds), TCGA diagnostic +0.012 (72%), HTMCP-CC +0.009 (56%), CPTAC-LUAD −0.025 (40%).
  - Concatenation of gene + frozen also beats random by the rule (+0.022, 80%). `results/crosscohort/comm/comm_survival_summary.csv`
  - Retrieval (gene↔slide lift, pool 20 / larger pool): TCGA frozen, CoMM 2.53 / 5.07 vs direct 3.66 / 11.12 (pool 76); CPTAC-LUAD, CoMM 2.25 / 3.29 vs direct 3.12 / 5.19 (whole fold). `results/crosscohort/comm/comm_retrieval_summary.csv`
- **Takeaway:** A more elaborate objective adds nothing at this sample size. What helped was matching the tissue region.
- **Code:** `pipeline_phoenix/comm_port.py`, `pipeline_phoenix/comm_run.py`. **Plan:** none (rule in the script). **Results:** `results/crosscohort/comm/comm_survival_summary.csv`, `results/crosscohort/comm/comm_survival_folds.csv`, `results/crosscohort/comm/comm_retrieval_summary.csv`, `results/crosscohort/comm/comm_retrieval_folds.csv`.

---

### B. Runs 1–19 (Nov 25–29)

#### Run 1 — frozen slide in the five-modality shared space
- **Status:** Kept (used downstream)
- **Question:** Does the gene-hub shared space (gene expression + slide, methylation, miRNA, protein) improve when its slide is the frozen section instead of the diagnostic slide?
- **Pass rule:**
  - R1 retrieval: mean top-5 over the four slide pairs (pool 20) is ≥ 0.03 higher with frozen slides, in ≥ 80% of folds, for both split types.
  - R2 survival: the frozen aligned vector beats random and beats omics only, each by ≥ 0.02 C-index in ≥ 80% of folds.
  - R3 graph: descriptive.
- **What was done:** TCGA-BLCA: 411 patients and 35 hospitals in the cohort table, 383 with both slide types. Gene hub, KEEP slides, hospital centering, PCA 64, 5 folds × 5 seeds. Only the slide type changes between the two arms.
- **Result:**
  - R1 passes: +0.113 top-5 (random) and +0.130 (held-out hospitals), positive in 25 of 25 folds. `results/runs_nov25/run1/R1_retrieval.csv`
  - Slide-pair lifts at pool 20, diagnostic → frozen, random: slide↔gene 3.12 → 3.65, slide↔methylation 2.78 → 3.18, slide↔miRNA 2.69 → 3.21, slide↔protein 2.65 → 3.01. Recomputed from `results/runs_nov25/run1/retrieval_folds.csv`.
  - R2 fails: all modalities with frozen slide 0.684 (+0.035 vs random, 84%), but only +0.017 vs omics only (0.668; 88% of folds; needs 0.02). Other C-indexes: diagnostic space 0.673, gene + frozen 0.687, clinical 0.657, random 0.649. `results/runs_nov25/run1/R2_survival.csv`
  - R3: the "all available" graph recovered 10 key features with diagnostic slides vs 8 with frozen, so the frozen arm does not recover ≥ 2 more. `results/runs_nov25/run1/graph_table.csv`
- **Takeaway:** Frozen slides clearly improve the slide links across all four partner modalities. The survival benefit is beyond clinical variables and noise but not clearly beyond omics alone. The frozen space became the base for runs 7, 10 and 14.
- **Code:** `pipeline_phoenix/run1_frozen_shared.py`. **Plan:** none (rules in the script header). **Results:** `results/runs_nov25/run1/R1_retrieval.csv`, `results/runs_nov25/run1/R2_survival.csv`, `results/runs_nov25/run1/retrieval_folds.csv`, `results/runs_nov25/run1/survival_folds.csv`, `results/runs_nov25/run1/graph_table.csv`, `results/runs_nov25/run1/missing_modality.csv`.

#### Run 4b — nonlinear projection heads
- **Status:** Fail (pre-set rule not met)
- **Question:** Do one-hidden-layer heads (128 or 256 units) align better than linear heads?
- **Pass rule:** Top-5 gain ≥ 0.03, positive in ≥ 80% of folds, for both split types (pool 20), per pair.
- **What was done:** Gene paired with diagnostic slide, frozen slide, methylation and protein. Same loss and training settings; 5 folds × 5 seeds.
- **Result:** Nonlinear minus linear at pool 20:
  - gene↔diagnostic slide: −0.084 to −0.101
  - gene↔frozen slide: −0.062 to −0.080
  - gene↔protein: −0.038 to −0.056
  - gene↔methylation: about −0.001 (tied)
  - positive in 0–8% of folds

  `results/runs_nov25/run4/heads_verdict.csv`
- **Takeaway:** Linear heads stay.
- **Code:** `pipeline_phoenix/run4_controls.py`. **Plan:** none (rules in the script header). **Results:** `results/runs_nov25/run4/heads_verdict.csv`, `results/runs_nov25/run4/heads_folds.csv`.

#### Run 4c — aligned vs raw features for survival (exploratory)
- **Status:** Negative result
- **Question:** Is the aligned vector prognostic because it is aligned, or only because it is compact?
- **Pass rule:** As run 4a: aligned minus raw ≥ 0.02 C-index, positive in ≥ 80% of folds (10 components). Run 4c is exploratory because it was added after seeing 4a.
- **What was done:** Run 4a's raw control was whitened before taking 10 components, which made it too weak; its numbers are not used. Run 4c rebuilt the raw control without whitening: per-modality PCA 64, blocks scaled to unit variance, concatenated, then PCA 64. It used the same patients, folds and Cox test.
- **Result:**
  - Aligned frozen minus raw gene + frozen: +0.028 with 10 components (96% of folds), −0.013 with 64 (40%).
  - Minus raw gene (64-d): +0.011 (80%) and +0.032 (76%).
  - Minus all genes unreduced: +0.006 (68%) and −0.009 (40%).

  `results/runs_nov25/run4c/raw_unwhitened_summary.csv`
- **Takeaway:** No consistent benefit of alignment for survival over raw features. The one passing contrast flips sign with 64 components.
- **Code:** `pipeline_phoenix/run4c_raw_unwhitened.py` (4a: `pipeline_phoenix/run4_controls.py`). **Plan:** none. **Results:** `results/runs_nov25/run4c/raw_unwhitened_summary.csv`, `results/runs_nov25/run4c/raw_unwhitened_folds.csv`.

#### Run 7 — leave-one-out retrieval across modalities
- **Status:** Pass (pre-set rule met)
- **Question:** Given one modality of a held-out patient, can it retrieve all of that patient's other modalities, whichever modality is the query?
- **Pass rule:**
  - Works: every query's weakest target has lift ≥ 2 in ≥ 80% of folds, for both split types (frozen arm).
  - Consistent: lowest mean lift ≥ 80% of the highest.
  - Frozen: "all four hit" rate averaged over queries is ≥ 0.03 higher with frozen than diagnostic slides, in ≥ 80% of folds.
  - Because pair lifts were already known from run 1, "works" was partly known in advance.
- **What was done:** The run 1 embeddings were reused without retraining. Held-out patients with all five modalities were used. Pool of 20 (chance 0.25 per target, 100 draws) plus the whole test fold.
- **Result:**
  - All rules pass. Weakest-target lift ≥ 2 in 100% of folds (minimum 2.31).
  - Consistency ratio 0.86 (random) and 0.85 (held-out hospitals).
  - Share of patients retrieving all four other modalities in the top 5, frozen, held-out hospitals: gene 0.82, methylation 0.68, miRNA 0.66, protein 0.61, slide 0.53. `results/runs_nov25/run7/leave_one_out_summary.csv`
  - Frozen minus diagnostic "all hit": +0.107 (random) and +0.113 (held-out), 100% of folds. Mean all-hit was 0.66 with frozen slides vs 0.55 with diagnostic. Recomputed from `results/runs_nov25/run7/leave_one_out_folds.csv`.
- **Takeaway:** Any single modality can locate a patient's full record in a small pool. The slide is the weakest query.
- **Code:** `pipeline_phoenix/run7_leave_one_out.py`. **Plan:** none (rules in the script header). **Results:** `results/runs_nov25/run7/leave_one_out_summary.csv`, `results/runs_nov25/run7/leave_one_out_folds.csv`.

#### Run 8 — per-patient pair-consistency score (HEST-1k, Test A)
- **Status:** Fail (pre-set rule not met)
- **Question:** Can a score judge a single RNA–image pair, telling the same half of a section from the other half?
- **Pass rule:** Single-pair AUC ≥ 0.62, patient-group bootstrap lower bound > 0.55, permutation p < 0.05, and better than a CCA baseline. These are the plan's v3 rules. They were revised before any score was read, after the v2 design fell below its minimum of 80 patient groups.
- **What was done:**
  - Organs with ≥ 15 patient groups were used (bowel, kidney, brain): 103 groups.
  - Whole groups were held out, with folds stratified by organ.
  - Each score was z-scored against other patients of the same organ.
  - The permutation test used 200 shuffled trainings.
- **Result:**
  - AUC 0.571 (0.547–0.600); by study 0.526–0.636; UNI 0.552; CCA 0.540. `results/runs_nov25/run8/test_a_results.csv`
  - Permutation null: maximum 0.524 over 200 shuffles (p about 0.005). `results/runs_nov25/run8/permutation_auc.csv`
  - Secondary: same or other half vs another patient, AUC 0.966. The score recognises the section, not the region. `results/runs_nov25/run8/test_a_results.csv`
- **Takeaway:** There is no per-patient region score. Following the plan's decision table, a documented match tier is reported instead, and Tests B to D were not run.
- **Code:** `pipeline_phoenix/run8_pair_score.py`. **Plan:** `docs/plans/confidence_score_test_plan.md`. **Results:** `results/runs_nov25/run8/test_a_results.csv`, `results/runs_nov25/run8/permutation_auc.csv`, `results/runs_nov25/run8/scores_keep_features_backbone.csv`, `results/runs_nov25/run8/scores_uni_features.csv`.

#### Run 9 — one reference table for alignment choices
- **Status:** Fail (pre-set rule not met)
- **Question:** On identical patients, folds and pools, does any alternative tried over the project replace the reference recipe?
- **Pass rule:** A variant replaces the reference if, on gene↔frozen slide at pool 20, its top-5 gain is ≥ 0.03 and positive in ≥ 80% of folds for both split types, and it does not lose ≥ 0.03 on gene↔methylation. A winner would also need fresh-split confirmation. Encoder rows on diagnostic slides are judged on gene↔diagnostic.
- **What was done:** About 20 one-change variants were compared:
  - method: CCA, SOTAlign, TEMI-style, CoMM, orthogonal (Procrustes) map, shuffled
  - PCA size: 16 / 32 / 128
  - no hospital centering
  - gene filter: 1,000 / 5,000 / all genes
  - one hidden layer
  - slide encoders

  Pairs: gene with frozen slide, diagnostic slide, methylation and miRNA. TCGA-BLCA patients with both slide types (378, per `docs/project_record/02_findings.md`).
- **Result:**
  - Reference gene↔frozen, random / held-out: 3.66 / 3.61 at pool 20 and 11.06 / 10.74 at pool 76.
  - Reference gene↔diagnostic: 3.14 / 2.96 and 8.07 / 6.76.
  - Strongest frozen alternatives at pool 76: all genes 11.66 / 11.54; CCA 11.20 / 11.00.
  - Weakest: CoMM 4.87 / 4.82; nonlinear head 8.41 / 8.27; orthogonal map 8.59 / 8.26.
  - Shuffled about 1.0.

  Recomputed from `results/runs_nov25/run9/reference_table.csv`.
  - No variant passes on gene↔frozen at pool 20. On diagnostic slides, PCA 32 and all genes pass for held-out hospitals only. `results/runs_nov25/run9/reference_verdicts.csv`
- **Takeaway:** The reference recipe stands: direct contrastive, KEEP backbone, hospital centering, log top 2,000 genes, PCA 64, linear heads.
- **Code:** `pipeline_phoenix/run9_reference.py`. **Plan:** none (rules in the script header). **Results:** `results/runs_nov25/run9/reference_table.csv`, `results/runs_nov25/run9/reference_verdicts.csv`, `results/runs_nov25/run9/slide_frozen_folds.csv`, `results/runs_nov25/run9/slide_DX_folds.csv`, `results/runs_nov25/run9/meth_folds.csv`, `results/runs_nov25/run9/mirna_folds.csv`.

#### Run 10 — missing modalities within TCGA-BLCA
- **Status:** Pass (pre-set rule met)
- **Question:** If a patient has only some modalities, is their vector still usable, and does filling in the missing modalities help?
- **Pass rule:**
  - Usable: retained signal ≥ 0.70, patient-bootstrap lower bound > 0.60, same-hospital neighbour ratio ≤ 1.5, held-out hospitals.
  - An arm beats A if it is ≥ 0.05 higher with a bootstrap interval above 0. The primary comparison is the best of B, D and E vs A on slide only, with Holm correction.
- **What was done:**
  - Data: the run 1 frozen space, with 315 complete held-out patients per seed.
  - Modalities were hidden at test time.
  - Retained signal = (AUC of six key features − 0.5) relative to the full vector, from 5 nearest neighbours.
  - Arms: A = average of the modalities present; B = fill from clinically similar training patients; C = random fill; D = cross-modal fill; E = linked per-modality graphs.
- **Result:**
  - Arm A, retained signal (held-out hospitals): slide only 0.73 (0.65–0.81), gene 0.98, methylation 1.00, miRNA 0.81, protein 0.90, two random modalities 0.97, realistic missingness pattern (96 truly incomplete patients) 0.98. `results/runs_nov25/run10/missing_results.csv`
  - Every single modality is usable. Same-hospital ratio 1.07–1.13 (run log).
  - On slide only, compared with A: D −0.040 (−0.111 to +0.029), E −0.170, B −0.393. No arm beats A.
  - Clinical-similarity fill beats random fill by +0.13 to +0.20 but stays far below A.
  - Unknown-hospital version, slide only: 0.75, same-hospital ratio 1.28.

  `results/runs_nov25/run10/missing_results.csv`
- **Takeaway:** Average whatever modalities are present; do not fill in missing ones.
- **Code:** `pipeline_phoenix/run10_missing_modality.py`. **Plan:** `docs/plans/missing_modality_test_plan.md`. **Results:** `results/runs_nov25/run10/missing_results.csv`.

#### KIRC K1 — second cancer, frozen-slide alignment
- **Status:** Pass (pre-set rule met)
- **Question:** Does gene↔frozen-slide alignment replicate in kidney clear-cell carcinoma (TCGA-KIRC), a cancer the pipeline was not tuned on?
- **Pass rule:** Gene↔frozen top-5 at pool 20 beats shuffled pairs by mean ≥ 0.03, positive in ≥ 80% of folds, for both split types.
- **What was done:**
  - 508 patients were downloaded from the GDC (one frozen tumour slide each, plus omics). After tissue checks, 493 patients from 18 hospitals were used.
  - Same pipeline as run 1, frozen arm only.
  - Methylation combines the 27K and 450K arrays (shared probes).
- **Result:**
  - Gain over shuffled: +0.632 (random) and +0.609 (held-out hospitals), 25 of 25 folds each. `results/kirc_k1/K1_retrieval.csv`
  - Lift at pool 20, random / held-out:
    - gene↔slide 3.52 / 3.39 (shuffled 0.99 / 0.95)
    - slide↔methylation 3.04 / 2.88
    - slide↔miRNA 3.00 / 2.95
    - slide↔protein 3.22 / 3.12
    - omics pairs 3.27–3.98

    Recomputed from `results/kirc_k1/retrieval_folds.csv`.
- **Takeaway:** The 0.03 bar was low. The stronger evidence is that kidney frozen lifts sit close to bladder frozen (3.65 / 3.61) and above bladder diagnostic (3.12 / 3.02).
- **Code:** `pipeline_phoenix/run_kirc_k1.py`, `pipeline_phoenix/kirc_k1.sbatch`, `pipeline_phoenix/kirc_download.py`, `pipeline_phoenix/kirc_download.sbatch`, `pipeline_phoenix/kirc_encode.sbatch`, `pipeline_phoenix/kirc_loaders.py`. **Plan:** `docs/plans/kirc_frozen_test_plan.md`. **Results:** `results/kirc_k1/K1_retrieval.csv`, `results/kirc_k1/retrieval_folds.csv`.

#### KIRC K2 — second cancer, survival
- **Status:** Fail (pre-set rule not met)
- **Question:** Does the frozen-slide aligned vector add prognostic signal in TCGA-KIRC?
- **Pass rule:** As run 1 R2: the aligned vector beats random and beats omics only, each by ≥ 0.02 C-index in ≥ 80% of folds. The plan flagged the test as likely underpowered.
- **What was done:** Same Cox benchmark on 489 patients with 156 deaths.
- **Result:**
  - Clinical 0.754; all modalities with frozen slide 0.759; omics only 0.759; random 0.752.
  - Aligned minus random: +0.007 (52% of folds). Aligned minus omics only: +0.000 (48%).

  `results/kirc_k1/K2_survival.csv`, `results/kirc_k1/survival_folds.csv`
- **Takeaway:** Same pattern as bladder. Alignment replicates for retrieval, not for survival.
- **Code:** `pipeline_phoenix/run_kirc_k1.py`. **Plan:** `docs/plans/kirc_frozen_test_plan.md`. **Results:** `results/kirc_k1/K2_survival.csv`, `results/kirc_k1/survival_folds.csv`.

#### Run 11A — text-anchored alignment
- **Status:** Fail (pre-set rule not met)
- **Question:** Does anchoring every modality to a text embedding of the patient's clinical sentence beat direct gene↔slide alignment?
- **Pass rule:** Run 9's rule. Only the BGE text-anchored arm could replace the reference.
- **What was done:**
  - Each modality was trained only against a frozen BGE embedding of a base clinical sentence: age, sex, race, subtype, stage, grade, TNM, sample type, mutation burden, smoking.
  - Controls: shuffled sentences; the same fields as numbers; and a text ceiling, where test patients' text is used on both sides.
  - Same folds as run 9. Stage-matched pools were also reported.
- **Result:**
  - Gene↔frozen slide, pool 20 / 76: text-anchored 2.79 / 5.85 vs direct 3.66 / 10.98 (random); 2.70 / 5.64 vs 3.57 / 10.52 (held-out hospitals).
  - Controls on gene↔frozen, pool 20, random: shuffled sentences 2.50, clinical fields as numbers 2.44.
  - Stage-matched pools, direct: 3.61 (random) / 3.47 (held-out).

  `results/run11/A_table.csv`
  - Text-anchored minus reference on gene↔frozen: −0.215 and −0.218 top-5 at pool 20, positive in 0% of folds. Also negative on diagnostic slides (−0.18 to −0.20), miRNA (−0.15 to −0.17) and methylation (−0.02). `results/run11/A_verdicts.csv`
- **Takeaway:** The clinical text carries some signal, but anchoring through it loses most of the slide link.
- **Code:** `pipeline_phoenix/run11_text_fusion.py`, `pipeline_phoenix/run11.sbatch`. **Plan:** `docs/plans/run11_text_fusion_plan.md`. **Results:** `results/run11/A_table.csv`, `results/run11/A_verdicts.csv`, `results/run11/A_slide_frozen_folds.csv`, `results/run11/A_slide_DX_folds.csv`, `results/run11/A_meth_folds.csv`, `results/run11/A_mirna_folds.csv`.

#### Run 11B — fusion for survival with in-fold alignment
- **Status:** Pass (pre-set rule met)
- **Question:** Which fusion of gene and frozen slide is best for survival when every embedding step is fitted inside the training fold?
- **Pass rule:**
  - A row "adds signal" if it beats both clinical only and random by ≥ 0.02 C-index in ≥ 80% of folds.
  - A row replaces the aligned mean if it beats it by that rule.
  - Simplicity rule: if concatenation or late fusion is within 0.01 of the aligned mean, the simpler method is preferred.
- **What was done:** 377 patients, 169 deaths. Rows: clinical, gene, frozen slide, aligned mean (fitted in-fold), concatenation, late fusion, random, and aligned mean fitted on all patients.
- **Result:**
  - C-index: clinical 0.657, gene 0.673, frozen slide 0.651, aligned mean (in-fold) 0.682, concatenation 0.686, late fusion 0.666, random 0.649, aligned fitted on all patients 0.679.
  - Aligned mean: +0.025 vs clinical (80% of folds) and +0.033 vs random (84%). Adds signal.
  - Concatenation: +0.030 vs clinical (84%) and +0.038 vs random (84%). Adds signal.
  - Concatenation minus aligned: +0.005 (56%).

  `results/run11/B_verdicts.csv`
- **Takeaway:** By the simplicity rule, concatenation is preferred for survival. Fitting the alignment on all patients did not inflate earlier results.
- **Code:** `pipeline_phoenix/run11_text_fusion.py`, `pipeline_phoenix/run11.sbatch`. **Plan:** `docs/plans/run11_text_fusion_plan.md`. **Results:** `results/run11/B_verdicts.csv`, `results/run11/B_folds.csv`.

#### Run 12 — a dataset with no omics
- **Status:** Fail (pre-set rule not met)
- **Question:** If a whole dataset has slides but no omics, what can the slide be anchored to, and are slide-only neighbours usable?
- **Pass rule:** Usable as in run 10: retained ≥ 0.70, lower bound > 0.60, same-hospital ratio ≤ 1.5, held-out hospitals, six features. No arm should be worse than the raw slide (Holm).
- **What was done:** Same queries and score as run 10, with a candidate pool that also has no omics. Arms:
  - raw slide (R)
  - borrowed slide head from the omics-trained space (BORROW)
  - a slide + clean clinical-text space with subtype and mutation burden removed (ST)
  - shuffled controls
  - clean text alone (T)
- **Result:** Retained signal, held-out hospitals:
  - raw slide 0.57 (0.47–0.66)
  - borrowed head 0.55 (0.46–0.64)
  - slide + text space 0.54 (0.45–0.63)
  - shuffled controls 0.47
  - clean text alone 0.30

  None is usable. `results/run12/no_omics_results.csv`, `results/run12/comparisons.csv`
- **Takeaway:** Without omics in the pool, slides do not support usable neighbours. Compare 0.73 for slide-only patients when the pool has omics (run 10).
- **Code:** `pipeline_phoenix/run12_no_omics.py`, `pipeline_phoenix/run12.sbatch`. **Plan:** `docs/plans/run12_no_omics_plan.md`. **Results:** `results/run12/no_omics_results.csv`, `results/run12/comparisons.csv`.

#### Run 13 (A, B) — patient-level confidence intervals
- **Status:** Descriptive (no pass rule)
- **Question:** How certain are the key retrieval results when intervals come from a patient bootstrap rather than fold counts, and does PTRC's two-slide average inflate its lift?
- **Pass rule:** none (descriptive).
- **What was done:** Per-patient top-5 in shared pools at pool 20. The bootstrap is over patients, or over hospital clusters for held-out hospitals. Cohorts: TCGA-BLCA frozen vs diagnostic (380 patients, 33 hospitals), TCGA-KIRC frozen (493 patients, 18 hospitals), PTRC two-slide mean vs one random slide (158 patients, 3 sites).
- **Result:**
  - **BLCA** frozen minus diagnostic top-5: +0.124 (0.089–0.157) random; +0.163 (0.125–0.201) held-out. Lift: frozen 3.64 (3.55–3.72), diagnostic 3.14 (3.03–3.27), shuffled 1.00 (random). `results/run13/blca_summary.csv`
  - **KIRC** frozen: 3.52 (3.43–3.60) random; 3.34 (3.21–3.55) held-out. `results/run13/kirc_summary.csv`
  - **PTRC**, not centered: two-slide mean 3.69 (3.59–3.77) vs one random slide 3.55 (3.43–3.67), difference +0.034 top-5 (0.014–0.054). Sites held out: 3.09 vs 2.90. `results/run13/ptrc_none_summary.csv`
- **Takeaway:** The frozen gain has tight intervals well above 0. PTRC's two-slide averaging adds only a little (about 0.14 lift).
- **Code:** `pipeline_phoenix/run13_patient_ci.py`, `pipeline_phoenix/run13.sbatch`. **Plan:** `docs/plans/run13_robustness_plan.md`. **Results:** `results/run13/blca_summary.csv`, `results/run13/kirc_summary.csv`, `results/run13/ptrc_none_summary.csv`, `results/run13/ptrc_site_summary.csv`.

#### Run 13C — does tumour purity explain the frozen gain?
- **Status:** Negative result
- **Question:** Is the frozen-over-diagnostic gain explained by tumour purity?
- **Pass rule:** "Purity explains the gain" if, after adjustment, the gain falls by ≥ 50% and its interval includes 0.
- **What was done:** ABSOLUTE purity estimates (PanCanAtlas) for 370 of 380 patients. Purity was regressed out of all inputs inside training folds. The per-patient gain was also correlated with purity.
- **Result:**
  - Random: unadjusted +0.135 (0.099–0.169), adjusted +0.139 (0.103–0.173).
  - Held-out hospitals: +0.166 → +0.175.
  - Gain vs purity, Spearman: −0.05 (p 0.32) and −0.02 (p 0.68).
  - The rule is not met (the gain did not fall).

  `results/run13/blca_purity_summary.csv`
- **Takeaway:** The frozen gain is not explained by purity.
- **Code:** `pipeline_phoenix/run13_patient_ci.py`. **Plan:** `docs/plans/run13_robustness_plan.md`. **Results:** `results/run13/blca_purity_summary.csv`.

#### Run 14 — stability of the fused patient vector
- **Status:** Pass (pre-set rule met)
- **Question:** Is the frozen-space patient vector stable when a modality is dropped or noisy at test time, and across training seeds and subsamples?
- **Pass rule:**
  - S1: the worst single-modality drop keeps ≥ 50% of the C-index gain over clinical. A stricter "loses ≤ 25%" version is reported.
  - S3: SD over training runs is below half the fold-to-fold SD, for both C-index and lift.
- **What was done:** Run 1 frozen space; patient vector = mean of the modalities present; Cox on 10 components.
  - S1: drop or swap one modality at test.
  - S2: add Gaussian noise at 0.25–2 × training SD.
  - S3: 5 training seeds and 10 subsamples of 80% of training patients.
  - S4: how far the vector moves when a modality is dropped.
- **Result:**
  - **S1**, held-out hospitals: full 0.677, clinical 0.658. Worst drop is the slide: 0.670, keeping 0.66 of the gain (rule ≥ 0.50 met, strict rule not met). Swapping the slide gives 0.670; random embedding 0.647. `results/run14/S1_drop_one.csv`
  - **S2**, gene noise, held-out: gene↔slide lift 3.63 → 3.45 (0.5 SD), 2.92 (1 SD), 2.25 (2 SD), swapped 1.05. C-index stays at 0.673–0.677. `results/run14/S2_noise.csv`
  - **S3**: training seeds SD C 0.002 and lift 0.03, vs fold SD 0.048 and 0.097, so stable. 80% subsamples SD C 0.011 and lift 0.080, so lift is not stable by the rule. `results/run14/S3_spread.csv`
  - **S4**: dropping a modality moves the vector 0.05–0.09 of the nearest-neighbour distance, vs 0.18–0.20 for a swap. The closest-own-vector rate is 1.0 everywhere, so that measure is uninformative. `results/run14/S4_movement.csv`
- **Takeaway:** The S1 rule passes, but only at the 50% bar, and lift is not stable under 80% subsamples. The Cox model hardly depends on any single modality, which also limits what fusion adds.
- **Code:** `pipeline_phoenix/run14_stability.py`, `pipeline_phoenix/run14.sbatch`, `pipeline_phoenix/run14_ice.sh`. **Plan:** `docs/plans/run14_stability_plan.md`. **Results:** `results/run14/S1_drop_one.csv`, `results/run14/S2_noise.csv`, `results/run14/S3_spread.csv`, `results/run14/S4_movement.csv`, `results/run14/S4_movement_by_count.csv`.

#### Run 15 — TCGA-KIRC frozen vs diagnostic (KD1)
- **Status:** Pass (pre-set rule met)
- **Question:** Does the frozen-over-diagnostic gain seen in bladder also appear in kidney?
- **Pass rule:** Frozen minus diagnostic top-5 gain ≥ 0.03 at pool 20, positive in ≥ 80% of folds, for both split types, with KEEP.
- **What was done:** Diagnostic slides were downloaded for a pre-drawn 250 patients. 249 were analysed (one slide had no tissue), from 16 hospitals. KEEP and UNI, direct and CCA, and a tile-count-matched sensitivity analysis.
- **Result:**
  - Gene↔slide lift at pool 20, KEEP: frozen 3.22 vs diagnostic 2.81 (random); 3.12 vs 2.45 (held-out hospitals). `results/run15/kd1_summary.csv`
  - Gain: +0.104 (0.056–0.154) and +0.169 (0.117–0.225). `results/run15/kd1_summary.csv`
  - Fold verdict: positive in 100% of folds for KEEP, UNI and CCA in both split types (CCA random 96%). `results/run15/KD1_verdict.csv`
  - Diagnostic slides have about 4–5 times more tiles (median 14,127 vs 2,968, from per-slide counts not published). With tile counts matched, the gain is +0.116 and +0.166, 100% of folds (recomputed from `results/run15/tile_matched_folds.csv`).
- **Takeaway:** The frozen advantage replicates in a second cancer and is not a tile-count effect.
- **Code:** `pipeline_phoenix/run15_kirc_dx.py`, `pipeline_phoenix/run15.sbatch`, `pipeline_phoenix/kirc_dx_download.sbatch`, `pipeline_phoenix/kirc_dx_gpu.sbatch`, `pipeline_phoenix/kirc_dx_gpu.sh`. **Plan:** `docs/plans/kirc_dx_test_plan.md`. **Results:** `results/run15/kd1_summary.csv`, `results/run15/KD1_verdict.csv`, `results/run15/folds.csv`, `results/run15/tile_matched_folds.csv`.

#### Run 16 — GTEx lung, non-cancer same-sample pairs (G1)
- **Status:** Pass (pre-set rule met)
- **Question:** Do RNA and slide aliquots of the same tissue sample align outside TCGA, in normal lung?
- **Pass rule:** Gene↔slide top-5 at pool 20 beats shuffled pairs by ≥ 0.03, positive in ≥ 80% of folds, with random splits and with whole collection centres held out (centres B1 and C1).
- **What was done:** 248 GTEx lung donors. The slide and RNA come from aliquots of the same tissue sample. KEEP and UNI were used. A sensitivity analysis regressed out autolysis and ischemic time.
- **Result:**
  - KEEP lift: 3.52 (3.41–3.61) random; 2.70 (2.52–2.87) centres held out; shuffled 1.01 / 1.00. `results/run16/g1_summary.csv`
  - Gain over shuffled, positive in 100% of folds in both split types: UNI 3.48 / 2.81; KEEP adjusted for autolysis and ischemic time 3.43 / 2.73. Fold means recomputed from `results/run16/G1_keep_folds.csv`, `results/run16/G1_uni_folds.csv` and `results/run16/G1_keep_adjusted_folds.csv`.
- **Takeaway:** Same-sample pairs align in non-cancer tissue from a different consortium. Holding out a whole centre costs more than in TCGA. There is no "different block" arm here.
- **Code:** `pipeline_phoenix/run16_gtex.py`, `pipeline_phoenix/run16.sbatch`, `pipeline_phoenix/gtex_download.sbatch`, `pipeline_phoenix/gtex_gpu.sbatch`, `pipeline_phoenix/gtex_gpu.sh`. **Plan:** `docs/plans/gtex_lung_plan.md`. **Results:** `results/run16/g1_summary.csv`, `results/run16/G1_keep_folds.csv`, `results/run16/G1_uni_folds.csv`, `results/run16/G1_keep_adjusted_folds.csv`.

#### Run 17 — one shared space across four cohorts
- **Status:** Fail (pre-set rule not met)
- **Question:** Can bladder, kidney, lung and cervical patients share one space where cross-cohort neighbours mean something, and does per-cohort standardization help?
- **Pass rule:** Primary contrast H1 (per-cohort gene z-score + slide centering) minus H0 (none), on slide-query tumour-state agreement AUC. "Helps" if the patient-bootstrap interval excludes 0 and the gain exceeds twice the seed SD of H0.
- **What was done:**
  - Cohorts: TCGA-BLCA, TCGA-KIRC, CPTAC-LUAD, HTMCP-CC (404 / 493 / 228 / 123 patients per `docs/project_record/02_findings.md`).
  - All RNA was GDC STAR log2 TPM; TCGA-BLCA was re-pulled for this.
  - Marker genes for immune/stromal, proliferation and EMT states were held out of the input.
  - Conditions: H0 none, H1 per-cohort, H2 quantile-normalized RNA, H1h hospital-level standardization.
  - Leave-one-cohort-out retrieval and preservation metrics were also reported.
- **Result:**
  - Primary H1 minus H0: +0.018 (−0.005 to +0.038), not met. `results/run17/primary.csv`
  - Slide→other-cohort neighbours share tumour state, H0 AUC: immune/stromal 0.79, EMT 0.74, proliferation 0.54. The shuffled-pair space gives 0.69 / 0.69 / 0.54. Recomputed from `results/run17/agreement.csv`.
  - Leave-one-cohort-out lift, H0 / H1 / H1h / within-cohort (pool 20):
    - bladder 2.76 / 2.89 / 2.97 / 3.71
    - lung 2.15 / 2.63 / 2.98 / 3.21
    - cervical 2.45 / 2.89 / 3.05 / 2.95
    - kidney 1.59 / 1.98 / 1.76 / 3.52

    Recomputed from `results/run17/loco_retrieval.csv`.
  - Preservation, H0 → H1: cohort readable from the mean vector 1.00 → 0.41 (slide alone 0.32); own-cohort neighbours 0.99 → 0.92 (chance 0.30); distance-vs-biology Spearman 0.16 → 0.24; label transfer from other cohorts 0.83 → 0.84. `results/run17/preservation.csv`
- **Takeaway:** Cross-cohort neighbours carry some tumour-state meaning. Standardization helps transfer descriptively, with hospital-level standardization best for leave-one-cohort-out retrieval, which run 19 then used. The primary rule was not met.
- **Code:** `pipeline_phoenix/run17_crosscohort.py`, `pipeline_phoenix/crosscohort_data.py`, `pipeline_phoenix/run17.sbatch`. **Plan:** `docs/plans/run17_crosscohort_plan.md`. **Results:** `results/run17/primary.csv`, `results/run17/agreement.csv`, `results/run17/loco_retrieval.csv`, `results/run17/preservation.csv`, `results/run17/mixing.csv`, `results/run17/blca_slide_type_shift.csv`.

#### Run 17 H3 — Harmony batch correction across cohorts
- **Status:** Fail (pre-set rule not met)
- **Question:** Does Harmony on the per-modality principal components improve cross-cohort agreement without losing biology?
- **Pass rule:** H3 minus H1p (same PCs without Harmony), slide-query agreement AUC. "Helps" requires all of:
  - the bootstrap interval excludes 0;
  - the gain exceeds twice the seed SD of the difference;
  - the same sign in ≥ 3 of 4 held-out cohorts.

  Guardrails (all must hold): label transfer, immune silhouette and distance-biology Spearman each not lower by > 0.02; leave-one-cohort-out lift not lower by > 0.2.
- **What was done:** Harmony with batch = cohort on 64 PCs per modality. PCA was fitted on the training cohorts. Settings fixed in advance: theta 2, sigma 0.1, 20 iterations.
- **Result:**
  - Primary: +0.015 (−0.001 to +0.030); seed SD of the difference 0.010; same sign in 3 of 4 cohorts (kidney +0.053, cervical +0.025, bladder +0.006, lung −0.035). `results/run17h3/primary_h3.csv`
  - Guardrails: label transfer 0.837 → 0.814 (fail); distance-biology Spearman 0.235 → 0.214 (fail); leave-one-cohort-out lift 2.60 → 2.26 (fail); immune silhouette 0.107 → 0.099 (ok). Own-cohort neighbours 0.92 → 0.68. `results/run17h3/primary_h3.csv`, `results/run17h3/preservation_h3.csv`, `results/run17h3/loco_retrieval_h3.csv`
- **Takeaway:** Harmony mixes cohorts but costs retrieval and biology. It was not adopted.
- **Code:** `pipeline_phoenix/run17h3_harmony.py`, `pipeline_phoenix/run17h3.sbatch`. **Plan:** `docs/plans/run17_crosscohort_plan.md` (H3 section). **Results:** `results/run17h3/primary_h3.csv`, `results/run17h3/agreement_h3.csv`, `results/run17h3/preservation_h3.csv`, `results/run17h3/loco_retrieval_h3.csv`.

#### Run 18 — confidence score: adjacent vs other-block slide per patient
- **Status:** Pass (pre-set rule met)
- **Question:** For a single patient, does a pair score rate the RNA–frozen-slide pair above the RNA–diagnostic-slide pair?
- **Pass rule:** AUC (share of patients whose frozen pair scores higher) ≥ 0.62, with patient-bootstrap lower bound > 0.55.
- **What was done:** Each pair's similarity was z-scored against other patients' slides of the same slide type in the same fold, which removes the frozen/diagnostic shift. Run on TCGA-BLCA (380 patients), then repeated on TCGA-KIRC (249).
- **Result:**
  - **BLCA**, KEEP: 0.654 (0.617–0.691) random; 0.680 (0.641–0.723) held-out hospitals. UNI: 0.655 and 0.676. All pass. `results/run18/run18_summary.csv`
  - **KIRC**, KEEP: 0.598 (0.549–0.644) random, which fails; 0.633 (0.577–0.687) held-out, which passes. UNI: 0.610 and 0.618, both fail. `results/run18/run18_kirc_summary.csv`
- **Takeaway:** When a patient has two slide types, the score can tell the adjacent slide in bladder. Kidney is weaker. This complements the documented tier, since the HEST same-half score of run 8 failed.
- **Code:** `pipeline_phoenix/run18_pair_score_frozen.py`, `pipeline_phoenix/run18.sbatch`. **Plan:** `docs/plans/run17_crosscohort_plan.md` (Run 18 section). **Results:** `results/run18/run18_summary.csv`, `results/run18/run18_kirc_summary.csv`.

#### Run 19 — missing modalities across cohorts
- **Status:** Pass (pre-set rule met)
- **Question:** In a four-cohort gene-hub space (slide, miRNA), are patients with fewer modalities still usable, and should graph-entry thresholds depend on modality count?
- **Pass rule:**
  - Usable: retained ≥ 0.70, lower bound > 0.60, per cohort.
  - Per-count thresholds are adopted only if they cut the slide-only false-neighbour rate by ≥ 0.05, keep ≥ 50% of slide-only edges, and change full patients by ≤ 0.01.
- **What was done:**
  - Simulated drops within complete patients, with hospital standardization per cohort.
  - Vectors were re-normalized to unit length.
  - Score: tumour-state agreement of 10 nearest neighbours, relative to the full vector.
  - Also checked: real missing miRNA, distance calibration by modality count, and global vs per-count edge thresholds (false neighbour = opposite interferon state).
- **Result:**
  - Retained signal, neighbours from all cohorts (bladder / kidney / lung / cervical / pooled):
    - slide only: 0.87 / 0.80 / 0.81 / 0.57 / 0.81
    - miRNA only: 0.91 / 0.94 / 0.91 / 0.94 / 0.91
    - slide + miRNA: 0.95 / 0.94 / 0.93 / 0.83 / 0.94
    - usable everywhere except slide only in cervical

    `results/run19/retained.csv`
  - With other-cohort neighbours only, slide only pooled 0.62 (not usable). `results/run19/retained.csv`
  - Real missing miRNA (25 patients): AUC 0.948 vs 0.915 simulated. `results/run19/real_vs_simulated.csv`
  - Nearest-neighbour cosine after re-normalization: 0.53 / 0.57 / 0.60 for 1 / 2 / 3 modalities. `results/run19/calibration.csv`
  - Per-count thresholds were not adopted: the slide-only false-neighbour drop was 0.034, edge retention 0.33, and 15% of slide-only patients had no edge. One global threshold is used. `results/run19/threshold_decision.csv`, `results/run19/thresholds.csv`
- **Takeaway:** Averaging the modalities present works across cohorts, except slide-only patients in the small cervical cohort.
- **Code:** `pipeline_phoenix/run19_missing_crosscohort.py`, `pipeline_phoenix/run19.sbatch`. **Plan:** `docs/plans/run19_missing_crosscohort_plan.md`. **Results:** `results/run19/retained.csv`, `results/run19/real_vs_simulated.csv`, `results/run19/calibration.csv`, `results/run19/thresholds.csv`, `results/run19/threshold_decision.csv`.

---

## Part C: Runs 20 to 28 (November 27 to December 3, 2026): from a patient graph to SAGE's knowledge graph

### Overview

This period turned the TCGA-BLCA shared embedding space into a patient-to-patient graph (run 20) and then linked those patients to SAGE, the lab's hypothesis-generation system, in three steps: turn each patient's measured features into named "entities" such as genes and clinical findings (run 21); map those entities to node IDs in SAGE's bladder literature knowledge graph (run 22); and check that SAGE's own lookup function lands on those nodes (run 23). The graph passed its build rules, but it is no better than a graph built on raw features or on RNA alone. Its neighbourhoods also change when the cohort changes, so single edges should be read as suggestions. The entity link failed one of its pre-set rules because of a bias in the scoring reference. The knowledge-graph mapping failed its first audit, and a rule-level revision (v1.1) passed. Looking entities up in SAGE by free-text name failed its bar, so free text is not a safe hand-off. A wider evaluation (run 27) found that graph edges carry real but modest shared biology in 3 of 4 cancers. Neighbourhood summaries are precise but sparse and unstable. The idea that neighbours share molecular state more than clinical state was not supported, and a slide alone gives almost no usable molecular signal. Side checks confirmed that frozen slides align with RNA better than diagnostic slides in a third cancer, head and neck (run 25). Bladder transfer to the external CHIMERA cohort improved once the slide pipeline was matched (run 26). Zero-shot KEEP text-concept scores were not usable as slide features (run 28).

### Terms used below
- *Node*: a patient in the patient graph, or a concept in SAGE's literature graph.
- *Edge*: a link between two nodes.
- *Node ID*: SAGE's free-text node key, written `name||Type` (for example `FGFR3||Gene`).
- *Resolver*: SAGE's function that turns a keyword into a graph node by text-embedding similarity.
- *Held-out hospitals*: validation where whole tissue-source sites are left out of training.
- *Shuffled-pair control*: the same space trained on randomly re-paired modalities.
- *AUC*: area under the ROC curve; 0.5 is chance.
- *Lift*: an observed rate divided by its chance rate; 1.0 is chance.
- *Wilson lower bound*: the lower end of a 95% confidence interval for a proportion.
- *Top-5 at pool 20*: the share of queries whose true match ranks in the top 5 among 20 candidates; chance is 0.25.
- *KEEP* and *UNI*: pathology foundation models used to encode slides.

All rules were fixed before each run. Per-patient outputs are not published; summary files, READMEs and figures are.

---

#### 20 — Build the TCGA-BLCA patient graph
- **Status:** Pass (pre-set rule met)
- **Question:** Can a patient-to-patient graph built on the shared embedding space be released for SAGE, with neighbours that share biology and are not driven by hospital?
- **Pass rule:**
  - R1: mean feature AUC on held-out hospitals beats the shuffled-pair space (interval above 0), with at least 8 of 35 features recovered (AUC ≥ 0.58 on held-out hospitals) and that count above the random-vector 95th percentile.
  - R2: same-hospital neighbour ratio ≤ 1.5.
  - R3: neighbour overlap between two training seeds ≥ 0.5.
  - R4: lower bound of (aligned minus raw-feature graph) > −0.02.
- **What was done:** Each of 411 patients got a 64-dimensional vector: the mean over the modalities they have (gene expression as hub; frozen slide, methylation, miRNA and protein as spokes), averaged over 5 training seeds. Pairs with cosine ≥ 0.409 became edges (average degree 10), plus a forced nearest neighbour for any isolated patient. Validation rebuilt the same edge rule inside held-out pools.
- **Result:**
  - 411 patients, 2,057 edges, 2 of them forced (`results/run20/pg_blca_v1_20261127/pg_blca_v1_20261127_manifest.json`).
  - R1: mean AUC 0.610 vs shuffled 0.579, difference +0.030 (0.012 to 0.049). 16 of 35 features recovered (shuffled 10; random-vector 95th percentile 1) (`results/run20/rules.csv`).
  - R2: 1.05 (`results/run20/rules.csv`).
  - R3: 0.89 (`results/run20/rules.csv`).
  - R4: aligned minus raw +0.001 (−0.009 to +0.016); the raw-feature graph also recovers 16 features (`results/run20/rules.csv`).
  - Rebuilding on a random 80% of patients keeps 28% of the edges among them (Jaccard 0.28) (`results/run20/pg_blca_v1_20261127/pg_blca_v1_20261127_manifest.json`).
  - FGFR3 mutation and papillary histology clear the AUC bar (held-out hospitals 0.79 and 0.69), but the shuffled-pair space nearly matches them (0.76 and 0.65) (`results/run20/feature_aucs.csv`). Run 27 confirms they are not captured beyond that control.
- **Takeaway:** The graph passes and is the release used by runs 21, 22 and 27, but its neighbours carry no more biology than a raw-feature graph. Its case is that one space holds every modality, so patients with missing modalities can still be placed. Treat single edges as suggestions and neighbourhoods as the unit, because edges change with the cohort sample.
- **Code:** `pipeline_phoenix/run20_patient_graph.py`, `pipeline_phoenix/run20.sbatch`. **Plan:** `docs/plans/run20_patient_graph_plan.md`. **Results:** `results/run20/pg_blca_v1_20261127/README.md`, `results/run20/rules.csv`, `results/run20/validation_summary.csv`, `results/run20/feature_aucs.csv`, `results/run20/validation_degree_by_modality_count.csv`, `results/run20/pg_blca_v1_20261127/pg_blca_v1_20261127_manifest.json`. Per-patient outputs (nodes, edges, features, outcomes, embeddings, GraphML) are not published.

#### 21 — Link patients to named entities (entity link)
- **Status:** Fail (pre-set rule not met)
- **Question:** If a patient's graph neighbours are enriched for a feature (for example an RB1 mutation), does the patient tend to carry it too, beyond chance and beyond the shuffled-pair space?
- **Pass rule:**
  - L1: macro normalized lift on non-input entities (held-out hospitals) > 0 with lower bound > 0, and the random-neighbour control's pooled lift interval includes 0.
  - L2: aligned minus shuffled-pair pooled lift, lower bound > 0.
  - Normalized lift = (precision − prevalence) / (1 − prevalence).
- **What was done:** Each patient got edges to entities: mutations, deep deletions, amplifications, clinical findings, and within-cohort expression, methylation, protein and miRNA extremes. Each patient also got neighbourhood-enrichment calls (one-sided hypergeometric test, q < 0.10, at least 3 carriers). Scoring used only the 34 entities that are not inputs to the space.
- **Result:**
  - 16,000 patient-to-entity edges and 313 entities (`results/run21/el_blca_v1_20261127/el_blca_v1_20261127_manifest.json`).
  - L1 main clause: macro lift 0.30 (0.16 to 0.38) (`results/run21/rules.json`).
  - L1 sanity clause failed: the random-neighbour control was −0.10 (−0.19 to −0.03) (`results/run21/rules.json`).
  - L2: aligned minus shuffled +0.14 (0.02 to 0.26), passes (`results/run21/rules.json`).
  - Aligned minus raw-feature graph: +0.03 (−0.06 to +0.11), a tie (`results/run21/rules.json`).
  - Coverage: 15% of held-out patients get at least one call at q < 0.10, with precision 0.57; 22% at q < 0.20, with precision 0.52 (`results/run21/rules.json`).
  - Correct calls above prevalence per 100 held-out patients: aligned 7.5, raw 5.5, shuffled 1.6, random −0.3 (`results/run21/validation_summary.csv`).
- **Takeaway:** The enrichment signal is real and beats the shuffled-pair space, but the run fails as pre-registered because the random control is biased below 0 (explained in the next entry). Most patients get no call, and no call does not mean the feature is absent.
- **Code:** `pipeline_phoenix/run21_entity_link.py`, `pipeline_phoenix/run21.sbatch`. **Plan:** `docs/plans/run21_entity_link_plan.md`. **Results:** `results/run21/el_blca_v1_20261127/README.md`, `results/run21/rules.json`, `results/run21/validation_summary.csv`, `results/run21/power_table.csv`, `results/run21/per_entity_site.csv`, `results/run21/el_blca_v1_20261127/el_blca_v1_20261127_entities.csv`, `results/run21/el_blca_v1_20261127/el_blca_v1_20261127_manifest.json`. Per-patient outputs (patient-entity edges, neighbourhood enrichment) are not published.

#### 21-TR — Entity link rescored with a training-patient reference
- **Status:** Descriptive (no pass rule)
- **Question:** Was run 21's negative random control caused by its scoring reference, which leaves the patient out of a small pool (a leave-one-out bias)?
- **Pass rule:** none (descriptive). Exploratory, added after the full run; it does not change run 21's failed verdict.
- **What was done:** The same scoring as run 21, with the reference prevalence taken from the fold's training patients (outside the pool) and a binomial test, so the patient's own value never enters the reference.
- **Result:**
  - Random-neighbour control +0.03 (−0.04 to +0.10), now around 0 (`results/run21_training_reference/rules.json`).
  - Aligned macro lift 0.26 (0.14 to 0.35) (`results/run21_training_reference/rules.json`).
  - Aligned minus shuffled +0.12 (0.01 to 0.24) (`results/run21_training_reference/rules.json`).
  - Aligned minus raw +0.06 (−0.04 to +0.16) (`results/run21_training_reference/rules.json`).
- **Takeaway:** The leave-one-out reference explains the failed control. With a clean reference the link beats chance and the shuffled space, and it still ties the raw-feature graph.
- **Code:** `pipeline_phoenix/run21_entity_link.py` (run with `R21_REFERENCE=training`). **Plan:** `docs/plans/run21_entity_link_plan.md` (exploratory-check note at the end). **Results:** `results/run21_training_reference/rules.json`, `results/run21_training_reference/validation_summary.csv`, `results/run21_training_reference/power_table.csv`, `results/run21_training_reference/per_entity_site.csv`.

#### 22-v1 — Map entities to SAGE knowledge-graph node IDs (first version)
- **Status:** Fail (pre-set rule not met)
- **Question:** Can the 313 run 21 entities be mapped to the right nodes of SAGE's bladder literature graph (41,053 nodes, free-text `name||Type` IDs, no gene identifiers)?
- **Pass rule:** Wilson 95% lower bound of precision ≥ 0.90 on the exact, relation and curated primary mappings, with "partial" counted as wrong.
- **What was done:** Names were normalized and matched against the graph's molecular node types using an alias table written in advance. Each entity got one primary node (the highest-degree exact match), with partial tiers for phospho-to-total, family and generic matches. A blinded rating against a rubric fixed in advance audited the result.
- **Result:**
  - 183 of 313 entities got a primary node (`results/run22/kg_map_blca_v1_20261128/kg_map_blca_v1_20261128_coverage.csv`).
  - Ruled precision 78/82 = 0.951 (0.881 to 0.981); the lower bound is below 0.90 (`results/run22/audit/audit_summary.json`).
  - The 4 non-right items were 1 wrong (a PDK1 antibody, a source-label error) and 3 tier mismatches (`results/run22/kg_map_blca_v1_20261128/README.md`).
  - With partial counted as right: 0.988 (0.934 to 0.998) (`results/run22/audit/audit_summary.json`).
- **Takeaway:** v1 failed and is frozen unchanged. Its audit found the failure types that v1.1 fixes by rule.
- **Code:** `pipeline_phoenix/run22_kg_mapping.py`, `pipeline_phoenix/run22_score_audit.py`. **Plan:** `docs/plans/run22_kg_mapping_plan.md`. **Results:** `results/run22/kg_map_blca_v1_20261128/README.md`, `results/run22/kg_map_blca_v1_20261128/kg_map_blca_v1_20261128_coverage.csv`, `results/run22/kg_map_blca_v1_20261128/kg_map_blca_v1_20261128_manifest.json`, `results/run22/audit/audit_summary.json`, `results/run22/audit/precision_by_stratum.csv`.

#### 22-v1.1 — Knowledge-graph mapping, revised rules and re-audit
- **Status:** Kept (used downstream)
- **Question:** Do rule-level fixes for the v1 failure types give a mapping that passes a fresh audit?
- **Pass rule:**
  - Census of the 64 strict primaries not rated in v1: at most 1 non-right (Wilson lower bound 0.917), using the same blinded rubric.
  - Synonyms found during the audit are excluded from every precision figure.
- **What was done:** Changes were made at the rule level, not item by item:
  - source-label fixes;
  - cleaved and curated mappings moved to partial tiers;
  - new matching rules for parenthetical names, `<name> protein/gene`, phospho-node forms, and miRNA `-N` forms;
  - a relation node allowed as primary when no exact node exists.
  Two bugs found by the re-audit were fixed by removal only.
- **Result:**
  - Re-audit: 63/64 = 0.984 (0.917 to 0.997), passes. The one wrong item came from a miRNA-rule bug that was then removed (`results/run22/audit_v1.1/audit_summary.json`).
  - All 140 current strict primaries have been rated, and all 140 are right (`results/run22/audit_v1.1/audit_summary.json`).
  - 193/313 entities (62%) have a primary node. By type: genes 40/43, protein antibodies 140/215, miRNA precursors 10/50, clinical concepts 3/5, non-input entities 28/33 (`results/run22/kg_map_blca_v1.1_20261128/kg_map_blca_v1.1_20261128_coverage.csv`).
  - Recall is the weak point. Only 59% of an entity's true nodes are captured (v1 headline set) (`results/run22/audit/audit_summary.json`). Of a fresh sample of unmapped entities, 15% (7 to 29%) do have a true node (`results/run22/audit_v1.1/audit_summary.json`).
- **Takeaway:** v1.1 is the released mapping used by run 23. Read the tier column before using a link, because phospho, cleaved and family links point to related nodes, not the same entity. "No mapping" does not mean the concept is absent from the graph.
- **Code:** `pipeline_phoenix/run22_kg_mapping.py` (with `R22_VERSION=1.1`), `pipeline_phoenix/run22_score_audit.py`. **Plan:** `docs/plans/run22_kg_mapping_plan.md`. **Results:** `results/run22/kg_map_blca_v1.1_20261128/README.md`, `results/run22/kg_map_blca_v1.1_20261128/kg_map_blca_v1.1_20261128_coverage.csv`, `results/run22/kg_map_blca_v1.1_20261128/kg_map_blca_v1.1_20261128_entity_kg_map.csv`, `results/run22/kg_map_blca_v1.1_20261128/kg_map_blca_v1.1_20261128_entities.csv`, `results/run22/kg_map_blca_v1.1_20261128/kg_map_blca_v1.1_20261128_manifest.json`, `results/run22/audit_v1.1/audit_summary.json`, `results/run22/audit_v1.1/precision_by_stratum.csv`.

#### 23a — SAGE resolver round trip: replication and exact node IDs
- **Status:** Pass (pre-set rule met)
- **Question:** Can SAGE's resolver be reproduced exactly, and does it return each mapped node when given that node's exact ID?
- **Pass rule:**
  - Gate: replicated node embeddings match SAGE's (cosine ≥ 0.9999), and CPU and GPU top-1 results agree.
  - R1: all 147 reachable primary node IDs resolve to themselves (147/147).
- **What was done:** SAGE's resolver (BGE-large text embeddings, cosine against every node ID in the giant component of 36,431 nodes) was replicated. Each v1.1 primary node ID was then passed through it.
- **Result:**
  - Gate passed: minimum cosine 0.9999998 on 200 nodes; CPU vs GPU top-1 agreement 200/200 (`results/run23/resolver_rt_blca_v1_20261128/run23_summary.json`).
  - R1: 147/147 (`results/run23/resolver_rt_blca_v1_20261128/run23_summary.json`).
  - 4 primaries lie outside the giant component and can never be returned (`results/run23/resolver_rt_blca_v1_20261128/run23_summary.json`).
  - Self-resolution of all node IDs: 36,244/36,431. All 187 failures are near-duplicate strings (`results/run23/resolver_rt_blca_v1_20261128/run23_summary.json`; breakdown in the README).
- **Takeaway:** The resolver step works when it is given an exact node ID. This tests the resolver only, not the rest of SAGE.
- **Code:** `pipeline_phoenix/run23_resolver_roundtrip.py`, `pipeline_phoenix/run23_score.py`, `pipeline_phoenix/run23_ice.sbatch`. **Plan:** `docs/plans/run23_resolver_roundtrip_plan.md`. **Results:** `results/run23/resolver_rt_blca_v1_20261128/README.md`, `results/run23/resolver_rt_blca_v1_20261128/run23_summary.json`, `results/run23/resolver_rt_blca_v1_20261128/manifest.json`, `results/run23/resolver_rt_blca_v1_20261128/resolver_queries.csv`, `results/run23/resolver_rt_blca_v1_20261128/self_resolution_failures.csv`.

#### 23b — SAGE resolver round trip: free-text entity names
- **Status:** Fail (pre-set rule not met)
- **Question:** If SAGE is given a patient feature as plain text (for example `FGFR3` or `hsa-mir-21`), does its resolver land on the right node?
- **Pass rule:**
  - R2: on the 140 strict primaries, the Wilson lower bound of "lands right" ≥ 0.90.
  - R3: for the 120 unmapped entities, the Wilson upper bound of the rated-wrong share ≤ 0.10.
- **What was done:** Each entity key was resolved as free text. Misses were rated blind with the run 22 rubric.
- **Result:**
  - R2: 113/140 = 0.807 (0.734 to 0.864), fail. Counting partials as right gives 122/140 = 0.871, still below the bar (`results/run23/resolver_rt_blca_v1_20261128/run23_summary.json`; 122/140 from the README).
  - R2 by entity type: genes 0.925, protein antibodies 0.806, miRNA precursors 0.143 (`results/run23/resolver_rt_blca_v1_20261128/run23_summary.json`).
  - R3: 102/120 rated wrong = 0.85 (0.775 to 0.903), fail (`results/run23/resolver_rt_blca_v1_20261128/run23_summary.json`).
  - Misses have a small margin between the top two candidates (median 0.006 vs 0.067 for hits). They land on low-degree nodes and on similarly named but different entities, such as CDKN1A → CDKN2A and ENO2 → ENO3 (`results/run23/resolver_rt_blca_v1_20261128/run23_summary.json`; examples in the README).
  - Reported only: the name alone (`FGFR3`) returns the primary 161/193 times. A relation phrase (`FGFR3 mutation`) lands on the same entity 20/27 times (`results/run23/resolver_rt_blca_v1_20261128/run23_summary.json`).
- **Takeaway:** Free-text lookup goes wrong silently in about one case in five, and almost always for miRNAs. Mapped entities should reach SAGE by their exact node ID, not by name, and unmapped entities should not be handed to SAGE.
- **Code:** `pipeline_phoenix/run23_resolver_roundtrip.py`, `pipeline_phoenix/run23_score.py`, `pipeline_phoenix/run23_ice.sbatch`. **Plan:** `docs/plans/run23_resolver_roundtrip_plan.md`. **Results:** `results/run23/resolver_rt_blca_v1_20261128/README.md`, `results/run23/resolver_rt_blca_v1_20261128/run23_summary.json`, `results/run23/resolver_rt_blca_v1_20261128/resolver_queries.csv`.

#### 25 — Frozen vs diagnostic slides in head and neck cancer (TCGA-HNSC)
- **Status:** Pass (pre-set rule met)
- **Question:** In a third cancer, do frozen slides (cut from the same block as the RNA sample) align with RNA better than diagnostic FFPE slides?
- **Pass rule:** HD1: frozen-minus-diagnostic top-5 gain at pool 20 ≥ 0.03 and positive in ≥ 80% of the 25 folds. It must hold for both random splits and held-out hospitals (KEEP backbone, direct contrastive).
- **What was done:** 250 patients from a fixed queue were downloaded and encoded in batches; 248 were analysed (2 had no tissue). Training used 5 folds × 5 seeds, hospital centering and PCA 64, with tile-count-matched and alternative-method arms.
- **Result:**
  - Random splits: +0.122, positive in 96% of folds (`results/run25/results/HD1_verdict.csv`).
  - Held-out hospitals: +0.110, positive in 100% of folds (`results/run25/results/HD1_verdict.csv`).
  - Tile-count matched, held-out hospitals: +0.110 (`results/run25/results/run25_summary.json`).
  - Held-out hospitals, patient level: frozen hit rate 0.79 (lift 3.16), diagnostic 0.68 (2.72), shuffled 0.24. Difference +0.110 (0.057 to 0.148) (`results/run25/results/hd1_summary.csv`).
  - Subgroups, descriptive: oral cavity (156 patients) +0.139 (0.062 to 0.183). HPV-negative (36 patients) +0.095 (−0.025 to +0.185), underpowered because 199 of 248 patients have no p16 or ISH result (`results/run25/results/run25_summary.json`).
- **Takeaway:** The frozen-slide advantage now holds in 3 of 3 TCGA cancers tested (bladder, kidney, head and neck).
- **Code:** `pipeline_phoenix/run25_hnsc_dx.py`, `pipeline_phoenix/hnsc_download.sbatch`, `pipeline_phoenix/hnsc_gpu.sbatch`. **Plan:** `docs/plans/hnsc_dx_test_plan.md`. **Results:** `results/run25/README.md`, `results/run25/results/HD1_verdict.csv`, `results/run25/results/hd1_summary.csv`, `results/run25/results/run25_summary.json`, `results/run25/results/seed_averaged_fold_gains.csv`, `results/run25/results/tile_matched_folds.csv`, `results/run25/results/folds.csv`. Per-patient outputs (patient queue, per-patient hits, dropped list, slide manifests) are not published.

#### 26-A — TCGA bladder to CHIMERA transfer with a matched slide pipeline
- **Status:** Pass (pre-set rule met)
- **Question:** Does the TCGA-BLCA gene↔slide space carry over to the external CHIMERA bladder cohort (high-risk non-muscle-invasive) once CHIMERA slides are encoded with the same pipeline?
- **Pass rule:**
  - Primary: paired contrast of the new KEEP pipeline minus the old CHIMERA-supplied UNI features, on the same patients and pools, with the interval above 0.
  - Shuffled control: real lift above the 95th percentile of 20 permutations, and the real-minus-shuffled interval above 0.
  - Floor (reported): lift ≥ 2.0 with lower bound > 1.5.
- **What was done:** All settings were fixed from TCGA only and locked before any CHIMERA score was computed. Heads were trained on 382 TCGA patients (diagnostic slides, 2,000 shared genes), and top-5 retrieval was scored on 173 CHIMERA patients in 200 saved pools of 20. This is a replication with a matched pipeline, not a new attempt on CHIMERA's held-out half.
- **Result:**
  - Lift at pool 20: old UNI features 1.68 (1.43 to 1.92); new UNI 2.02 (1.76 to 2.27); new KEEP 2.21 (1.95 to 2.47) (`results/run26/partA/partA_summary.json`).
  - Primary, KEEP minus old: +0.53 lift (+0.25 to +0.83) (`results/run26/partA/partA_summary.json`).
  - Pipeline part (new UNI minus old UNI): +0.34 (+0.09 to +0.59). Encoder part (KEEP minus new UNI): +0.19 (−0.02 to +0.40) (`results/run26/partA/partA_summary.json`).
  - Shuffled 95th percentiles 1.17–1.25; all arms exceed them (`results/run26/partA/partA_summary.json`).
  - Transfer reaches 0.87 of a CHIMERA-only model (ceiling 2.54) (`results/run26/partA/partA_summary.json`).
  - Training on TCGA frozen slides instead gives the same transfer, 2.22 vs 2.21 (difference +0.01, −0.29 to +0.31) (`results/run26/partA_extra/partA_extra_summary.json`).
  - Within TCGA, stage does not change alignment: T1/T2 3.12 vs T3/T4 3.14 (`results/run26/partA_extra/partA_extra_summary.json`). TCGA has almost no T1 tumours, so cohort and stage cannot be separated.
- **Takeaway:** Part of the earlier weak transfer to CHIMERA was caused by the slide pipeline. With a matched pipeline, transfer is clearly stronger.
- **Code:** `pipeline_phoenix/run26_partA.py`, `pipeline_phoenix/run26_partA_extra.py`. **Plan:** `docs/plans/run26_chimera_gx_plan.md`. **Results:** `results/run26/README.md`, `results/run26/partA/partA_summary.json`, `results/run26/partA/lock.json`, `results/run26/partA/permutations.csv`, `results/run26/partA_extra/partA_extra_summary.json`. Per-patient hit rates are not published.

#### 26-B — CHIMERA RNA-region rerun with the new features
- **Status:** Descriptive (no pass rule)
- **Question:** With the new slide features, do the tiles inside the region dissected for RNA match the RNA better than other tissue?
- **Pass rule:** none (descriptive). An earlier rule (region beats tissue and random tiles by ≥ 0.03, positive in ≥ 80% of folds) is reported but makes no region claim, because CHIMERA has no tumour annotation.
- **What was done:** The earlier within-CHIMERA test was rerun unchanged on 141 patients (5 folds × 5 seeds, pool 20), with a new control: a contiguous patch of tissue tiles of the same size as the RNA region.
- **Result:**
  - KEEP lift: RNA region 2.69, tissue 2.46, outside the region 2.38, random tiles 2.37, whole slide 2.35, contiguous patch 1.84 (`results/run26/partB_align_keep/mask_align_summary.csv`).
  - UNI lift: region 2.61, tissue 2.33 (`results/run26/partB_align_uni/mask_align_summary.csv`).
  - Earlier rule: KEEP meets it (+0.057 over tissue in 80% of folds; +0.079 over random in 84%). UNI does not (72–76% of folds positive) (`results/run26/partB_align_keep/mask_align_verdict.csv`, `results/run26/partB_align_uni/mask_align_verdict.csv`).
  - The region beats the contiguous patch by +0.21 in 96% of folds (`results/run26/partB/partB_summary.json`).
- **Takeaway:** The RNA region gives the best gene↔slide match, but this cannot be separated from "tumour tiles match tumour RNA". It is not evidence for a region-level confidence score.
- **Code:** `pipeline_phoenix/run26_partB_pool.py`, `pipeline_phoenix/run26_partB_score.py`. **Plan:** `docs/plans/run26_chimera_gx_plan.md`. **Results:** `results/run26/README.md`, `results/run26/partB/partB_summary.json`, `results/run26/partB_align_keep/mask_align_summary.csv`, `results/run26/partB_align_keep/mask_align_verdict.csv`, `results/run26/partB_align_keep/mask_align_folds.csv`, `results/run26/partB_align_uni/mask_align_summary.csv`, `results/run26/partB_align_uni/mask_align_verdict.csv`. Per-patient outputs (z-scores, tile counts) are not published.

#### 26-C — Four-cohort patient graph
- **Status:** Deferred
- **Question:** Can one patient graph span four cohorts (bladder, kidney, lung, cervical)?
- **Pass rule:** Rules for when it runs are in the plan. The ruled outcome is cross-cohort edge marker agreement against shuffled and raw-feature graphs, with a 3-of-4 consistency check.
- **What was done:** Not run. SAGE has only a bladder literature graph, so no SAGE workflow would use a four-cohort graph yet.
- **Result:** none.
- **Takeaway:** Revisit when SAGE has graphs for other cancers.
- **Code:** none. **Plan:** `docs/plans/run26_chimera_gx_plan.md` (Part C). **Results:** none.

#### 27-A — What patient-graph edges carry (edges and neighbourhood summaries)
- **Status:** Pass (pre-set rule met)
- **Question:** Do linked patients share more non-RNA traits than unlinked pairs, and does a patient's neighbourhood summary predict the patient's own features?
- **Pass rule:**
  - A1-a: co-carrier lift of edges minus non-edges (mean over the mutation, copy-number and disease-clinical groups), held-out pools, interval above 0, with the in-sample graph agreeing in sign.
  - A5: precision of enriched neighbourhood calls above both the call-weighted base rate and a random-10-patient control.
  - Co-carrier lift = P(both carry) / p².
- **What was done:** Held-out pools from cross-validated embeddings, with the released edge rule rebuilt in each pool. Trait groups: 23 mutations, 7 copy-number calls, and 4 disease-clinical traits (stage, pT, nodes, papillary).
- **Result:**
  - A1-a: +0.23 (0.10 to 0.31) on held-out hospitals and +0.27 on random splits. In-sample edges 1.27 vs non-edges 0.98 (`results/run27/partA/run27_partA_summary.json`).
  - A1-b (descriptive): sharing rises with cosine, Spearman 0.90 (0.36 to 0.98). There is no step at the 0.409 cutoff, and sharing flattens around cosine 0.35 (`results/run27/partA/A1_lift_by_cosine_bin.csv`).
  - Most sharing is copy number, at about 1.4× on edges. Mutations are about 1.05× and disease-clinical traits about 1.08× (`results/run27/partA/A1_lift_by_cosine_bin.csv`).
  - Aligned vs RNA-only graph: +0.01 (−0.09 to +0.09). Aligned vs shuffled space: +0.11 (0.02 to 0.18). Edges vs same-hospital non-edges: +0.24 (0.07 to 0.34) (`results/run27/partA/run27_partA_summary.json`).
  - A5: precision 0.63 vs base rate 0.18, difference +0.45 (0.33 to 0.52). Against the random-10 control (precision 0.08): +0.55 (0.39 to 0.66). There were 223 calls vs 38 for the control, about 0.8 calls per patient (`results/run27/partA/run27_partA_summary.json`).
  - A same-stage filter keeps precision similar (0.68) but leaves fewer than 5 neighbours in 90% of summaries (`results/run27/partA/run27_partA_summary.json`).
- **Takeaway:** Edges are real but modest: linked patients share copy-number state and some clinical state, and little of the mutation profile. They share no more than an RNA-only graph does. Neighbourhood summaries are sparse but precise.
- **Code:** `pipeline_phoenix/run27_partA.py`, `pipeline_phoenix/run27.sbatch`. **Plan:** `docs/plans/run27_patient_graph_eval_plan.md`. **Results:** `results/run27/README.md`, `results/run27/partA/run27_partA_summary.json`, `results/run27/partA/A1_lift_by_cosine_bin.csv`, `results/run27/partA/A1_lift_by_set.csv`. Per-patient outputs (A5 calls, blind edge cards, forced-edge list) are not published.

#### 27-A M3 — Stability of neighbourhood summaries
- **Status:** Fail (pre-set rule not met)
- **Question:** Does a patient's neighbourhood summary stay the same when the graph is rebuilt on 80% of the cohort?
- **Pass rule:** Median per-patient correlation between the full-graph and 80%-graph summaries ≥ 0.6, and above the 95th percentile of an unrelated-patient null.
- **What was done:** The space was retrained on five 80% subsamples. Each patient's summary was compared with their own full-graph summary and with a random other patient's summary.
- **Result:** Median 0.51 vs bar 0.6. The unrelated-patient null's 95th percentile is 0.45, so the result clears the null but fails the bar (`results/run27/partA/run27_partA_summary.json`).
- **Takeaway:** Summaries depend on which patients are in the cohort, so SAGE should present them as leads with a stability warning.
- **Code:** `pipeline_phoenix/run27_partA.py`. **Plan:** `docs/plans/run27_patient_graph_eval_plan.md`. **Results:** `results/run27/partA/run27_partA_summary.json`, `results/run27/README.md`.

#### 27-A M1/M4 — Which traits neighbours share, and neighbour overlap after removing modalities
- **Status:** Descriptive (no pass rule)
- **Question:** Which individual traits do neighbours share beyond the shuffled-pair space, and how much of a patient's neighbourhood survives when modalities are missing?
- **Pass rule:** none (descriptive). A trait counts as "captured" if its AUC interval lies above the shuffled space's (per-trait intervals uncorrected).
- **What was done:** For each trait, the AUC of the neighbour share against the patient's own value was computed on held-out hospitals. For patients with all 5 modalities, overlap with their own full-modality 10 nearest neighbours was measured after masking modalities.
- **Result:**
  - Mean AUC by group (aligned vs shuffled): copy number 0.658 vs 0.596; disease-clinical 0.651 vs 0.603; mutation 0.573 vs 0.556; demographic 0.565 vs 0.599 (`results/run27/partA/M1_trait_agreement.csv`).
  - Captured beyond shuffled: TP53, RB1 and BRCA2 mutation; E2F3, MDM2 and MYC amplification; stage III–IV; positive nodes (`results/run27/partA/M1_trait_agreement.csv`).
  - Not captured beyond shuffled: FGFR3 mutation, +0.03 (−0.03 to +0.11), and papillary histology, +0.04 (−0.01 to +0.10) (`results/run27/partA/M1_trait_agreement.csv`).
  - Death within 3 years is not captured, +0.04 (−0.02 to +0.16); the neighbour C-index is 0.54 (`results/run27/partA/M1_trait_agreement.csv`, `results/run27/partA/run27_partA_summary.json`).
  - Neighbour overlap: RNA + 3 other modalities 0.87–0.88; slide only 0.53; all except RNA 0.90 (`results/run27/partA/run27_partA_summary.json`).
- **Takeaway:** Neighbours share a handful of copy-number, mutation and stage traits beyond the control, but not FGFR3 or papillary status. Losing RNA barely matters when the other four modalities remain; a slide alone keeps about half the neighbourhood.
- **Code:** `pipeline_phoenix/run27_partA.py`. **Plan:** `docs/plans/run27_patient_graph_eval_plan.md`. **Results:** `results/run27/partA/M1_trait_agreement.csv`, `results/run27/partA/M4_reliability_by_set.csv`, `results/run27/partA/run27_partA_summary.json`.

#### 27-A A4 — Edge confidence weight and shared-modality similarity
- **Status:** Fail (pre-set rule not met)
- **Question:** Should patient similarity be computed only on the modalities both patients have, instead of using the cosine of whole patient vectors?
- **Pass rule:** Adopt shared-modality similarity only if its mean trait AUC is ≥ +0.01 over patient-vector cosine (lower bound > −0.005) and its neighbour overlap at 2–3 modalities is not worse (lower bound of the difference > −0.02).
- **What was done:** The two similarity measures were compared on the same traits and the same masking curve. The edge confidence weight (derived from M4 overlaps) was checked by edge-weight group.
- **Result:**
  - Shared-modality similarity: mean AUC −0.004 (−0.016 to +0.003); overlap at 2–3 modalities −0.08. Not adopted (`results/run27/partA/run27_partA_summary.json`).
  - The edge weight cannot be checked in this cohort: 315 of 411 patients have all 5 modalities, so edges fall into only two weight groups, with lift 1.14 and 1.12 (`results/run27/partA/A4_lift_by_weight_tertile.csv`; 315/411 from the README).
- **Takeaway:** Keep the simpler patient-vector cosine. The edge confidence weight stays in the design but is untested here.
- **Code:** `pipeline_phoenix/run27_partA.py`. **Plan:** `docs/plans/run27_patient_graph_eval_plan.md`. **Results:** `results/run27/partA/run27_partA_summary.json`, `results/run27/partA/A4_lift_by_weight_tertile.csv`.

#### 27-A2 — Patient-graph figures
- **Status:** Descriptive (no pass rule)
- **Question:** What does the bladder patient graph look like when coloured by trait, and how does sharing change with edge cosine?
- **Pass rule:** none (figures only).
- **What was done:** Static figures were drawn from the released graph and the run 27 summaries:
  - six trait panels on one graph layout, with a second layout seed as a check;
  - co-carrier lift by cosine bin;
  - molecular vs clinical gains over the shuffled space, bladder vs kidney.
  A private interactive prototype was also built and is not published.
- **Result:** Figures only; numbers are as in 27-A and 27-B (`results/run27/A2/A2_graph_traits.png`, `results/run27/A2/A1_lift_by_cosine.png`, `results/run27/A2/B_molecular_vs_clinical.png`).
- **Takeaway:** The figures show a smooth rise of sharing with cosine and no natural boundary at the edge cutoff.
- **Code:** `pipeline_phoenix/run27_A2_figures.py`, `pipeline_phoenix/run27_charts.py`. **Plan:** `docs/plans/run27_patient_graph_eval_plan.md`. **Results:** `results/run27/A2/A2_graph_traits.png`, `results/run27/A2/A2_graph_traits.svg`, `results/run27/A2/A2_graph_traits_forcelayout.png`, `results/run27/A2/A2_graph_traits_forcelayout.svg`, `results/run27/A2/A2_graph_traits_forcelayout_seed1.png`, `results/run27/A2/A2_graph_traits_forcelayout_seed1.svg`, `results/run27/A2/A1_lift_by_cosine.png`, `results/run27/A2/A1_lift_by_cosine.svg`, `results/run27/A2/B_molecular_vs_clinical.png`, `results/run27/A2/B_molecular_vs_clinical.svg`. Per-patient layout files and the interactive page data are not published.

#### 27-B — Patient graphs in other cancers (kidney, lung, cervical)
- **Status:** Fail (pre-set rule not met)
- **Question:** Do graph neighbours share molecular state (mutations, copy number) more than disease-clinical state, in bladder and in other cancers?
- **Pass rule:**
  - In each cohort: the molecular minus clinical difference in (AUC minus shuffled-space AUC) must have a bootstrap lower bound > 0.
  - "General" if this holds in TCGA-BLCA and in at least 2 of the other evaluable cohorts.
- **What was done:** The same recipe was applied to TCGA-KIRC (kidney, held-out hospitals), CPTAC-LUAD (lung, 228 patients) and HTMCP-CC (cervical, 123 patients), using each cohort's own cross-validated space and degree = 12% of the pool. Part A's edge checks were rerun unchanged on each cohort.
- **Result:**
  - Molecular minus clinical: bladder −0.021 (−0.055 to +0.009); kidney +0.033 (−0.016 to +0.086); lung +0.019 (−0.028 to +0.069); cervical +0.031 (−0.059 to +0.117). It is not shown in any cohort (`results/run27/partB/blca_summary.json`, `results/run27/partB/kirc_summary.json`, `results/run27/partB/cptac_summary.json`, `results/run27/partB/htmcp_summary.json`).
  - Edges vs non-edges (co-carrier lift): kidney +0.39 (0.09 to 0.72); lung +0.39 (0.26 to 0.51); cervical +0.00 (−0.11 to +0.12) (`results/run27/partB_a1/kirc_A1_summary.json`, `results/run27/partB_a1/cptac_A1_summary.json`, `results/run27/partB_a1/htmcp_A1_summary.json`).
  - Edges vs an RNA-only graph: −0.07, +0.01 and −0.04 for kidney, lung and cervical; never clearly better (same files).
  - Kidney edges share mutations (lift 1.83 vs 0.80 for non-edges) and broad copy-number changes (1.39 vs 0.89) (`results/run27/partB/kirc_summary.json`).
  - Summary stability (median, with the unrelated-patient 95th percentile in brackets): kidney 0.66 (0.77), lung 0.56 (0.67), cervical 0.31 (0.77). All fail (`results/run27/partB/*_summary.json`).
- **Takeaway:** Edges carry real, modest sharing in 3 of 4 cancers and none in cervical. They are never better than an RNA-only graph, and summaries are unstable everywhere. The earlier idea that neighbours share molecular more than clinical state was not supported on average; even in bladder, the plan's own reading of the means already pointed the other way.
- **Code:** `pipeline_phoenix/run27_partB.py`, `pipeline_phoenix/run27_partB_a1.py`, `pipeline_phoenix/run27B.sbatch`, `pipeline_phoenix/run27Ba1.sbatch`. **Plan:** `docs/plans/run27_patient_graph_eval_plan.md`. **Results:** `results/run27/README.md`, `results/run27/partB/blca_summary.json`, `results/run27/partB/kirc_summary.json`, `results/run27/partB/cptac_summary.json`, `results/run27/partB/htmcp_summary.json`, `results/run27/partB/*_trait_aucs.csv`, `results/run27/partB_a1/*_A1_summary.json`, `results/run27/partB_a1/*_A1_lift_by_set.csv`, `results/run27/partB_a1/*_A1_lift_by_cosine_bin.csv`.

#### 27i — Can a slide alone stand in for missing omics?
- **Status:** Negative result
- **Question:** For a patient with only a frozen slide, does the shared space recover mutation and copy-number calls better than simple slide-only methods?
- **Pass rule:**
  - Moot check: if a direct slide classifier's mean AUC lower bound is ≤ 0.5, the slide carries no usable molecular signal and the question is moot.
  - Otherwise S1 (bladder, held-out hospitals): shared space minus raw slide neighbours and shared space minus slide classifier, each with lower bound > 0.
- **What was done:** Mutation and copy-number calls were predicted from the slide only, in four ways:
  - neighbours in the shared space;
  - neighbours in raw slide features;
  - a direct slide classifier;
  - an upper reference that uses the full patient vector.
  This was done for bladder and kidney.
- **Result:**
  - Bladder, all calls, held-out hospitals: shared space 0.54, raw slide neighbours 0.52, slide classifier 0.52 (interval 0.499 to 0.533), full profile 0.59. The moot condition is met (`results/run27/27i/blca_27i_summary.json`).
  - Bladder copy number: 0.56 vs 0.50 vs 0.51 (`results/run27/27i/blca_27i_summary.json`).
  - Kidney, all calls: 0.58 vs 0.56 vs 0.55, full profile 0.70. Inconclusive (`results/run27/27i/kirc_27i_summary.json`; note: `results/run27/README.md` gives the classifier as 0.56).
- **Takeaway:** No tested method gives slide-only patients molecular features reliable enough for SAGE, so cohorts without omics cannot be filled in from slides.
- **Code:** `pipeline_phoenix/run27i_slide_only.py`, `pipeline_phoenix/run27i.sbatch`. **Plan:** `docs/plans/run27i_slide_only_plan.md`. **Results:** `results/run27/README.md`, `results/run27/27i/blca_27i_summary.json`, `results/run27/27i/kirc_27i_summary.json`.

#### 27h — Do comparison patients help SAGE's hypotheses?
- **Status:** Planned, not run
- **Question:** Does SAGE write better hypotheses for a patient's case when it is also given a short summary of comparison patients? Should those patients be chosen by filtering on measured features or by the embedding graph?
- **Pass rule:**
  - Sign tests over index patients (one-sided p < 0.05) on blind pairwise quality ratings:
    - R0: feature-filtered group beats random patients;
    - R1: filtered group beats case-only;
    - R2: embedding neighbours beat both the filtered and the random groups;
    - R3: guardrail against harm.
  - A pilot first requires that SAGE actually uses the context (≥ 30% uptake).
- **What was done:** A design with four arms is fixed: case only; all carriers of the query feature; the 20 nearest embedding neighbours; random patients. Outcomes are never shown to SAGE. The run has not been carried out.
- **Result:** none.
- **Takeaway:** This is the test that would decide whether the patient graph adds value inside SAGE, rather than only being true but unstable.
- **Code:** none yet. **Plan:** builds on the pinning experiment, so it will be published together with it. **Results:** none.

#### 28 — KEEP zero-shot concept scores as named slide features
- **Status:** Fail (pre-set rule not met)
- **Question:** Within each cohort, does a KEEP text-concept score from the slide (immune, stromal, proliferation) rank patients the way the matching RNA marker score does, in all four cohorts?
- **Pass rule:**
  - R0 validity: a nonsense prompt's Bonferroni interval overlaps [−0.10, 0.10] in every cohort × RNA-score cell.
  - R1 signal: rho > 0 in all 4 cohorts and lower bound > 0.10 in at least 3.
  - R2 consistency: I² < 50%.
  - R3 specificity: in at least 3 of 4 cohorts, the concept ranks its own target above the others and beats a reference-only control.
  - All four rules → usable. Immune is the primary concept.
- **What was done:** Per-tile KEEP text-aligned features were scored against concept prompts in TCGA-BLCA (frozen slides, 404 patients), TCGA-KIRC (493), CPTAC-LUAD (228) and HTMCP-CC (123). A ridge model trained on one cohort and applied to the others served as a learned comparator.
- **Result:**
  - All three concepts are "not usable"; R0 fails (`results/run28/verdicts.csv`).
  - The nonsense prompt tracks RNA in 4 of 12 cells, e.g. BLCA immune rho −0.28 and LUAD proliferation −0.32 (`results/run28/cells.csv`).
  - Immune own-target rho: BLCA 0.58, KIRC 0.28, LUAD 0.49, cervical 0.40. It passes R1 and R3 but fails R2 (I² 0.87) (`results/run28/verdicts.csv`).
  - Immune beats the reference-only control in 4 of 4 cohorts (`results/run28/verdicts.csv`, `results/run28/paired_vs_ref_only.csv`).
  - The FFPE-only repeat (3 cohorts) gives the same verdicts (`results/run28/verdicts.csv`).
  - Ridge transfer beats zero-shot by at least 0.10 rho in 3 of 4 cohorts for stromal, but not for immune (`results/run28/ridge_vs_zero_shot.csv`; summarized in the README).
- **Takeaway:** SAGE does not get KEEP concept scores as slide features; slide information for SAGE stays limited to pathology reports. A frozen, trained stromal probe is the next candidate and would need its own pre-registered test.
- **Code:** `pipeline_phoenix/run28_concept_scores.py`, `pipeline_phoenix/run28.sbatch`. **Plan:** `docs/plans/run28_concept_scores_plan.md`. **Results:** `results/run28/README.md`, `results/run28/verdicts.csv`, `results/run28/cells.csv`, `results/run28/paired_vs_ref_only.csv`, `results/run28/ridge_transfer.csv`, `results/run28/ridge_vs_zero_shot.csv`. Per-slide scores are not published.
