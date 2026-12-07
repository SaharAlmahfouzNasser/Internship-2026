# Project timeline, July to November 2026 (updated 19 Nov)

Built from the full saved chat history (five session files, 23 Jul to 9 Nov 2026), the project notes and the notebooks. People appear only by role: **the student** (author), **the lead** (project lead), **a collaborator** (volunteer PhD student who gives method feedback and later runs survival analysis), **the urologist** (clinical collaborator of a collaborator), **teammates** (other interns). Numbers are as recorded when they were produced; check against the notebook output or result file before quoting externally. `02_findings.md` collects results by theme; `08_errors_and_lessons.md` lists what went wrong and how it was fixed.

**Project in one line:** test whether aligned or fused embeddings of gene expression, methylation, miRNA, protein (RPPA), slides, clinical text and CT carry more usable information than a single modality on TCGA-BLCA (about 411 patients, cBioPortal export `blca_tcga_pub_2017`), and whether scanner or hospital signal can be removed from slide embeddings, as a step toward a population-conditioned hypothesis system ("SAGE") built on a literature graph.

---

## Phase 0. Setup and smoke tests on a laptop (23 Jul to mid Sep)

**23 Jul.** Created the `Multimodal AI` folder in the lab's shared repository and pushed it on a personal branch (the folder holds only a placeholder file).

**27 Aug. CPU-only smoke test of the two data and encoding libraries (MINDS, HoneyBee).** Budget: 20 GB disk, no GPU.
- MINDS runs locally as a Postgres container plus a Python package. Its only ingestion function loads every open GDC case with no project filter and one INSERT per row, which timed out. Workaround: call the GDC clinical and biospecimen endpoints directly with a TCGA-BLCA filter and feed the result to MINDS' own loader. 412 cases and 10 tables loaded in 19 s.
- A 5-patient sample was pulled (clinical, biospecimen, RNA, methylation, miRNA, mutations, copy number, RPPA, pathology report, one slide): about 128 MB plus one 24 MB slide. The full set of slides for five patients was 17 GB, so slides were skipped under the budget.
- SeNMo (the multi-omics encoder) is a 7-layer MLP; its pretrained ensemble is 10 checkpoints of 7.76 GB (about 76 GB), not the ~3 GB claimed in the code docstring, so one checkpoint was chosen.
- Documented features that are not actually implemented in the code were listed (a Qwen3 text encoder and a CONCH encoder).

**Early Sep. Encoder verification and data inventory (still on the laptop).**
- Standard set: every encoder (SeNMo, GatorTron, UNI, UNI2-h, RadImageNet) must load real pretrained weights (checked for missing and unexpected keys, and that weights differ from random initialization) and run on real data.
- Bugs found in the libraries and fixed locally: GatorTron checkpoint key prefix (`bert.`) and SeNMo prefix (`module.`), import chains that pull in unrelated heavy dependencies, a numpy 2 / torch 2.2 mismatch (worked around with `torch.frombuffer`), and a dead imaging-archive API version (v2 returns 410; v3 is a SQL endpoint).
- Whole-slide preprocessing was tested for real effect (tissue detection, Reinhard / Macenko / Vahadane stain normalization). A first test of the normalizer was wrong (fitting a normalizer to the same image is a correct no-op) and was redone against a different target.
- Radiology: the GDC hosts no radiology for TCGA-BLCA. The Imaging Data Commons has CT/MR for 120 of 412 patients; none are in the 5-patient sample.
- Every inventory report tags each claim as confirmed by inspection, inferred from filename or metadata, or not found.
- BLCA vs BRCA clinical schemas were compared on a shared canonical field list.

---

## Phase 1. First notebook set on PACE-ICE (8 to 28 Sep)

Georgia Tech's student cluster (PACE-ICE) was the first compute environment; the notebooks are in `sage_pace_notebooks/`.

**8 to 17 Sep.**
- Surveyed the lab's shared drive (pathomics, radiomics, rad-path and other folders) for existing TCGA-BLCA data.
- Notebook 01: EDA for each data type. Notebook 02: clinical text built into sentences and encoded with GatorTron (mean-pooled). A bug that doubled TNM prefixes ("TT3a") was fixed. Notebook 03: SeNMo input vector (80,697 dimensions from fixed per-modality widths) and a sanity check of the pretrained checkpoint. HoneyBee's preprocessing was found to implement only 2 of the paper's 5 gene-expression steps; methylation short of the target width gets zero-padded; mutation preprocessing trims rows at random, so it was done once on the whole cohort.
- Notebook 04: pulled CT/MR from the imaging archive directly to scratch (120 patients, 55.65 GB; serial download was too slow, so it was parallelized with 16 workers). Notebook 05: slide encoding with UNI / UNI2-h on 10 slides. Notebook 06: join the per-patient embeddings on patient ID (separate blocks for late fusion, concatenated vector for early fusion).
- Environment issues solved: gated model downloads need `HF_HUB_DISABLE_XET=1` and `HF_HOME` on scratch (home quota is small); an isolated conda environment avoids ABI conflicts with the shared anaconda module; a wrong data path (`~/scratch/blca_tcga_pub_2017` instead of `~/scratch/TCGA-BLCA/blca_tcga_pub_2017`) had propagated across notebooks and was corrected.

**17 to 23 Sep. Evaluate before building more.**
- Added a proper evaluation: freeze an embedding, fit a Cox model on it (PCA fit on the training fold only), score by 5-fold cross-validated C-index. A trivial stage-only Cox model gives 0.6267 +/- 0.0480 as the floor.
- Results: GatorTron text embedding 0.6567 +/- 0.0443; SeNMo's pretrained hazard score about 0.61 on the rebuilt cohort (paper: 0.609, with the caveat that the exact per-cancer feature list was never published, so the rebuilt feature columns do not exactly match what the checkpoint was trained on).
- Notebook 07: CT encoders compared head to head (Merlin vs RadImageNet, 107 patients after conversion; 38 of 717 series failed on genuine DICOM spacing or size problems; 14 more failed orientation in Merlin; no patient lost all series). Both encoders scored near chance.
- miRNA: the cBioPortal export has no miRNA, but the GDC does (409 of 412 cases). 874 files were downloaded (178 MB). The file-UUID to patient-barcode mapping was resolved through the GDC files API (single and batched), not from a local file.
- Concept work with the student: Setup A (frozen encoder plus a probe) only evaluates; Setup B (encoder and head trained together by backpropagation) actually improves an encoder. Regularized Cox and gradient-boosted survival models have no embedding at all (a third category).

**23 to 24 Sep. Omics encoder retrained from scratch (notebook 08).**
- Plan: task-aware feature selection (univariate Cox significance for gene expression, methylation and miRNA; frequency filter for mutations; keep clinical and protein as is), a small network (128, 64, 48, then a hazard), Cox partial-likelihood loss, 5-fold cross-validation.
- First result 0.6888, then found to be inflated by about 30 percent through leakage (feature selection and imputation done outside the folds). After refitting selection and imputation inside each fold and tuning feature counts (150, 750, 1500, 3000 per continuous modality): gene 3000 / methylation 3000 / miRNA 1500 gives **0.6265 +/- 0.0249**. The honest number replaced the inflated one. Result: omics signal is diffuse; a wide panel beats a narrow top-K.
- Notebook 08 was rewritten with checkpointing for the cluster's limited session time (per-fold caches, resumable steps).

**24 to 28 Sep. Fusion (notebook 09).**
- Built fusion of GatorTron text and the omics encoder with a learned gate, then a fixed 50/50 average as an ablation, then a three-way fusion with CT. The gate behaved non-randomly but inconsistently (one large per-fold swing). The three-way fusion worked mechanically even when the CT branch had no signal, so a poor CT input (not a broken architecture) was the problem.
- Direction for the literature graph: patient nodes should link to the graph through explicit entities ("Path B") rather than through embedding similarity ("Path A"); implementation deferred.
- Sent a message to a collaborator about foundation models already aligned to text (the point being to use KEEP and SlideChat as feature extractors, not to train contrastive alignment from scratch with too few pairs). Their reply and a later note about radiology vs pathology vocabulary (the same word can mean different things) shaped the plan.
- RadCLIP: its public release is 2D only, so a slice-aggregation strategy was needed. Notebook 10 re-encoded CT with it. CT stayed uninformative.

---

## Phase 2. Rebuild on PACE-Phoenix (1 to 22 Oct)

**1 to 5 Oct.** After the 1 Oct meeting the student got access to the larger cluster (PACE-Phoenix) and the pipeline was rebuilt from scratch in `sage_phoenix_notebooks/`.
- Pulled the data again: cBioPortal export, 457 diagnostic slides (456 md5-verified; the extra one belongs to a patient with omics and a slide but no clinical row), 717 CT series, miRNA, manifests. Checked that GDC-pulled slides match the lab-drive copies. Set up the conda environment (`sage`) and kernel.
- Notebook 00: cohort table keyed by 12-character TCGA barcode with per-patient modality flags (386 patients with slides, 33 tissue source sites).
- Notebook 01: WSI preprocessing and encoding with four encoders (UNI, UNI2-h, CONCH, KEEP). Pre-stated pilot rule for stain normalization. Found that HoneyBee's legacy tile logic gives about 2.5x effective magnification on these slides, not 20x.
- Setup problems solved: GPU wait times, torch built for sm_75 and newer (no V100), a kernel-crashing arm (loads the entire 40x level), a segmentation crash from multiprocessing sockets, preempted jobs leaving stale lock files, KEEP loading error from a patched layer class, and a DataLoader pin-memory failure in Jupyter.
- Weekly plan from the 1 Oct meeting: pathology encoding on Phoenix, gene-to-slide contrastive alignment, a look at the hospital EHR files, justify the text-anchor approach, fusion ablation with more operators including concatenation, RadCLIP and KEEP, GNN reading, evaluate the CHIMERA challenge data.

**5 to 15 Oct. Alignment experiments and text anchors.**
- Notebooks 02 to 04: direct alignment (linear heads, symmetric InfoNCE) between modality pairs, text-anchored alignment (heads into a frozen text embedding) and CCA, with nested tuning, site-held-out splits, retrieval lift over chance, and a shuffled-pairing control.
- Findings: alignment is data-limited and was under-tuned at first. After tuning (64 PCA components plus unsupervised per-hospital centering), direct alignment ties CCA on 22 of 28 pairs and beats text anchoring by 0.15 to 0.27 lift. The text anchor's weakness is information content, not format.
- Notebook 05/06: richer clinical sentences did not help and added hospital signal. Raw TCGA pathology reports (378 of 411 patients) reveal the hospital (balanced accuracy 0.95), so reports were extracted into closed-vocabulary fields with an LLM API (cheapest model; 378 reports cost $0.46), turned into standard sentences, and tested. The signature fell but not to the clinical-sentence level, and there was no gain on held-out hospitals. Decision: keep the base clinical sentence.
- Shared embedding space for the literature graph (notebook 07): gene expression as the hub, one linear head per modality, then one linear projection into the text embedding space of the graph. The projection costs 9 to 15 percent of alignment. The graph's published text model variant and node names were never confirmed.
- Survival (notebooks 09, 10): plain Cox 0.657; best fusions 0.660 (aligned) and 0.672 (Cox-screened deep fusion); placebo branches about 0.658; pre-specified confirmation gain +0.004. Clean null: no demonstrated benefit beyond age, stage, grade, sex.
- 13 to 14 Oct: moved project-relevant files from ICE to Phoenix (rsync works directly, 87 MB/s; course files and caches were deliberately left).
- Wrote a findings report and progress log in Notion (names removed from the report at the student's request).

**15 to 22 Oct. Robustness and the unpaired aligner.**
- Notebooks 11 to 16: unpaired alignment gate, CKA screen, pooling variants, native text encoders of CONCH and KEEP, text bridge without pairs, learning curves, label probes, and a survival-metrics step (Kaplan-Meier, log-rank, hazard ratio).
- Results: unpaired alignment works only for gene to methylation (lift 3.0 to 3.5 vs 1.6 to 2.0 for slide to RNA); a few true pairs with an orthogonal map beat contrastive heads at 100 pairs or fewer; PCA size has an inverted U (best at 32 to 64); plain mean pooling stays; nine fusion operators tie within noise (averaging best or near-best; product and Kronecker collapse); aligned embeddings add nothing for survival beyond four clinical variables; label probes: aligned below raw, fusion beats weak modalities only; CT carries sex, age and BMI but no tumor information.
- A scorecard conclusion: alignment value is cross-modal retrieval and neighbour-based discovery; no gain over raw for survival or tumor labels.

---

## Phase 3. Direction change and generalization checks (22 Oct to 29 Oct)

**22 Oct meeting.** Decisions: the unpaired Rosetta-style approach is closed; CHIMERA (an external challenge cohort) is used only to check generalization of the TCGA alignment, with half reserved for a single final score; next is a static patient-to-patient graph on TCGA-BLCA for population-conditioned hypothesis generation; adversarial site-bias removal is parked; assess which ideas will work before running experiments. The meeting note was trimmed to team-facing content; personal notes moved to a separate prep page.

**23 to 24 Oct. CHIMERA transfer test (notebook 15).** Task 3 of the challenge has 176 public paired training cases (not 368) and tile features from one encoder only; licence is CC-BY-NC-SA with a publication embargo (never confirmed with the organizers). The development half gave lift 3.12 (rule met narrowly); the reserved half, scored once, gave 1.83 with a control of 0.83, so the pre-set rule failed. Reported as weak transfer (about 2 to 3 times chance vs 6.7 for held-out TCGA hospitals). The reserved half is spent; no rerun.

**24 to 29 Oct. Static patient graph (notebook 17) and an adversarial head (notebook 18).**
- Diagnostics D1 to D5 on a patient-to-patient graph built from the shared space: a centered gene-plus-methylation graph when the hospital is known, an uncentered fallback with a caveat, slide-only via the gene pool. A patient-to-cohort example and reliability table: FGFR3, RB1 and E2F3 are recovered at 3 to 5 times lift with low recall; no signal for TP53 or stage.
- Adversarial site head: does not replace centering; no further tuning.
- Missing-modality study without retraining (Step 14): 31 modality subsets scored by cosine to the full vector, retained signal and neighbour overlap; 30 of 31 subsets stay usable.
- Open questions parked for the lead: how the graph system handles two graphs, the exact text-embedding variant, whether a linked patient graph improves hypotheses.

---

## Phase 4. Site-signal studies and the classification check (29 Oct to 5 Nov)

**30 Oct meeting asks.** (1) A stain-normalization study (unnormalized X vs normalized X1..Xn; Macenko suggested by the lead, Vahadane by a collaborator) and a morphology-only embedding from the dimensions that stay stable across normalizations; judged by a hospital probe (target at chance) and top-5 same-hospital retrieval. (2) An embedding-quality classification check (stage, survival status, recurrence over single, pair, triple and full fusion) before building the patient graph. (3) A clearer metric than "retained signal". (4) A search for more bladder datasets (parked). (5) Joining the aligned space to literature embeddings deferred.

**3 to 4 Nov.**
- Notebook 19: hospital vs scanner (scanner and hospital are confounded: 8 of 18 hospitals use one scanner, 7 of 9 scanners serve several hospitals; each is readable inside the other). Hospital probe raw 0.72 (KEEP) and 0.78 (UNI); centering 0.018 and 0.025; ComBat 0.015 and 0.025; an RNA-based morphology filter 0.17 and 0.18 and it failed the pre-set rule (keeps 23 to 25 of 64 components; biology check falls to 0.53 and 0.51).
- Notebook 19b: scanner centering. Brings the scanner probe to chance but leaves the hospital probe at 0.52 to 0.59 (raw 0.73 and 0.78); the stored-means version usable on a new patient does no better than raw (top-5 ratio 1.99 and 2.01). Hospital centering stays default.
- Notebook 21 and 21b: embedding-quality check, 84 representations (42 combinations raw and aligned). Raw gene expression is the stable pick (about 0.595 mean AUC); fusion and alignment add nothing; the signal survives holding out whole hospitals but stays below age, sex, stage and grade (survival 0.69 to 0.71, recurrence 0.69 to 0.70); hospital alone scores about 0.594 on the mean; stage is only weakly readable (0.57 to 0.61).

**4 to 5 Nov. Notebook 20 (stain normalization study) and 20b (stability filter).**
- 198 pilot slides, 126 patients, 4 arms (none, Reinhard, Macenko, Vahadane), two encoders (UNI, KEEP), 3 seeds. Colour check (Lab a and b channels) passed: ratio to unnormalized 0.17 to 0.22 for a and 0.06 to 0.07 for b (rule: under 0.5).
- GPU shortage on Phoenix: 173 of 198 slides were encoded there; the last 25 were encoded on an ICE V100 (cu126 torch environment); a consistency check against Phoenix gave cosine 1.000000. A desktop-GPU backup route was prepared and not used.
- Scoring (CPU, run on ICE): neither R1 nor R2 passes for any arm. R2 was unreachable by design because the centered baseline was already at its floor (about 0.01); recorded as a limit of the rule, not a finding. Raw hospital probe falls by 0.13 to 0.17 but stays about ten times chance; top-5 site ratio 2.1 to 2.7 vs bar 1.5.
- 20b: the most stable 25 percent of dimensions lowers the hospital probe slightly (KEEP 0.631 and UNI 0.688 vs random 0.688 and 0.765; scanner probe KEEP 0.476 vs 0.596 random). Not enough to pass. The written expectation that stable, unstable and random subsets behave alike was wrong.
- Notebook 17 Step 14 figure refreshed (cosine metric replacing "retained signal").
- **5 Nov meeting prepared and given:** Notion page (original and a trimmed presentation copy), a 40-slide deck (17 main slides, divider, 22 appendix slides) with figures, a presenter script and Q&A kept private, an audit of the page for errors (several corrected: a mixed-up scanner claim, an overstated "normalization adds nothing after centering", wording about literature numbers).

---

## Phase 5. New direction and reflection (6 to 9 Nov)

- **Reflection** on why three lines of work gave modest results: removing scanner or hospital signal (not mainly colour; confounding; small n), fusion for prediction (small sample, strong clinical baseline, linear probe, objective mismatch, binary status ignores time), and graph alignment to the literature graph (weak text link; the key hypothesis test not run). Proposed cheaper checks before a new dataset: patient-level intervals, C-index and ordinal metrics, grayscale or hematoxylin-only arm, lower-dimensional fusion.
- **6 Nov meeting.** Collaborator A will run Kaplan-Meier and multivariable (Cox, forest plot) analysis on combined embeddings plus clinical variables and return figures for the next lab meeting; classification AUC is no longer the headline test. Link the patient graph to the literature graph through entities (not embedding alignment); stain work gets little more time; a one-page comparison of fusion and alignment methods; review the Apollo preprint the following week. Collaborator A's stain idea: embed X, XA, XB, XC from the same region and remove the colour variation (close to notebook 20b's stability filter; a projection variant is untested).
- **Papers read:** CLEP, an EHR-to-knowledge-graph paper in atopic dermatitis, OAG/LinKG, CONCH, CausalGame, Apollo. Mapped to the plan in `06_references_datasets.md`.
- **Dataset research:** MIMIC-IV and MIMIC-IV-Note (text and entity side only; no omics or slides), other TCGA cancers, a single-center head and neck set, MSK-CHORD, CPTAC, TCGA pathology reports (already tried and found hospital-heavy).
- **Handoff planning:** plan a private repository first, then a cleaned snapshot into the lead's repository; lab project storage has no student write access, so uploads to it need another person; embeddings were once shared with other interns through OneDrive.

---

## Phase 6. Survival results, the region-of-interest question and cross-cohort checks (12 to 19 Nov)

**12 Nov meeting.** Collaborator A presented Cox and Kaplan-Meier results on the exported embeddings: clinical only about 0.65; the provided combination 0.68 (HR 1.74, p 0.005); best clinical + mRNA + miRNA + RPPA about 0.69. CT always hurt; text alone was poor. Not yet checked: an interval on the gain over clinical, a noise control, the number of combinations tried. The lead asked for embedding stability under noisy or missing input; a collaborator asked whether results hold in another cohort. Six papers were assigned for review on 19 Nov.

**15 to 16 Nov.** The system paper and repository were read: literature-graph node names carry no standard identifiers (HGNC or UMLS); the current build normalizes entity types and relations and merges near-identical names (cosine 0.9). A note on the 12 Nov page that said names were "normalized" was corrected. **Weekly call (16 Nov):** goal set as picking the best alignment strategy using alignment metrics plus prognostic signal. Collaborator A's main concern: slide and RNA may not come from the same region of the tumour, so alignment could learn hospital or scanner patterns instead.

**18 Nov. Next-step plan and searches.** Collaborator A's written next step: (1) validate across cohorts (a cohort = a separate dataset), (2) try newer methods if results do not generalize. Searches for paired cohorts, precomputed aligned embeddings and 2026 limited-supervision alignment methods (`06_references_datasets.md`). MTBBench (suggested by the lead) checked: an LLM tumour-board benchmark, not an alignment cohort. Agreed framing: a **region-match ladder** first (TCGA frozen vs diagnostic slides, CHIMERA RNA masks, HEST-1k same-section halves), then **replication** on other cohorts (HTMCP-CC, then CPTAC-LUAD, then PTRC-HGSOC). Same pipeline before alignment everywhere (KEEP backbone and UNI, TRIDENT, 20x / 256 px, mean pooling, log expression, top 2,000 genes, PCA 64, direct contrastive and CCA); differences that cannot be removed are listed with each result. Pass rules written before each run (`07_methods_glossary.md`).

**18 Nov. Runs (all results in `02_findings.md` section M).**
- Pipeline audit: the best slide encoder for gene↔slide is the KEEP backbone, not UNI; TRIDENT and the 20x / 256 px tiling were never compared. Preprocessing check: log + top 2,000 genes kept (no variant passes).
- CHIMERA RNA-region test (raw-slide coordinates and 169 RNA masks downloaded from the public bucket): small gain, rule not met.
- TCGA frozen top / bottom slides (467 slides, 119 GB) downloaded to Phoenix, segmented and encoded on ICE: frozen beats diagnostic in every fold; an RNA-plate control (28 plates) confirms it is not a sequencing-batch artefact.
- HTMCP-CC (cervical) omics and H&E downloaded from the GDC, loaders written, replication run: same ordering and similar levels as TCGA.
- SOTAlign and a TEMI-style adaptation cloned (read only), ported and run: neither beats direct contrastive, within TCGA or for transfer to CHIMERA.
- Survival with a random-embedding control (TCGA, HTMCP-CC).
- Phoenix GPU sessions were not granted, so all GPU work moved to ICE (RTX 6000 sessions); CPU analyses ran as ICE CPU jobs when the Phoenix free queue backed up. ICE scratch was cleaned (checksum-verified copies on Phoenix first).

**18 to 19 Nov.**
- HEST-1k: 194 human cancer sections (about 108 GB) downloaded to ICE, spot patches encoded: the same half beats the other half of the same section (87 to 89 percent of sections).
- CPTAC-LUAD (lung adenocarcinoma): one primary-tumour slide per patient (229) from the Imaging Data Commons, omics from the GDC; replication and survival run. The CPTAC slide copies were deleted afterwards (ICE 89 GB, Phoenix 432 GB).
- PTRC-HGSOC (ovarian): 348 slides (129 GB) and the PDC proteome downloaded to Phoenix (the data use agreement was accepted by the student). All 348 slides link to the proteome (158 patients). Copy to ICE, segmentation and encoding in three batches started on 19 Nov; finished 26 Nov (347 slides): protein↔slide lift 3.69 at pool 20, 3.25 with whole sites held out.
- CoMM (synergy-aware fusion) cloned read only, ported and run on ICE CPU (job 7170579): does not beat our aligned vector for survival in any cohort and is worse for retrieval.
- 19 Nov meeting page prepared: six paper reviews, MTBBench, cross-cohort results 1 to 5, other alignment methods.

**25 Nov (ICE CPU)**
- Frozen slides in the shared space, raw-feature and nonlinear-head controls, leave-one-out retrieval, pair-consistency score (failed), missing-modality test (average of present modalities usable for every single modality) and one reference table; results on the Nov 26 page. The 26 Nov meeting was not held (Thanksgiving).
- TCGA-KIRC (kidney) as a second cancer: 508 frozen slides plus omics downloaded from the GDC to ICE (98.7 GB), encoded on an ICE H200 (3 h). Gene-frozen slide retrieval replicates (lift 3.52 / 3.39, bladder 3.65 / 3.61); survival does not improve.

## Where things were recorded in Notion
Progress log, findings report, concept-review Q&A, weekly tasks page, one meeting note per meeting (22 Oct, 30 Oct, 5 Nov original and presentation copy, 12 Nov, 19 Nov), a private to-dos page per meeting, a private presenter script and Q&A (kept out of the repo). This repo is the long-term record.
