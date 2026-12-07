# References and datasets (links or identifiers only; no PDFs in the repo)

Papers are named by title or topic; author names are omitted.

## Papers read for the 6 Nov direction
| Paper | Relevance to this project |
|---|---|
| **CLEP** (Bioinformatics 37(19), 2021; code at github.com/hybrid-kg/clep) | Adds patients to a knowledge graph with edges to features at distribution extremes (top or bottom 5 percent of the control distribution), then learns patient vectors with a knowledge-graph embedding model (RotatE). On ADNI blood RNA, AUC went from 0.48 to 0.64 on raw data to 0.83 to 0.91. Robustness controls: shuffled labels and a permuted graph. Closest to the entity-edge plan. Caveat: the threshold was tuned on the same task. |
| **Connecting EHRs to a biomedical knowledge graph in atopic dermatitis** (Sci Rep 2025) | Maps clinical terms to graph entities through UMLS concept identifiers, adds cohort-derived relations (odds ratio above 1.9), builds a patient vector by averaging node embeddings of the patient's disease nodes, and clusters into 7 subgroups. Matches the idea of keeping patient and literature graphs separate and linking by entities. |
| **OAG / LinKG** (KDD 2019) | Entity linking across two large academic graphs: exact-match shortcuts for easy cases, neural models for hard ones, already-linked neighbours to resolve ambiguity. Low relevance; the neighbour-assisted disambiguation idea may help for ambiguous entity names. |
| **CONCH** (Nat Med 2024) | Pathology vision-language model (1.17M image-caption pairs). Candidate third slide encoder; its shared image-text space could give slide-to-concept scores. Gated weights; not benchmarked on bladder. |
| **CausalGame** (2026 preprint) | Benchmark for causal reasoning of LLM agents under selection bias and hidden confounders. Loosely relevant to checking agent-generated hypotheses. |
| **Apollo** (multimodal temporal EHR foundation model, arXiv 2604.18570) | Evaluation recipe is directly reusable: Cox on 50 principal components of frozen embeddings, time-dependent AUC and C-index, age-and-sex baseline, bootstrap intervals, top/bottom quartile risk groups, calibration; retrieval scored by top-5 agreement with a structured cohort; leave-one-token-out and integrated-gradients interpretability. Quantile-bin tokens for numeric values (10 bins, outer bins for extremes) echo the CLEP edge rule. Scale (7.2M patients) and longitudinal data are not available here. Their ablation shows multimodal gain over structured-only of only +0.025 mean AUROC. Data is private; access is case by case with a material transfer agreement. |

## Papers reviewed for the 19 Nov meeting
Multimodal cell foundation models require synergistic integration beyond alignment (Nature Machine Intelligence 2026); APOLLO; CLEP; the atopic dermatitis EHR-to-knowledge-graph paper; OAG; CausalGame (the last five are described above).

## 2026 alignment methods found on 18 Nov (limited supervision)
| Method | Idea | Code | Used here |
|---|---|---|---|
| SOTAlign (ICML 2026) | Few pairs plus unpaired data, optimal transport on frozen encoders | github.com/ExplainableML/SOTAlign | Ported and run (`02_findings.md` M) |
| TEMI (PLOS Comp Bio 2026) | Inexact slide–RNA alignment keeping modality-specific parts | github.com/wangyuanhao/TEMI | Adapted and run |
| Distilled optimal transport (arXiv 2610.12781) | 100 to 500 paired anchors plus unpaired data | No | No |
| Data-efficient H&E–RNA alignment (arXiv 2606.29949) | Light module on frozen slide and RNA foundation models | No | No |
| GROOVE (2026 preprint) | Group-level contrastive, no sample pairs | No | No |
| MUST (CVPR 2026) | Shared and specific subspaces, generates missing modalities | No | No |
| MIST (MICCAI 2026 workshop) | Survival model with slide–genomics alignment | github.com/samiyavuuz/MIST | No |
| CoMM (ICLR 2025) | Fusion targeting information neither modality has alone | github.com/Duplums/CoMM | Ported and run (`02_findings.md` M) |
| ReLATE, SEAL, DoGMA (2026 preprints) | Anchor-based post-hoc alignment; ST-driven fine-tuning with a study-identity adversary; central-dogma multi-omics | – | No |

**Ready-made spaces:** TITAN (slide ↔ pathology text; ships TCGA slide embeddings; not trained on TCGA; gated), TANGLE / TANGLEv2 (slide ↔ bulk RNA; weights released; the pan-cancer version saw TCGA), mSTAR and THREADS (trained on TCGA; cite only). No released model ships a slide ↔ RNA space with TCGA embeddings.

## Papers and tools used earlier
- **SeNMo** multi-omics encoder paper (7-layer MLP; 80,697-dimension input; trained on 10,000+ patients across 33 cancers). **HoneyBee / MINDS** (data and encoding libraries; see gaps in `08_errors_and_lessons.md`). **GatorTron** (clinical language model). **UNI, UNI2-h, CONCH, KEEP, TITAN, SlideChat** (pathology models). **RadImageNet, Merlin, RadCLIP** (CT encoders; RadCLIP's public release is 2D only). **TRIDENT** (slide segmentation and tiling).
- Contrastive and anchored alignment: ImageBind, LanguageBind, BioBridge (knowledge-graph-supervised bridging), TANGLE and THREADS (slide to RNA contrastive; THREADS used 47,171 pairs), CellWhisperer (transcriptome to text). A defensible "less data" claim for anchoring is fewer paired datasets (M-1 vs M(M-1)/2), not fewer samples per pair.
- **Unpaired alignment** (Wasserstein-Procrustes with geometric initialization; arXiv 2610.09411). **Static patient-graph paper** (bioRxiv 2026) behind the graph plan. **The system paper (SAGE)** for the literature graph.
- Site signal in pathology: a study showing foundation models encode the medical centre (linear probes above 80 percent on TCGA; arXiv 2411.05489); a report that stain normalization raises a robustness index by 19.1 percent on average (Nature Communications 2026); an earlier study of TCGA site-specific signatures; a ComBat-on-features study (PMC11470259).
- Modality gap and hubness in joint spaces: modality gap (NeurIPS 2022), QB-Norm, Balance Act, Dual Bank Sinkhorn.
- Public pathology reports for TCGA (OCR text, 9,523 reports, CC BY 4.0, doi 10.17632/hyg5xkznpx.1; code at github.com/jkefeli/tcga-path-reports). 378 of the 411 cohort patients are covered; already tried (see `02_findings.md`, section F).

## Datasets
| Dataset | Status and notes |
|---|---|
| **TCGA-BLCA** (cBioPortal export, GDC, slides, omics) | In use. About 411 patients, 20 hospitals, 457 slides. |
| **External challenge cohort (CHIMERA, task 3)** | 176 public paired cases, one H&E slide, bulk RNA and clinical data per patient; about 512 GB in total on a public bucket; CC-BY-NC-SA with a publication embargo (organizer confirmation pending). Used once for a transfer test; reserved half spent. |
| **Hospital EHR set (MIMIC-IV v3.1, MIMIC-IV-Note v2.2)** | In aggregate: 364,627 patients; 949 bladder-cancer patients, 675 with labs, a discharge summary and a CT report; no omics, no slides. Text and entity side only; discharge summaries leak (timestamps precede the last lab in 75 percent of stays). |
| **Other TCGA cancers or pan-cancer** | Candidate for a larger fusion test (one benchmark pairs slide, RNA and report for 7,675 patients across 32 cancers). Same hospital confound. |
| **Single-center head and neck set (763 patients)** | Candidate for a hospital-free multimodal check: 701 slides, reports, clinical and blood data, 5-year survival and 2-year recurrence tasks. No omics. |
| **MSK-CHORD (24,950 patients)** | Genomics plus text-derived annotations, public on cBioPortal; no slides, no bladder. Possible for time-to-event work with genomics and notes. |
| **CPTAC** | Slides plus proteogenomics for several cancers; a bladder cohort was not confirmed. CPTAC-LUAD used for replication (row below). |
| **TCGA-BLCA frozen top / bottom slides (TS / BS)** | Added 18 Nov. 467 slides (119 GB), Phoenix `TCGA-BLCA/svs_frozen/`; features Phoenix `TCGA-BLCA/svs_frozen_features/` (encoded on ICE). Cut from the frozen piece whose middle was sequenced (J Pathol 2018, PMC6240356). 428 tumour slides used. |
| **CHIMERA task 3, raw-slide coordinates and RNA masks** | Added 18 Nov from the public bucket (`chimera-challenge/v2/`, no VPN): tile coordinates and 169 RNA masks on Phoenix (`chimera_task3`). 163 masks map to task-3 patients. |
| **CGCI-HTMCP-CC (HIV-positive cervical cancer, Uganda)** | Added 18 Nov from the GDC (open). Omics + clinical Phoenix `HTMCP-CC/raw/`; H&E only (211 slides, about 40 GB); features `HTMCP-CC/features_none/`; copies on ICE. About 115 to 123 patients with RNA plus slide or methylation; survival available. |
| **CPTAC-LUAD (lung adenocarcinoma, CPTAC-3)** | Added 18 to 19 Nov. Omics from the GDC (ICE `~/scratch/CPTAC-LUAD/raw`, Phoenix `CPTAC-LUAD/raw`, 12 GB); one primary-tumour slide per patient (229) from the Imaging Data Commons as DICOM via `idc-index`; features ICE `~/scratch/CPTAC-LUAD/features_none`. Slide copies deleted after encoding (originals remain public). |
| **HEST-1k (spatial transcriptomics, v1.3.0)** | Added 18 Nov (gated Hugging Face; access granted to the student). 194 human cancer Visium / Visium HD sections, about 108 GB, ICE `~/scratch/HEST/` (features in `HEST/features`). Spot-level RNA and H&E from the same section. |
| **PTRC-HGSOC (high-grade serous ovarian cancer)** | Added 18 Nov. 348 FFPE H&E slides (129 GB, TCIA via Aspera), Phoenix `PTRC-HGSOC/slides/`; slide sheet `ptrc_slides.csv`; proteome from the Proteomic Data Commons (PDC000360 global proteome, plus PDC000358 and PDC000362, which do not link to the slides; data use agreement accepted by the student) in `PTRC-HGSOC/proteome/`. 158 patients, 174 samples, two slides per sample, three contributing sites. 347 slides encoded 26 Nov (1 corrupt); features ICE `~/scratch/PTRC-HGSOC`; ICE slide copies removed (originals on Phoenix). Used (`02_findings.md` section M). |
| **MTBBench** | LLM tumour-board benchmark (Hugging Face): 32 head-and-neck patients (H&E, immunostains, history, blood, surgery report) and 40 MSK-CHORD patients (timelines, mutations, copy number). Not an alignment cohort; possible agent evaluation. |
| **Other cohorts found on 18 Nov (not used)** | Fudan MIBC (75 patients, WES + CNA, no RNA), MOSAIC-Window (controlled), PLCO bladder pathology (no omics), SurGen (colorectal), CGCI-BLGSP (Burkitt lymphoma, no methylation), lungNENomics (lung neuroendocrine), Google Path Foundation embeddings for IDC slides, HoneyBee per-modality TCGA embeddings (Lab-Rasool/TCGA). Not usable: IMvigor210, Lund / UROSCANSEQ, UROMOL2021, SWOG S1314. |
| **TCGA-KIRC (kidney clear-cell carcinoma)** | Added 25 Nov from the GDC (open). 508 patients: smallest frozen tumour slide each plus RNA, methylation, miRNA, protein, mutations, clinical (4,736 files, 98.7 GB), ICE `~/scratch/TCGA-KIRC/raw`; matrices `matrices/`, features `features_none/`. 493 slides encoded. In use (`02_findings.md` section O). Diagnostic slides not downloaded. |
| **AACR GENIE (bladder)** | About 4,600 bladder tumor samples, genomics only. Possible source of bladder genomic priors for the literature graph. |
| **Lab shared drive** | Pathomics, radiomics, rad-path folders with existing TCGA-BLCA slides; surveyed in September. |
