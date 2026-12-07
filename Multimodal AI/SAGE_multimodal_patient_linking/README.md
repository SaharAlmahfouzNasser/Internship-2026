# Linking multimodal patient data to the SAGE knowledge graph

**Author:** Ting-Ya Chang · **Period:** August – December 2026 · **Status:** linking is built and tested; passing node IDs to SAGE (pinning) is the next step

[SAGE](https://github.com/Emory-Empathathetic-AI-for-Health-Inst/SAGE) is the lab's multi-agent system. It generates biomarker hypotheses by reasoning over a knowledge graph extracted from the biomedical literature. That graph contains no patient data.

This project adds a patient layer. It does three things:
1. represents each patient's multimodal data (RNA, DNA methylation, miRNA, protein, copy number, mutations, pathology slides, CT, clinical text) in one shared space;
2. identifies comparable patients;
3. links each patient's measured features to nodes in SAGE's knowledge graph, so that SAGE's reasoning can start from what was observed in real patients.

This folder contains **all the code written for the project**, including early and abandoned work. It also contains the summary-level results behind every number below, and a catalogue documenting every experiment.

---

## Contents

1. [Main results](#main-results)
2. [How the pipeline works](#how-the-pipeline-works)
3. [Repository layout](#repository-layout)
4. [Where to start reading](#where-to-start-reading)
5. [Setup](#setup)
6. [Data and models](#data-and-models)
7. [Reproducing the main results](#reproducing-the-main-results)
8. [What is not included](#what-is-not-included)
9. [Limitations](#limitations)
10. [Next steps](#next-steps)

---

## Main results

**How the results are evaluated**
- All results are on held-out patients and, where possible, on entire held-out hospitals.
- Each experiment has negative controls: shuffled pairings, random vectors or random neighbours.
- Pass criteria were fixed before each run. The written plans are in [`docs/plans/`](docs/plans).
- **Retrieval** is the share of patients whose own matching sample ranks in the top 5 of 20 candidates. Chance is 25%.
- **Survival** is the gain in C-index over a clinical-only Cox model (age, stage, grade, sex). The gain must also beat an equal number of random features.

**1. Cross-modal alignment works and replicates across cancers.** The task is to rank the patient's own slide in the top 5 of 20 candidates, starting from their molecular profile.

| Cohort | Cancer type | Own slide in top 5 of 20 |
|---|---|---|
| TCGA-BLCA | Bladder | 90% |
| TCGA-KIRC | Kidney | 85% |
| PTRC-HGSOC | Ovary (protein ↔ slide) | 81% |
| CPTAC-LUAD | Lung adenocarcinoma | 80%* |
| TCGA-HNSC | Head and neck | 79% |
| CGCI-HTMCP-CC | Cervix | 72%* |
| GTEx | Normal lung | 67% |
| Shuffled pairs (control) | — | ≈25% |

Held-out hospitals (collection centres for GTEx) unless marked; * = random patient splits.

**2. Tissue matching matters more than the alignment method.** TCGA has two kinds of slide:
- *frozen* slides, cut next to the sequenced tissue;
- *diagnostic* slides, cut from a separate tissue block.

Frozen slides improve retrieval by 11–17 percentage points in all three cancers tested, in 96–100% of evaluation folds:

| Cancer | Frozen slide | Diagnostic slide |
|---|---|---|
| Bladder | 90% | 74% |
| Kidney | 78% | 61% |
| Head and neck | 79% | 68% |

In bladder cancer the gain is not explained by tumour purity or by RNA sequencing plate. None of the alternative alignment methods tested beat plain direct contrastive alignment by the pre-set margin: CCA, TEMI-style, SOTAlign, CoMM, text-anchored, unpaired.

**3. Design choices (TCGA-BLCA).** Each component was chosen by comparing it with alternatives under the same evaluation.

| Component | Options compared | Outcome |
|---|---|---|
| Slide encoder | KEEP, CONCH, UNI, UNI2-h | Within about 3 points of each other; KEEP narrowly highest after tuning, and it carries less hospital signal than UNI and UNI2-h |
| CT encoder | Merlin, RadCLIP, RadImageNet | None kept. In 107 patients they capture sex, age and body habitus, not tumour information |
| Anchor modality | RNA, miRNA, methylation, clinical text | RNA. Tied overall, best for slides; anchoring on text costs about 30–40% |
| Fusion operator | Nine operators | Seven tied within noise (product and Kronecker worse); averaging kept |
| Missing data | Averaging, cross-modal imputation, graph-based and random imputation | Averaging; a slide-only patient keeps 73% of the full signal |

**4. Survival.**
- In bladder cancer, adding the aligned RNA and frozen-slide representation to a clinical Cox model raises the C-index from 0.657 to 0.682. That meets the pre-set criterion.
- Plain concatenation of the same inputs does as well (0.686) and is preferred because it is simpler.
- The gain did not replicate in kidney, lung or cervical cancer.

**5. Patient-similarity graph: informative but not sufficient.**
- Linked patients share tumour features 13% more often than random pairs.
- A graph built from RNA alone does as well.
- Only about 44% of links survive removing 20% of the patients.
- The graph captures RB1, TP53 and BRCA2 mutation, E2F3, MDM2 and MYC amplification, stage and nodal status. It does **not** capture FGFR3 mutation or papillary histology beyond a shuffled control.

**6. Linking patients to SAGE's knowledge graph.**
- The cohort has 16,000 patient-to-feature links, built from measured values (mutations, copy-number changes, clinical findings, cohort extremes).
- 193 of 313 features map to nodes in SAGE's bladder cancer graph.
- All 140 strict mappings passed a blind audit.
- Passing entity names to SAGE as free text resolves only 81% (113/140) to the right node, below the pre-set bar. The errors are silent and land on similar names (for example CDKN1A → CDKN2A). This is why the next step is to pass node IDs directly.
- Projecting patients into the graph's text-embedding space instead cost 9–15% in alignment quality.

The full list of experiments, including the ones that failed, is in **[`docs/EXPERIMENTS.md`](docs/EXPERIMENTS.md)**.

---

## How the pipeline works

```
 RNA ─┐
 methylation ─┤                    ┌─► patient vector (average of available modalities)
 miRNA ─┤  1. ENCODE   2. ALIGN    │
 protein ─┤  (KEEP for  (linear     ├─► patient-similarity graph (optional)
 slide ─┘   slides,     contrastive │
            PCA-64 for  heads, RNA  │   4. LINK
            omics)      as anchor,  └─► measured features ──► SAGE knowledge-graph node IDs
                        hospital                                   │
                        centering)  3. FUSE                        ▼
                                                          5. PIN (next step): give SAGE the IDs
```

1. **Encode.** Slides are encoded with the KEEP pathology model (20x, 256-pixel tiles, mean pooling). Each omics modality is reduced to 64 principal components.
2. **Align.** A linear contrastive head per modality maps everything into a shared 64-dimensional space, anchored on RNA, with per-hospital centering.
3. **Fuse.** A patient's vector is the average of the modality vectors they have. Missing modalities are not imputed.
4. **Link.** Each patient is linked to measured features: mutations in 23 genes, strong copy-number changes in 7 genes, clinical findings, and values in the top or bottom 5% of the cohort. Each feature is mapped to a node ID in SAGE's graph, and the mapping is audited.
5. **Pin** (proposed, not in this folder). Hand SAGE the node IDs directly instead of free text.

---

## Repository layout

```
SAGE_multimodal_patient_linking/
├── README.md               this file
├── docs/
│   ├── EXPERIMENTS.md      catalogue of every experiment: question, result, status, code, results
│   ├── plans/              written plans with pass rules, fixed before each run (runs 11–28)
│   └── project_record/     working record: timeline, findings, notebook index, glossary,
│                           lessons learned, per-notebook results log, concept Q&A, runbook
├── early_exploration_aug/  August data survey and smoke tests
├── pipeline_ice/           first pipeline on PACE-ICE (notebooks 01–11; superseded)
├── pipeline_phoenix/       main pipeline: notebooks 00–21b, run scripts run1–run28,
│                           shared helper modules, Slurm job files (flat on purpose, see below)
├── cluster_scripts/ice/    GPU helper scripts used on PACE-ICE (segmentation, encoding, hand-over)
├── data_download/         scripts that fetched raw TCGA-BLCA, CPTAC-LUAD and PTRC-HGSOC data
├── data_export/           scripts that built the patient table and modality blocks for survival analysis
├── env/                    exported conda environments + pip freezes for every environment used
└── results/                summary-level results (fold tables, summaries, verdicts, figures)
```

**Why `pipeline_phoenix/` is one flat folder.** The notebooks and run scripts import the helper modules from their own folder (`import alignment_utils`, `import crosscohort_utils`, …). Keeping the folder exactly as it ran means the code works without any changes to its imports.

**Main helper modules** (in `pipeline_phoenix/`):

| Module | Purpose |
|---|---|
| `alignment_utils.py`, `tuning_utils.py` | contrastive heads, retrieval metrics, train/test splits |
| `joint_space_utils.py` | shared space with an RNA hub; projection into the BGE text space |
| `crosscohort_utils.py` | shared recipe for all cross-cohort runs (centering, splits, PCA, direct / CCA / shuffled, pass rule) |
| `omics_loaders.py`, `htmcp_loaders.py`, `kirc_loaders.py` | loaders for cBioPortal and GDC-format omics |
| `wsi_utils.py`, `encode_slides.py`, `trident_run.py` | slide tiling (TRIDENT) and encoding with UNI, UNI2-h, CONCH and KEEP |
| `graph_diag_utils.py`, `neighbor_utils.py` | patient-graph construction and diagnostics |
| `survival_utils.py`, `fusion_lib.py` | Cox models, C-index, fusion operators |
| `site_signal_utils.py`, `stain_utils.py`, `adversarial_utils.py` | hospital/scanner signal tests, stain normalization, adversarial site head |
| `safe_io.py` | atomic cache writes, so a crashed job never leaves a half-written result |

**Results naming.** `results/<name>/` matches the folder the code wrote to:
- `results/run11/` … `results/run28/` are runs 11–28;
- `results/runs_nov25/` holds runs 1, 4, 4c and 7–10;
- `results/kirc_k1/` is the kidney frozen-slide check;
- `results/crosscohort/` holds the cross-cohort checks (CPTAC-LUAD, HTMCP, HEST, plate control, CoMM, alternative aligners);
- the other folders are the notebook results, named by topic.

---

## Where to start reading

1. This README, then **[`docs/EXPERIMENTS.md`](docs/EXPERIMENTS.md)**: every experiment in order, with its status (kept, failed, abandoned, superseded).
2. [`docs/project_record/01_timeline.md`](docs/project_record/01_timeline.md): what was done when, and why the direction changed.
3. [`docs/project_record/02_findings.md`](docs/project_record/02_findings.md): results by theme, with numbers and caveats.
4. [`docs/project_record/07_methods_glossary.md`](docs/project_record/07_methods_glossary.md) and [`11_concept_review_qa.md`](docs/project_record/11_concept_review_qa.md): plain-language explanations of the methods (survival basics, contrastive alignment, CCA, site effects, …).
5. [`docs/project_record/08_errors_and_lessons.md`](docs/project_record/08_errors_and_lessons.md): mistakes found along the way and how they were fixed.

The project record is a working log written during the project. It quotes some numbers that were later corrected; where it disagrees with `docs/EXPERIMENTS.md` or the result files, the result files are right.

---

## Setup

The work ran on Georgia Tech's PACE clusters: PACE-Phoenix for most of it, PACE-ICE for the GPU work from mid-November on. It used Slurm, Python 3.10–3.12 and PyTorch with CUDA.

1. **Environments.** Recreate the one you need from [`env/`](env):
   - `phoenix_sage.yml`: main analysis and encoding environment;
   - `ice_stain_enc.yml` / `ice_stain_enc_v100.yml`: GPU encoding on ICE (the second is for V100 GPUs);
   - `ice_idc.yml`: CPTAC-LUAD DICOM download;
   - `ice_sage_agents.yml`: running SAGE itself for the resolver tests;
   - `env/ice_first_pipeline/`: the superseded first pipeline.

   Each `.yml` holds the conda packages. The matching `*_pip_freeze.txt` is the full `pip freeze` of the same environment, a reference for exact versions when something does not install cleanly. For example:
   ```bash
   conda env create -f env/phoenix_sage.yml
   conda activate sage
   ```
   The exports are exact snapshots. Some packages, such as CUDA builds of torch, may need adjusting for a different machine.
2. **Paths.** Personal cluster paths were replaced with placeholders. Point them at your own storage before running:
   ```bash
   grep -rl "/path/to/scratch" pipeline_phoenix cluster_scripts | xargs sed -i 's#/path/to/scratch#/your/scratch/dir#g'
   ```
   The cross-cohort scripts read input locations from environment variables instead, such as `SAGE_TCGA`, `SAGE_TCGA_WSI`, `SAGE_KIRC`, `SAGE_CPTAC`, `SAGE_HTMCP` and `SAGE_PTRC`. Search a script for `os.environ` to see which ones it needs. Set `HF_HOME` to choose where model weights are cached.
3. **Slurm.** Job files use `<charge-account>` and `<user>` placeholders; replace them with your own allocation.
4. **Gated models and API keys.** UNI, UNI2-h, CONCH, KEEP and GatorTron need access approval on Hugging Face. One script calls an LLM API: `report_extraction.py`, which extracts closed-vocabulary answers from pathology reports. It reads the key from an environment variable that is never committed. Running SAGE itself needs SAGE's own setup; see the SAGE repository.

---

## Data and models

**No patient data is stored in this repository.** All cohorts are public or open-access. Download them from their sources:

| Data | Source | Used for |
|---|---|---|
| TCGA-BLCA clinical and omics | cBioPortal study `blca_tcga_pub_2017` | main cohort |
| TCGA-BLCA / KIRC / HNSC slides and omics | NCI Genomic Data Commons | main cohort, kidney and head-and-neck replication |
| TCGA-BLCA CT | NCI Imaging Data Commons | CT encoders |
| CPTAC-LUAD slides and omics | Imaging Data Commons (slides), Genomic Data Commons | lung replication |
| CGCI-HTMCP-CC | Genomic Data Commons | cervix replication |
| PTRC-HGSOC | Proteomic Data Commons (PDC000360), slides from TCIA | ovary (protein ↔ slide) replication |
| GTEx lung | GTEx portal | normal-tissue replication |
| HEST-1k | Hugging Face (`MahmoodLab/hest`) | spatial region test |
| CHIMERA (task 3) | challenge public bucket | external bladder cohort |
| SAGE bladder knowledge graph | SAGE repository (`bladder_cancer_kg_latest.graphml`) | feature-to-node mapping |

**Models used:** KEEP, CONCH, UNI and UNI2-h (pathology), Merlin, RadCLIP and RadImageNet (CT), GatorTron and BGE-large (text), SeNMo (early omics test).

Full references and how each dataset was used: [`docs/project_record/06_references_datasets.md`](docs/project_record/06_references_datasets.md).

---

## Reproducing the main results

Run order for the main pipeline (all in `pipeline_phoenix/`):

| Step | Code | Output |
|---|---|---|
| Cohort table | `00_data_setup.ipynb` | per-patient modality flags |
| Slide encoding | `01_wsi_encoding.ipynb`, `encode_slides.py` + `encode_slides.sbatch` | slide embeddings (UNI, UNI2-h, CONCH, KEEP) |
| Alignment choices | `02`–`04` notebooks | encoder, PCA size, centering |
| Shared space | `07_joint_space_bge.ipynb`, `joint_space_utils.py` | RNA-hub shared space |
| Frozen-slide shared space and controls | `run1_frozen_shared.py`, `run4_controls.py`, `run9_reference.py` | `results/runs_nov25/` |
| Replication in other cohorts | `run15_kirc_dx.py`, `run16_gtex.py`, `run25_hnsc_dx.py`, `cptac_replication.py`, `htmcp_replication.py`, `ptrc_replication.py` | `results/run15`, `run16`, `run25`, `crosscohort/`, `ptrc/` |
| Survival | `run11_text_fusion.py` | `results/run11/` |
| Patient graph | `run20_patient_graph.py`, `run27_partA.py` | `results/run20/`, `results/run27/` |
| Patient → feature links | `run21_entity_link.py` | `results/run21/` |
| Feature → SAGE node IDs, audit | `run22_kg_mapping.py`, `run22_score_audit.py` | `results/run22/kg_map_blca_v1.1_20261128/` |
| SAGE resolver round trip | `run23_resolver_roundtrip.py`, `run23_score.py` | `results/run23/resolver_rt_blca_v1_20261128/` |

Each run script has a matching `.sbatch` job file. Most runs also have a written plan in `docs/plans/` and a README in their `results/` folder.

---

## What is not included

- **Data, embeddings and model weights.** These are too large and governed by each dataset's terms. Per-patient outputs (per-patient scores, patient lists, the patient graph file, per-patient LLM extractions) are also left out. Only summary-level results are published.
- **The pinning experiment** (passing node IDs to SAGE directly). It has not yet been presented to the team and will be added once reviewed.
- **Personal helper scripts** for moving files between the clusters and a laptop.

---

## Limitations

- **Survival:** the aligned representation does not beat simple concatenation and is not reliably better than RNA alone.
- **Generalization:** models do not transfer well between cohorts. A TCGA-trained model reaches 55% on the external CHIMERA bladder cohort, against 64% for a model trained on CHIMERA itself. One space per cohort is recommended.
- **Slide-only patients:** without molecular data, slides predict mutations and copy-number changes only marginally above chance (mean AUC 0.54).
- **Coverage:** 38% of features (120 of 313) have no mapped node, and only one patient in five receives a neighbourhood summary.
- **Scope:** the patient-to-graph link is built and audited for bladder cancer only, and SAGE has not yet been evaluated with patient data.

---

## Next steps

1. **Pinning.** Compare SAGE with pinned node IDs against unmodified SAGE, rated blind.
2. **Mapping coverage.** Add a staged matching procedure (modelled on OAG/LinKG) for the 38% of features that have no node yet.
3. **Comparison patients.** Test whether giving SAGE comparable patients (by explicit filters, graph neighbours, or random as control) improves its hypotheses.
4. **Known-answer validation.** Check the end-to-end pipeline on a well-established hypothesis.
5. Repeat the tissue-matching checks in kidney and head-and-neck, finish the cross-cohort evaluation, and apply the linking steps to new lab datasets.
