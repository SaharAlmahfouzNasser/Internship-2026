# Linking multimodal patient data to the SAGE knowledge graph

This project aims to integrate multimodal patient data so that [SAGE](https://github.com/Emory-Empathathetic-AI-for-Health-Inst/SAGE) can generate hypotheses conditioned on a targeted patient cohort, grounded in what was measured in those patients rather than only in what the literature reports. Using TCGA bladder cancer (TCGA-BLCA) as the main cohort, it:
1. represents each patient's data (RNA, DNA methylation, miRNA, protein, copy number, mutations, pathology slides, CT, clinical text) in one shared space, and tests whether this holds in six other cohorts;
2. identifies comparable patients through a patient-similarity graph;
3. links each patient's measured features (mutations, copy-number changes, clinical findings) to node IDs in SAGE's knowledge graph, so that a cohort can be handed to SAGE as a set of graph nodes it already knows.

This folder contains:
- all code written for the project from August to December 2026, including early and abandoned approaches;
- scripts that download the public data and export the patient tables, plus the environment files for every environment used;
- the written plans, with pass criteria fixed before each run;
- the summary-level results and figures behind every number below;
- a catalogue of every experiment ([`docs/EXPERIMENTS.md`](docs/EXPERIMENTS.md)) and the working project record.

Patient data, embeddings and model weights are not included (see [What is not included](#what-is-not-included)).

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

**Cohorts.** The main cohort is TCGA-BLCA (bladder urothelial carcinoma; 411 patients with clinical data). Nearly all have RNA expression, DNA methylation, miRNA, copy number and mutation data; 385 have pathology slides, 343 have protein (RPPA) data and 107 have CT imaging; 312 have every omics modality and slides. Generalization was tested in TCGA-KIRC (kidney), TCGA-HNSC (head and neck), CPTAC-LUAD (lung), CGCI-HTMCP-CC (cervix), PTRC-HGSOC (ovary), GTEx (normal lung), HEST-1k (spatial transcriptomics) and CHIMERA (an external bladder cohort).

**How the results are evaluated**
- All results are on held-out patients and, where possible, on entire held-out hospitals.
- Each experiment has negative controls: shuffled pairings, random vectors or random neighbours.
- Pass criteria were fixed before each run; the written plans are in [`docs/plans/`](docs/plans). From late November, plans were also reviewed before running by three independent AI-agent reviewers, with changes adopted by majority.
- **Retrieval** is the share of patients whose own matching sample ranks in the top 5 of 20 candidates. Chance is 25%.
- **Survival** is the gain in C-index over a clinical-only Cox model (age, stage, grade, sex). The gain must also beat an equal number of random features.

### 1. Cross-modal alignment works and replicates across cancers

Starting from a patient's molecular profile, their own slide (for ovary, the slide matched to their protein profile) ranks in the top 5 of 20 candidates for 90% of bladder cancer patients at hospitals unseen in training. The result replicates in six more datasets covering five cancer types and normal lung. In bladder cancer, omics-to-omics pairs (for example RNA and methylation) come close to the maximum possible score.

![Slide retrieval by cohort](docs/figures/fig1_retrieval_by_cohort.png)

<details><summary>Table view</summary>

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

All available patients per cohort. Held-out hospitals (collection centres for GTEx) unless marked; * = random patient splits.
</details>

### 2. Tissue matching matters more than the alignment method

TCGA has two kinds of slide: *frozen* slides, cut next to the sequenced tissue, and *diagnostic* slides, cut from a separate tissue block. Holding the patients and RNA fixed and changing only the slide isolates the effect of tissue matching. Frozen slides improve retrieval by 11–17 percentage points in all three cancers tested, in 96–100% of evaluation folds.

![Frozen vs diagnostic slides](docs/figures/fig2_frozen_vs_diagnostic.png)

<details><summary>Table view</summary>

| Cancer | Frozen slide | Diagnostic slide |
|---|---|---|
| Bladder | 90% | 74% |
| Kidney | 78% | 61% |
| Head and neck | 79% | 68% |

Held-out hospitals, patients with both slide types. Kidney uses 249 of the 493 patients in the table above, hence its lower value.
</details>

- In bladder cancer the gain is not explained by tumour purity or RNA sequencing plate. These checks have not yet been repeated in kidney or head and neck.
- Scoring a single patient is weaker: choosing between a patient's frozen and diagnostic slide is correct for 68% of bladder and 63% of kidney patients (chance 50%). That meets the pre-set bar but is too weak for individual decisions, so whether a slide matches the sequenced tissue should be read from sample metadata, not inferred.
- None of the alternative alignment methods beat plain direct contrastive alignment by the pre-set margin (see the next table).

### 3. Design choices (TCGA-BLCA)

Each component was chosen by comparing it with alternatives under the same evaluation.

| Component | Options compared | Outcome |
|---|---|---|
| Slide encoder | KEEP, CONCH, UNI, UNI2-h | Within about 3 points of each other; KEEP narrowly highest after tuning, and it carries less hospital signal than UNI and UNI2-h |
| CT encoder | Merlin, RadCLIP, RadImageNet | None kept. In 107 patients they capture sex, age and body habitus, not tumour information |
| Alignment method | Direct contrastive, CCA, TEMI-style, SOTAlign, CoMM, text-anchored, and others | Direct contrastive kept; CCA and TEMI-style equivalent, the others lower |
| Anchor modality | RNA, miRNA, methylation, clinical text | RNA. Tied overall, best for slides; anchoring on text costs about 30–40% |
| Fusion operator | Nine operators (averaging, gating, concatenation, attention, and others) | Seven tied within noise (product and Kronecker worse); averaging kept |
| Missing data | Averaging, cross-modal imputation, graph-based and random imputation | Averaging; a slide-only patient keeps 73% of the full signal |

### 4. Survival

- In bladder cancer, adding the aligned RNA and frozen-slide representation to a clinical Cox model raises the C-index from 0.657 to 0.682, meeting the pre-set criterion.
- Plain concatenation of the same inputs does as well (0.686) and is preferred under the pre-set simplicity rule.
- The gain did not replicate in kidney, lung or cervical cancer.

The aligned space is therefore most useful for retrieval and for handling missing data, not for prognosis.

### 5. One space across cohorts (preliminary)

- A model trained on three cohorts and applied to a fourth loses much of its retrieval: for kidney, 50% (40% without per-cohort standardization) against 88% for a model trained within kidney.
- Patients' nearest neighbours come from their own cohort 91% of the time (chance 30%).
- On the external CHIMERA bladder cohort, a TCGA-trained model reaches 55%, against 64% for a model trained on CHIMERA itself.

The current recommendation is one space per cohort, with cross-cohort comparison through shared measured features.

### 6. Patient-similarity graph: informative but not sufficient

Patients are linked when the cosine similarity of their vectors is at least 0.409 (chosen to give 10 links on average), with up to two nearest-neighbour links added so no patient is isolated. This gives 2,057 links among 411 patients (median 9 per patient). The table shows how often linked pairs share tumour features that were not used to build the vectors.

| Pair type | Average | Copy number | Mutation | Clinical |
|---|---|---|---|---|
| Linked pairs | +13% | +30% | +3% | +6% |
| Unlinked pairs | −10% | −15% | −12% | −3% |
| Linked from RNA alone | +11% | +28% | +4% | +3% |
| Control (space trained on shuffled pairs) | +1% | +4% | −1% | 0% |

Rate at which both patients carry a feature, relative to random pairs (held-out hospitals). Clinical = stage III–IV, T3–4, positive nodes, papillary histology.

![Feature sharing by pair similarity](results/run27/A2/A1_lift_by_cosine.png)

- Compared with a space trained on shuffled pairs, neighbourhoods capture RB1, TP53 and BRCA2 mutation, E2F3, MDM2 and MYC amplification, stage and nodal status (for example held-out AUC 0.82 for RB1 and 0.76 for E2F3; chance 0.50). They do **not** capture FGFR3 mutation or papillary histology beyond the shuffled control, and age and survival are not shared.
- Neighbourhood summaries ("patients like this one often carry X") are correct 63% of the time, against a base rate of 18% and 8% with random neighbours, but only one patient in five (78 of 411) receives one.
- Neighbourhoods survive retraining with a new random seed (89% of each patient's 10 nearest neighbours unchanged) but not changes to the cohort: after removing 20% of patients, about 44% of links persist.
- Kidney and lung show the same pattern: links carry biological signal but are never significantly better than an RNA-only graph. In cervical cancer the links carry no measurable signal.

A drawing of the whole graph, coloured by stage, histology, mutations and hospital, is in [`results/run27/A2/A2_graph_traits_forcelayout.png`](results/run27/A2/A2_graph_traits_forcelayout.png). Because neighbour lists depend on cohort composition, the graph is kept as an optional component, not as SAGE's main patient input.

### 7. Linking patients to SAGE's knowledge graph

- **Why explicit features.** SAGE's graph is indexed by text embeddings of node names. Projecting patient vectors into that text space cost 9–15% in alignment quality (and about 30–40% with text as the anchor), because TCGA's clinical text carries little molecular information. Patients are therefore linked through measured features.
- **Patient → feature.** Each patient is linked to mutations (23 genes), strong copy-number changes (7 genes), clinical findings (papillary histology, stage III–IV, T3–4, positive nodes), and values in the top or bottom 5% of the cohort for selected genes, all protein antibodies and the 50 most variable miRNAs (adapted from CLEP, *Bioinformatics* 2021). This gives 16,000 links (median 34 per patient). The links come from measured values, not the embedding, so they are stable by construction.
- **Feature → SAGE node.** Features are mapped to node IDs in SAGE's bladder graph (`bladder_cancer_kg_latest.graphml`, 41,053 nodes) by exact names and aliases, then relation and related-concept nodes, each labelled by match tier. 193 of 313 features (62%) are mapped, including 40 of 43 genes. A blind audit failed on the first version and passed after rule corrections; all 140 strict (same-entity) mappings were rated correct. About 15% of the unmapped features have a matching node under different wording.
- **Free-text lookup.** SAGE resolves keywords to nodes by embedding similarity. Passing entity names as free text resolves only 81% (113 of 140) to the right node, below the pre-set bar (lower 95% bound of at least 90%). The errors are silent and land on similar names (for example CDKN1A → CDKN2A). This is why the next step is to pass node IDs directly.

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
│   ├── figures/            README figures and the script that draws them (make_figs.py)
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

1. This README, then **[`docs/EXPERIMENTS.md`](docs/EXPERIMENTS.md)**: every experiment in order, with its status (pass, fail, negative result, exploratory, superseded).
2. [`docs/project_record/01_timeline.md`](docs/project_record/01_timeline.md): what was done when, and why the direction changed.
3. [`docs/project_record/02_findings.md`](docs/project_record/02_findings.md): results by theme, with numbers and caveats.
4. [`docs/project_record/07_methods_glossary.md`](docs/project_record/07_methods_glossary.md) and [`11_concept_review_qa.md`](docs/project_record/11_concept_review_qa.md): plain-language explanations of the methods (survival basics, contrastive alignment, CCA, site effects, …).
5. [`docs/project_record/08_errors_and_lessons.md`](docs/project_record/08_errors_and_lessons.md): mistakes found along the way and how they were fixed.

The project record is a working log written during the project. It quotes some numbers that were later corrected; where it disagrees with `docs/EXPERIMENTS.md` or the result files, the result files are right.

---

## Setup

The work ran on Georgia Tech's PACE clusters with Slurm: PACE-ICE for the first pipeline (September) and for GPU work from mid-November, and PACE-Phoenix for everything else. Python 3.10–3.12, PyTorch with CUDA.

1. **Environments.** Recreate the one you need from [`env/`](env):
   - `phoenix_sage.yml`: main analysis and encoding environment (Python 3.10);
   - `ice_stain_enc.yml` / `ice_stain_enc_v100.yml`: GPU encoding on ICE (the second is for V100 GPUs);
   - `ice_idc.yml`: slide download from the Imaging Data Commons (CPTAC-LUAD);
   - `ice_sage_agents.yml`: running SAGE itself for the resolver tests;
   - `env/ice_first_pipeline/`: the superseded first pipeline.

   Each `.yml` lists the conda and pip packages. The matching `*_pip_freeze.txt` is the full `pip freeze` of the same environment, for checking exact versions. For the main environment:
   ```bash
   conda env create -f env/phoenix_sage.yml
   conda activate sage
   pip install git+https://github.com/Mahmoodlab/CONCH.git
   git clone https://github.com/mahmoodlab/TRIDENT.git && pip install -e TRIDENT
   ```
   CONCH and TRIDENT are installed from GitHub; the exact commits used are in `env/phoenix_sage_pip_freeze.txt`. The exports are snapshots of the cluster environments, so CUDA-specific packages may need adjusting on another machine.
2. **Paths.** Personal paths were replaced with four placeholders: `/path/to/scratch` (Phoenix scratch), `/path/to/home` (Phoenix home), `/path/to/ice_scratch` and `/path/to/ice_home` (ICE). Replace them with your own locations, for example on Linux:
   ```bash
   grep -rl "/path/to/scratch" . | xargs sed -i 's#/path/to/scratch#/your/scratch/dir#g'
   ```
   Many run scripts instead default to folders under `~/scratch/` and accept environment variables that override them, such as `SAGE_TCGA`, `SAGE_TCGA_WSI`, `SAGE_TCGA_MIRNA`, `SAGE_FROZEN`, `SAGE_TEXT`, `SAGE_KIRC`, `SAGE_HNSC`, `SAGE_CPTAC`, `SAGE_HTMCP` and `SAGE_PTRC`. Search a script for `os.environ` to see which it reads. Set `HF_HOME` to choose where model weights are cached.
3. **Slurm.** Job files use a `<charge-account>` placeholder; replace it with your own allocation and adjust partitions and GPU types to your cluster. Scripts that copy data between the two clusters use `<user>` for the login name.
4. **Model access and API keys.** UNI, UNI2-h and CONCH (and the HEST-1k dataset) require accepting their terms on Hugging Face, then logging in with `huggingface-cli login`. KEEP, GatorTron and BGE-large are openly available. One script calls an LLM API: `report_extraction.py`, which extracts closed-vocabulary answers from pathology reports with the Anthropic API and reads the key from the `ANTHROPIC_API_KEY` environment variable. Running SAGE itself needs SAGE's own setup; see the SAGE repository.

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
- **Personal helper scripts** for moving files between the clusters and a laptop.

---

## Limitations

- **Survival:** the aligned representation does not beat simple concatenation and is not reliably better than RNA alone.
- **Generalization:** models do not transfer well between cohorts; on the external CHIMERA bladder cohort a TCGA-trained model reaches 55%, against 64% for a cohort-specific model.
- **Slide-only patients:** without molecular data, slides predict mutations and copy-number changes only marginally above chance (mean AUC 0.54; chance 0.50).
- **Coverage:** 38% of features (120 of 313) have no mapped node, and only one patient in five receives a neighbourhood summary.
- **Scope:** the patient-to-graph link is built and audited for bladder cancer only, and SAGE has not yet been evaluated with patient data. The planned SAGE evaluations rely on automated reviewers, so a human review of a sample of hypotheses is part of the plan.

---

## Next steps

The proposed way to give SAGE patient data: measured features as the main input, passed as node IDs; comparison patients chosen by explicit filters (for example "FGFR3-mutant, stage III–IV"); the embedding graph as an optional extension; and one representation space per cohort.

1. **Pinning.** Run SAGE unmodified and with node IDs passed directly, with prompts and models unchanged, on a fixed set of bladder cancer entities, and rate the outputs blind.
2. **Mapping coverage.** Add a staged matching procedure (modelled on OAG/LinKG) for the 38% of features with no node yet, under the same blind audit.
3. **Comparison patients.** Generate hypotheses for 60 bladder cancer patients under four conditions (own features only; plus patients sharing the queried feature; plus 20 graph neighbours; plus the same number of random patients) and compare them blind.
4. **Known-answer validation.** Run the end-to-end pipeline on a well-established hypothesis and check that SAGE retrieves the right patients and reaches the known conclusion.
5. **Further checks.** Tune the similarity cutoff against SAGE performance, repeat the tissue-matching checks in kidney and head and neck, finish the cross-cohort evaluation, apply the linking steps to new lab datasets, and add human review of a sample of generated hypotheses.
