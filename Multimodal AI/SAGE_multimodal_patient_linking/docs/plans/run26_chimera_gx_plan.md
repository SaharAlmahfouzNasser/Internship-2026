# Run 26: CHIMERA bladder tests and the four-cohort patient graph (plan and rules)

Written 2026-11-30, before any CHIMERA score is computed with the new features. Three judges review it; changes adopted where at least two agree; the final rules go in "Final version" at the end.

**Sign-off:** CHIMERA is reserved for generalization. The user asked on Nov 30 to continue "the bladder TCGA↔CHIMERA tests" after the re-encode. An earlier transfer test used CHIMERA with a different slide pipeline, so CHIMERA is not untouched, and every CHIMERA result here is labelled a replication or exploratory, never a first confirmation.

## Data
- **CHIMERA task 3** (Phoenix `~/scratch/chimera_task3`): high-risk non-muscle-invasive bladder cancer (T1 high grade, BCG cohort).
  - **Patients:** 176 patients (3A 126, 3B 50).
  - **Slides:** one FFPE H&E per patient, re-encoded Nov 28 with our pipeline (TRIDENT hest, 20x/256 px, UNI + KEEP). 173 slides have features; 3 have no tissue patches.
  - **RNA:** one bulk profile per patient (19,359 genes, log scale).
  - **RNA-region masks** for 169 slides, full resolution.
  - **Tissue masks.**
  - **Clinical:** stage, grade, BRS subtype, progression.
  - **No tumour annotation.**
- **TCGA-BLCA:** muscle-invasive. 380+ patients with frozen and diagnostic (FFPE) slides, RNA (GDC STAR TPM), hospitals.
- **Four-cohort space (runs 17 and 19):** TCGA-BLCA, TCGA-KIRC, CPTAC-LUAD, HTMCP-CC (slide, gene, miRNA). Hospital-level standardization inside each cohort.

## Part A: TCGA → CHIMERA, same cancer (tracker items 7 and 17)
Question: does a gene↔slide space trained on TCGA bladder carry over to an independent bladder cohort with a different stage, hospital and lab?
- **Train:** on all TCGA-BLCA patients with a diagnostic slide.
  - Diagnostic is the primary arm because CHIMERA slides are FFPE; frozen is secondary.
  - KEEP backbone, PCA 64, direct contrastive, 5 training seeds.
- **Genes:** protein-coding genes shared by both cohorts, z-scored per cohort (run 17 H1). Slides: centered per cohort.
- **Test:** cross-modal retrieval in CHIMERA (173 patients), gene→slide and slide→gene, top-5 at pool 20 (random pools, 200 draws) and over the whole cohort. Lift = hit rate / chance.
- **A1 (replication rule):** mean lift at pool 20 ≥ 1.5, with patient-bootstrap lower bound > 1.0, **and** above the shuffled-pair space (TCGA pairs permuted, same training).
- **Reported:**
  - within-CHIMERA cross-validated retrieval (5 folds x 5 seeds), the ceiling for this cohort;
  - TCGA-BLCA within-cohort retrieval subsampled to n = 173, for the cohort comparison. This is descriptive: the two cohorts differ in stage (muscle-invasive vs T1), so a difference cannot be attributed to the cohort alone.
  - transfer lift by CHIMERA 3A vs 3B, and by BRS subtype.

## Part B: CHIMERA region test (confidence score, run 18 style; tracker item 16)
- **Score:** the Part A space (trained on TCGA only). For each CHIMERA patient, two slide vectors from the same slide, each the mean of the same number of tiles (10 draws):
  - **inside** the RNA-region mask;
  - **tissue outside** it (tissue mask, more than 2 tiles away from the RNA region).
- z(arm) = similarity(own RNA, own vector of that arm), z-scored against the same RNA's similarity to the other patients' vectors of the same arm.
- **Primary:** share of patients with z(inside) > z(outside) (paired AUC), with a patient bootstrap.
- **Pre-registered limit (confidence plan, Test B):** without a tumour annotation the region claim is **inconclusive**. Inside vs outside may only show tumour vs non-tumour tissue. So Part B is reported as descriptive, with no pass/fail on region. No tumour label is built from the same UNI or KEEP features.
- **Reported:**
  - the paired AUC with its interval;
  - mean tile counts inside vs outside;
  - patients whose RNA region covers more than 80% of the tissue (no outside arm) are listed and excluded.

## Part C: four-cohort patient graph (G-X; tracker item 22)
- **Build:** as run 20.
  - Gene hub; spokes slide and miRNA (run 19 setting; methylation and protein left out because platforms differ).
  - Hospital-level standardization inside each cohort.
  - Patient vector = mean of present modality unit vectors, re-normalized.
  - Edges: one global cosine threshold for average degree 10, plus a forced nearest neighbour.
  - 5 training seeds, averaged.
  - Release files as run 20, version tag `gx_v1`.
- **Validation (held-out folds; patients held out within each cohort):**
  - **GX1 biology:** neighbour agreement on the three run 17 marker scores (immune/stromal, proliferation, EMT), within each cohort. Mean AUC above the shuffled-pair space (interval of the difference above 0) in at least 3 of 4 cohorts.
  - **GX2 hospital:** same-hospital neighbour ratio ≤ 1.5 within each cohort.
  - **GX3 stability:** neighbour overlap between two training seeds ≥ 0.5.
  - **GX4 not worse than raw features:** lower bound of (aligned minus raw-feature graph) marker AUC > −0.02, pooled over cohorts.
- **Reported:** share of cross-cohort edges, and whether cross-cohort edges join patients with similar marker states (the run 17 agreement metric); degree by cohort; hubness.
- **CHIMERA projection (exploratory, generalization):**
  - CHIMERA patients (slide + gene) are embedded with the G-X heads trained without CHIMERA.
  - Reported: the share of their 10 nearest neighbours that are TCGA-BLCA, against the share expected from cohort sizes; marker agreement with those neighbours.
  - Not ruled.

## Cost and compute
- CHIMERA tile-level work (Part B vectors, pooled slide vectors) runs on Phoenix in the `sage` env. Only small per-patient vectors move to ICE, through the Mac.
- Parts A and C: ICE CPU, reusing the run 17/19 loaders.
- No downloads.
- Smoke test first; results saved with `safe_io`.

## Release
`phoenix_results/run26/` (A and B) and `phoenix_results/run26/gx_v1/` (C), each with a README.

## Final version (after the judges, Nov 30; supersedes the draft above)
Verdicts:
- **Part A:** run with changes (A, B, C).
- **Part B:** run with changes (B, C; A: do not run as written).
- **Part C:** deferred (A: "push back behind A if nobody needs it"; C: "do not run now"; B: run with changes). SAGE has only a bladder literature graph, so no SAGE flow uses G-X yet.

Adopted where at least two agreed.

**Order:** A → B → (C deferred). The CHIMERA projection into G-X is dropped (A, C).

### Part A, final rules
- **Settings fixed from TCGA only, before CHIMERA is touched (A, B, C).**
  - KEEP backbone.
  - Genes: protein-coding genes shared by both cohorts, then the top 2,000 by TCGA variance.
  - PCA fitted on TCGA only. TCGA centred by hospital (run 17 practice).
  - Direct contrastive, 5 training seeds.
  - The settings and a hash of the script are written to `lock.json` before the first CHIMERA score. No change after any CHIMERA score is seen.
- **CHIMERA centring within 3A and within 3B (A, B):** the two were sequenced with different protocols (`chimera_utils.harmonize`, `tgt_groups`). This is transductive (uses group labels only) and said so.
- **Pre-step, reported (A, fact-finding):** CHIMERA RNA units, gene-ID type, overlap count, per-sample distributions.
- **One primary (A, B):** diagnostic-slide training arm; both directions averaged; top-5 at pool 20.
- **The primary is a paired contrast with the earlier result (B, C).** On the same CHIMERA patients and the same saved pools, with the same fixed TCGA training:
  - (a) the old CHIMERA-shipped UNI features;
  - (b) the new UNI;
  - (c) the new KEEP.

  Primary contrast: (c) − (a), paired patient bootstrap. The earlier transfer lifts are stated for reference: development half 3.12, reserved half 1.83 (shuffled control 0.83), all patients about 2.5, and 2.68 at pool 76.
- **Absolute floor (B; reported, not the main claim):** lift ≥ 2.0 with lower bound > 1.5.
- **Unit and pools (A, B).**
  - For each query, 19 distractors are drawn 200 times from the other patients with one seed, and the draws are saved.
  - The per-patient hit rate is averaged over the 200 pools, both directions and the 5 seeds, before the bootstrap (2,000 patient resamples).
- **Shuffled control (A, B):** 20 permutations of the TCGA pairs, each with its own training. The real lift must exceed the 95th percentile of the permutations, and the paired (real − shuffled) bootstrap interval must be above 0.
- **Wording (C, A):**
  - The reserved half was spent on Oct 24, and this is not a second attempt at that rule.
  - All CHIMERA results are a replication with a matched pipeline.
  - Old and new differ in both encoder and pipeline, so a gain cannot be credited to either alone.
- **Stage (A, C):** TCGA-BLCA has no T1 cases, so cohort and stage cannot be separated. The n = 173 TCGA comparison is dropped as an "explanation". Within-TCGA lift by T stage (T2 vs T3/4) is reported as the only stage hint.
- **Reported, no tests:**
  - frozen training arm;
  - pool 76 and the whole cohort;
  - 3A vs 3B and BRS subtype;
  - within-CHIMERA cross-validated ceiling;
  - transfer ÷ ceiling.

### Part B, final rules (descriptive only; no region claim)
- **Like-for-like rerun (A, C):** the earlier `chimera_mask_align` arms are rerun with the new features in the Part A space: inside the RNA region, tissue outside, whole tissue, and random tissue. The earlier result is reported next to it (inside 2.40, outside 2.14, random 2.22).
- **Random-tissue arm (A, B):** matched in tile count, with a contiguous patch of the same size, so it is as clustered as the inside region.
- **Tile counts and exclusions fixed now (A, B, C).**
  - At least 16 tiles inside and 16 outside, otherwise the patient is excluded.
  - Tiles per draw = min(inside, outside), capped at 500; 10 draws; per-patient values averaged over draws first.
  - Ties count 0.5.
  - The win rate is called "win rate", not "AUC".
  - Expected n is about 160. The number of excluded patients, and how they differ (slide size, 3A/3B), are reported.
- **Headline caveat (A, B, C):** without a tumour annotation, "inside > outside" can come from tumour vs non-tumour tissue alone (confidence plan, Test B). It is not evidence for a region-level confidence score.

### Part C (deferred)
When it runs, these changes apply:
- marker genes are removed from the input (A, B);
- the ruled outcome is cross-cohort-edge marker agreement against the shuffled and raw-feature graphs, with a pooled cohort-stratified bootstrap and a 3-of-4 consistency check (A, B);
- GX2 only for cohorts with enough hospitals, listed in advance (A, B);
- threshold, raw-graph, overlap and weighting definitions as the judges listed;
- slide type per cohort stated.

### Not adopted (one judge only)
- an H2 quantile-normalization sensitivity arm (A);
- running B only if A passes (A);
- a lead sign-off line before showing results (C; raised with the user instead);
- a stage-matched TCGA neighbour check (C);
- cohort vs subtype silhouette (C; optional).

**Correction (Nov 30, after Part A):** "TCGA-BLCA has no T1 cases" should read "almost none": 3 patients have pathologic T1 (plus 1 T0) of about 410. The stage reasoning is unchanged.
