# Run 26: TCGA-BLCA → CHIMERA with a matched slide pipeline, and the CHIMERA region rerun (Nov 30 2026)

Rules: `run26_chimera_gx_plan.md` (Final version, after 3 judges). Part C (four-cohort graph) deferred by the judges: SAGE has only a bladder literature graph, so no SAGE flow uses it yet.

**CHIMERA use.** CHIMERA is reserved for generalization by the lab lead. The user asked to continue these tests on Nov 30. The reserved half was spent on Oct 24, and this is **not** a second attempt at that rule: every CHIMERA number here is a replication with a matched pipeline. All settings were fixed from TCGA only and written to `partA/lock.json` (script md5 `c66ef683…`) before any CHIMERA score was computed.

## Part A: does TCGA bladder's gene↔slide space carry over to CHIMERA when the slide pipeline matches?
**Data:**
- 173 CHIMERA patients (high-risk non-muscle-invasive, T1 high grade; 3A 125, 3B 48).
- TCGA-BLCA: 382 patients, 33 hospitals, diagnostic (FFPE) slides.
- Genes: 2,000 of the 17,787 shared protein-coding genes, chosen by TCGA variance.
- CHIMERA RNA: log2 scale with a floor that differs between 3A (3.7) and 3B (5.4), so it was centred within 3A and within 3B. This step is transductive and uses group labels only.

**Method:** heads trained on TCGA only (PCA 64 fitted on TCGA, direct contrastive, 5 seeds). Top-5 retrieval in 200 saved pools of 20 per patient, both directions; per-patient hit rates averaged before a 2,000-resample patient bootstrap.

| Arm (same patients, same pools, TCGA training fixed per encoder) | Lift, pool 20 (95% CI) | Pool 76 | Whole cohort (173) |
|---|---|---|---|
| (a) old: CHIMERA-shipped UNI features | 1.68 (1.43–1.92) | 2.59 | 3.42 |
| (b) our pipeline, UNI | 2.02 (1.76–2.27) | 3.81 | 5.54 |
| (c) our pipeline, KEEP (primary) | **2.21 (1.95–2.47)** | **4.41** | 5.16 |

- **Primary, (c) − (a): +0.53 lift (+0.25 to +0.83). Pass:** with a matched slide pipeline the transfer is clearly stronger. Part of the earlier weak transfer was caused by the slide pipeline.
- **Decomposition:**
  - the CHIMERA-side pipeline, (b) − (a): +0.34 (+0.09 to +0.59);
  - the encoder, (c) − (b): +0.19 (−0.02 to +0.40), not clearly different from zero.

  Old and new differ in both tiling and encoder, so the split is approximate.
- **Floor** (lift ≥ 2.0, lower bound > 1.5): pass.
- **Shuffled control:** 20 permutations of the TCGA pairs, each with its own training; 95th percentile about 1.2. All three arms exceed it, and every real-minus-shuffled interval is above 0.
- **Consistency with earlier work:** the old features give 2.59 at pool 76, matching the earlier 2.68.
- **Transfer vs a CHIMERA-only model:** within-CHIMERA cross-validated lift is 2.54, so transfer reaches 0.87 of it. The ceiling is low because only about 140 CHIMERA patients train each fold.
- **Subgroups (no tests):**
  - CHIMERA group: the old features were weaker in 3A (1.55) than 3B (2.02); the matched pipeline removes the gap (3A 2.26, 3B 2.09).
  - BRS subtype (KEEP): BRS1 2.09, BRS2 2.30, BRS3 2.22.
- **Limit:** TCGA-BLCA has almost no T1 tumours (3 of about 410 with pathologic T1, plus 1 T0), so cohort and stage cannot be separated. (Corrected Nov 30: an earlier version said "no T1".)
- **Stage hint (reported; `partA_extra/`):** within TCGA, gene↔diagnostic-slide lift is the same for pathologic T1/T2 (3.12, 2.89-3.32, n = 116) and T3/T4 (3.14, 2.99-3.30, n = 236). Within TCGA's range, stage does not change how well the modalities align. This does not reach T1, so it hints but does not settle that stage alone explains little of the CHIMERA gap.
- **Frozen training arm (reported):** training on TCGA frozen slides instead of diagnostic gives the same transfer to CHIMERA's FFPE slides: 2.22 (1.98-2.47) vs 2.21; difference +0.01 (−0.29 to +0.31). Within TCGA, frozen slides align better because they match the RNA's tissue. For transfer to another cohort's FFPE slides, the training slide type does not matter.

## Part B: CHIMERA region rerun (descriptive; no region claim)
141 patients with an RNA-region mask and all arms (3A 104, 3B 37). The earlier `chimera_mask_align` test was rerun unchanged with the new features (within-CHIMERA cross-validation, 5 folds x 5 seeds, PCA 64, direct, pool 20), with one added arm: a contiguous patch of tissue tiles of the same size as the RNA region.

| Arm | KEEP lift | UNI lift |
|---|---|---|
| **RNA region** | **2.69** | **2.61** |
| Tissue | 2.46 | 2.33 |
| Outside the RNA region | 2.38 | 2.32 |
| Random tissue tiles, same count | 2.37 | 2.32 |
| Whole slide | 2.35 | 2.36 |
| Contiguous random patch, same count (new) | 1.84 | — |

- **Earlier rule** (RNA region beats tissue and random by ≥ 0.03, positive in ≥ 80% of folds): KEEP passes (+0.057 over tissue in 80% of folds, +0.079 over random in 84%). UNI fails, with similar gains (+0.07) but only 72-76% of folds positive. The earlier result with the old features (162 patients) was region 2.40, tissue 2.23, outside 2.14, random 2.22, and it did not meet the rule (positive in only 60-72% of folds). The patient sets differ (162 vs 141), because our tiles must also reach the minimum count inside the mask.
- **Contiguous control:** the RNA region beats a same-size contiguous patch by +0.21 (96% of folds). A compact cluster of tiles does not by itself explain the region's advantage.
- **Win rate in the Part A space** (TCGA-trained, 10 tile-count-matched draws, 143 patients): inside beats outside for 0.58 of patients (0.50-0.66, touching chance); inside beats the contiguous patch for 0.70 (0.62-0.77).
- **Reading:** the RNA region gives the best gene↔slide match, more clearly with the new features. **It is not evidence for a region-level confidence score.** The region was macrodissected for tumour, and CHIMERA has no tumour annotation, so "the RNA region matches" cannot be separated from "tumour tiles match tumour RNA" (confidence plan, Test B). A pathologist's tumour outline on about 30 slides would make this readable.

## Files
- `partA/`: `lock.json`, `partA_summary.json`, `per_patient_hit_rates.csv`, `permutations.csv`. Note: `per_patient_hit_rates.csv` and `partB/partB_z_per_patient.csv` were saved without patient IDs (the `safe_io` default drops the index). Their rows are in sorted patient order (Part A: CHIMERA patients with RNA and all three feature sets; Part B: patients with matched draws). A labelled copy of Part A's file is written by the extras job (`partA_extra/per_patient_hit_rates_with_ids.csv`).
- `partB/` (win-rate summary, per-patient z), `partB_align_keep/` and `partB_align_uni/` (fold tables, summaries, verdicts), `partB_pool/mask_pool_summary.csv` (tile counts per arm).
- `partA_extra/`: stage hint, frozen arm, labelled per-patient file.
- Code: `run26_partA.py` (md5 matches the lock), `run26_partA_extra.py`, `run26_partB_pool.py`, `run26_partB_score.py`.
- The saved pools (`pools.npy`) are kept on Phoenix (`sage_outputs/run26/partA/`).
