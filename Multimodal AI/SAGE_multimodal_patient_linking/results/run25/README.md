# Run 25: TCGA-HNSC frozen vs diagnostic slides (HD1), Dec 1 2026

**Rules:** `hnsc_dx_test_plan.md` (Final version plus addendum, fixed before analysis).

**Code:** `sage_phoenix_notebooks/run25_hnsc_dx.py`, ICE job 7452316.

**Data:** the first 250 patients of the locked queue; 248 analysed.
- 2 patients dropped: no tissue on their slide (TCGA-CV-6940, TCGA-CV-7261). 2 is well under the 25 limit, so the run is not compromised.
- Slides came in 7 batches. Each batch was downloaded and encoded on ICE, its features copied to Phoenix and checked by name and size, then the raw slides were deleted. 498 slides are listed in `dx/deleted_raw_manifest.csv`; the 2 no-tissue slides are kept in `raw/no_tissue`.
- Held-out-hospital folds: 43, 43, 43, 43 and 76 patients, so every fold has at least 30.

**Method:** KEEP backbone, direct contrastive, hospital centering, PCA 64, 5 folds × 5 seeds.

## HD1: do frozen slides align with RNA better than diagnostic slides?
**HD1 PASSES** for both random splits and held-out hospitals.

The table gives frozen-minus-diagnostic top-5 hit rate at pool 20. "Folds > 0" is the share of the 25 folds where frozen beats diagnostic.

| | Mean gain | Folds > 0 | Pass |
| --- | --- | --- | --- |
| Random splits, direct (primary) | +0.122 | 96% | yes |
| Held-out hospitals, direct (primary) | +0.110 | 100% | yes |
| Held-out hospitals, CCA | +0.123 | 100% | yes |
| Held-out hospitals, UNI | +0.144 | 96% | yes |
| Tile-count matched, held-out hospitals | +0.110 | 100% | yes |

**Patient-level numbers, held-out hospitals (hospital-cluster bootstrap):**

| | Hit rate | Lift |
| --- | --- | --- |
| Frozen | 0.79 | 3.16 |
| Diagnostic | 0.68 | 2.72 |
| Shuffled control | 0.24 | 0.98 |
| Frozen minus diagnostic | +0.110 (0.057 to 0.148) | |

**Subgroups (descriptive):**
- **Oral cavity** (156 patients): +0.139 (0.062 to 0.183).
- **HPV-negative** (36 patients with a p16 or ISH call): +0.095 (−0.025 to +0.185). Underpowered: 199 of 248 patients have no p16 or ISH result.

**Reading:** frozen slides beat diagnostic slides in bladder (run 13: +0.12), kidney (run 15: +0.10) and now head and neck (+0.11). The frozen-slide advantage holds in 3 of 3 cancers.
