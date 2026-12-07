# Run 27 Part A: what the TCGA-BLCA patient graph's edges mean (Dec 1 2026)

Rules: `run27_patient_graph_eval_plan.md`, Final version (3 judges; fixed before running). Code: `sage_phoenix_notebooks/run27_partA.py` (sha256 in `partA/run27_partA_summary.json`) and `run27_A2_figures.py`. ICE job 7451499 (CPU, 5 folds × 5 split seeds, 1,000 bootstrap draws).

**Held-out pools.** All "held-out" numbers come from run 1's cross-validated embeddings, with the edge rule rebuilt in each pool. The primary scheme holds out whole hospitals; random splits are reported alongside.

**Trait groups:**
- mutation: 23 genes;
- copy number: 7 calls;
- disease-clinical: stage III–IV, pT3–4, N+, papillary;
- demographic: age ≥ 70, male;
- outcome: death within 3 years;
- RNA-derived: immune/stromal, which is circular with the RNA hub.

High grade was dropped: fewer than 30 low-grade patients.

## Confirmatory rules
| Rule | Result | Pass |
| --- | --- | --- |
| A1-a: edges share more than non-edges (co-carrier lift, mean of mutation, copy number and disease-clinical) | +0.23 (0.10 to 0.31), held-out hospitals; random splits +0.27; in-sample same sign (1.27 vs 0.98) | **Yes** |
| A5: enriched neighbourhood calls predict the patient's own call | precision 0.63 vs call-weighted base rate 0.18: +0.45 (0.33 to 0.52). vs 10 random patients (precision 0.08): +0.55 (0.39 to 0.66). 223 calls vs 38 | **Yes** |
| A1-b: sharing rises with cosine (8 fixed bins) | Spearman 0.90 (0.36 to 0.98) | Yes (descriptive) |

## What the edges carry
**Co-carrier lift by cosine bin** (1.0 = chance, held-out hospitals):

| cosine | < 0 | 0–0.1 | 0.1–0.2 | 0.2–0.3 | 0.3–0.35 | 0.35–0.409 | 0.409–0.5 | ≥ 0.5 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| mutation | 0.83 | 0.95 | 0.98 | 1.00 | 0.98 | 1.04 | 1.05 | 1.14 |
| copy number | 0.77 | 0.89 | 1.08 | 1.15 | 1.24 | 1.45 | 1.41 | 1.29 |
| disease-clinical | 0.94 | 1.00 | 1.06 | 1.04 | 1.09 | 1.10 | 1.08 | 1.03 |

- **There is no step at the cutoff.** Sharing rises smoothly and flattens around cosine 0.35. Pairs just below 0.409 share as much as edges just above it. The cutoff is a practical choice for about 10 neighbours, not a natural boundary.
- **Most of the sharing is copy number, at about 1.4×.** Mutations are shared only weakly, at 1.05× for edges. The exceptions are a few genes in the trait table (RB1, TP53, BRCA2). Disease-clinical traits sit at about 1.08×.
- **The aligned graph shares no more than an RNA-only graph:** +0.01 (−0.09 to +0.09). It does beat the shuffled-pair space: +0.11 (0.02 to 0.18).
- **Hospital is not the explanation.** Edges also beat non-edges from the same hospital: +0.24 (0.07 to 0.34).
- **Within edges,** the top third by cosine shares a little more than the bottom third: 1.17 vs 1.08.
- **Blind edge cards** (30 pairs, rated before unblinding; `partA/A1_edge_cards_unblinded.csv`). Share of pairs with at least one notable shared feature:

  | Stratum | Pairs with a shared feature |
  | --- | --- |
  | strongest edges | 4 of 6 |
  | median edges | 3 of 6 |
  | just above the cutoff | 1 of 6 |
  | just below the cutoff | 2 of 5 |
  | near cosine 0 | 0 of 5 |
  | forced edges | 0 of 2 |

  The forced edges' cosines (0.407, 0.401) sit just under the cutoff. Each patient's nearest neighbour is only a little closer than their next few (`partA/A1_forced_edges.json`).

## Traits shared by neighbours (M1; held-out hospitals; per-trait intervals uncorrected)
| Group | Mean AUC | Shuffled space | Captured beyond shuffled |
| --- | --- | --- | --- |
| Copy number | 0.658 | 0.596 | E2F3, MDM2, MYC amplification |
| Disease-clinical | 0.651 | 0.603 | stage III–IV, positive nodes |
| Mutation | 0.573 | 0.556 | TP53, RB1, BRCA2 |
| Demographic | 0.565 | 0.599 | none |
| Death within 3 years | 0.576 | 0.534 | not captured (−0.02 to +0.16); C-index of neighbours' death share 0.54. 223 targets: 157 patients censored before 3 years were dropped |

## Stability, modality count, edge weight
- **M3, summary stability. Fails its bar.** The median correlation between a patient's summary in the full graph and in an 80% graph is 0.51. The bar was 0.6. It does clear the null of unrelated patients (95th percentile 0.45). Summaries carry a stability warning.
- **M4, neighbour overlap after removing modalities.** Overlap is with the patient's own full-modality 10 nearest neighbours, for patients with all 5 modalities:

  | Modalities kept | Overlap |
  | --- | --- |
  | RNA + 3 | 0.87–0.88 |
  | RNA + 2 | 0.80–0.83 |
  | RNA + 1 | 0.75–0.78 |
  | slide only | 0.53 |
  | all except RNA | 0.90 |

  Losing RNA alone barely matters when the other four remain. Slide alone keeps half the neighbourhood.
- **A4, edge confidence weight.** It is computed from these overlaps, but it cannot be checked here: 315 of 411 patients have all 5 modalities, so weights barely vary and edges fall into only two weight groups. In those two groups, edges share about the same (lift 1.14 and 1.12). The weight is kept in the design, but this cohort cannot show it helps.
- **A4, similarity on shared modalities only. Not adopted:**
  - mean trait AUC −0.004 (−0.016 to +0.003);
  - neighbour overlap at 2–3 modalities worse by −0.08.

## Neighbourhood summary for SAGE (A5)
- Enriched calls are rare: about 0.8 per patient across pools in the held-out pools. In the released graph, 78 of 411 patients have at least one (119 calls).
- **When one is made, it is right 63% of the time,** against a base rate of 18%.
- **Stage filter:** filtering neighbours to the same stage group gives similar precision (0.68). But it leaves fewer than 5 neighbours in 90% of summaries. With about 10 neighbours per patient, the filter needs a wider candidate list, such as the 30 nearest, before filtering.

## Figures
- `A2/A2_graph_traits.png` / `.svg`: six panels, same layout, with held-out AUCs in the titles.
- `A2/A2_graph_traits_layout_seed1.*`: the same panels drawn with a second layout seed.
- `A2/A2_space_tsne.*`: the 64-number space, not the graph. t-SNE replaces UMAP, because UMAP is not installed and installing needs an OK.

## Reading
1. Edges are real but modest. Linked patients share copy-number state and some clinical state, and much less of the mutation profile.
2. The shared space does not make the graph more informative than RNA alone. Its value is placing patients with missing modalities, and cross-modal retrieval.
3. Neighbourhood summaries are sparse but precise. That supports handing SAGE summaries rather than single neighbours. They are not stable when the cohort changes, so SAGE should present them as leads.
4. Run 20's README needs two caveats: immune/stromal is RNA-derived, and copy-number and mutation traits are partly RNA-visible.

# Run 27 Part B: other cohorts (Dec 1 2026)
Code: `sage_phoenix_notebooks/run27_partB.py`. ICE jobs 7451944 (KIRC) and 7451945 (BLCA reference under the Part B rule: degree = 12% of the pool). Held-out hospitals are primary. Each trait enters as AUC (aligned) minus AUC (shuffled-pair space).

**Feasibility, fixed before scoring:**
- **KIRC copy number:** deep calls (±2, the bladder rule) leave 1 gene with 30 per side: SQSTM1 amplification. KIRC's hallmark changes are broad and shallow (3p loss in about 90%, 5q gain), so they are reported as a separate descriptive group, outside the rule.
- **KIRC mutations:** VHL, PBRM1, SETD2 and BAP1 clear the minimum; KDM5C, MTOR, PTEN, ARID1A and ATM do not.
- **KIRC disease-clinical:** stage III–IV, grade G3–4, pT3–4. N+ is too rare.

## Primary: do neighbours share molecular state more than disease-clinical state?
| Cohort | Molecular gain over shuffled | Clinical gain over shuffled | Molecular minus clinical (95% CI) | Holds? |
| --- | --- | --- | --- | --- |
| TCGA-BLCA (reference) | +0.027 | +0.048 | −0.021 (−0.055 to +0.009) | not shown |
| TCGA-KIRC | +0.050 | +0.017 | +0.033 (−0.016 to +0.086) | not shown |

**"General" is not shown.** The contrast is not significant in either cohort, and it points in opposite directions: clinical leads in bladder, molecular in kidney.

## Descriptive
- **KIRC neighbours share mutation and broad copy-number state.** Co-carrier lift on edges:
  - mutations 1.83 (non-edges 0.80);
  - shallow copy number 1.39 (non-edges 0.89);
  - disease-clinical 1.08.
- **Strongest KIRC traits:** PBRM1 (AUC 0.85), BAP1 (0.84), 9p loss (0.85), 3p loss (0.82). VHL mutation is not shared (0.55): about half of all patients carry it.
- **KIRC stage and grade** reach AUC 0.72–0.75, but the shuffled space gets 0.71–0.73. That is cohort structure, not the shared space.
- **No gain over an RNA-only graph, again.** KIRC molecular −0.008; BLCA molecular +0.006. In bladder, the aligned graph does beat the RNA-only graph for disease-clinical traits: papillary, stage and N+ gain +0.04. The slide probably adds what RNA lacks there.
- **Sex is RNA-visible.** The RNA-only graph recovers sex at AUC 0.88 (BLCA) and 0.86 (KIRC). The aligned space keeps less of it in bladder (0.60) than in kidney (0.85).
- **Hospital mixing** (same-hospital share of neighbours vs chance, held-out hospitals): KIRC 1.04, BLCA 1.05.
- **Summary stability (M3):**
  - KIRC median 0.66, but with only 8 rule features, unrelated patients reach a 95th percentile of 0.77, so it fails.
  - BLCA 0.51 vs 0.45, also fails.
- **Next:** HTMCP-CC and CPTAC-LUAD need their own per-cohort cross-validated spaces built first. Only the joint four-cohort space (run 19) exists.

## Part B, all cohorts (Dec 1, final)

**Methods:**
- **Lung (CPTAC-LUAD, 228 patients) and cervical (HTMCP-CC, 123 patients):** each cohort's own cross-validated space (2 folds × 5 seeds, random splits only, since there is no hospital variable). The cervical run was done on Phoenix.
- **Edge checks (`partB_a1/`, user request):** Part A's A1 code run unchanged on each cohort.

**What the columns mean:**
- *Edges vs non-edges:* co-carrier lift of edges minus that of non-edges.
- *vs RNA-only graph* and *vs shuffled space:* edges minus the edges of that comparison graph.
- *Molecular minus clinical:* the Part B primary.

| | Bladder | Kidney | Lung | Cervical |
| --- | --- | --- | --- | --- |
| Edges vs non-edges | +0.23 (0.10 to 0.31) | +0.39 (0.09 to 0.72) | +0.39 (0.26 to 0.51) | +0.00 (−0.11 to +0.12) |
| vs RNA-only graph | +0.01 | −0.07 | +0.01 | −0.04 |
| vs shuffled space | +0.11 | +0.12 | +0.12 | +0.02 |
| Sharing rises with cosine (Spearman) | 0.90 | 0.81 | 1.00 | −0.29 |
| Molecular minus clinical (primary) | −0.02 | +0.03 | +0.02 | +0.03 |
| Summary stability (median; unrelated-patient 95th percentile) | 0.51 (0.45) | 0.66 (0.77) | 0.56 (0.67) | 0.31 (0.77) |

**Scheme:** bladder and kidney are scored on held-out hospitals; lung and cervical use random splits.

**Cervical caveat:** only 6 copy-number calls cleared the minimum (no mutations), and the cohort has 123 patients.

## Reading across 4 cancers
- Edges carry real, modest sharing in 3 of 4 cancers. In cervical they carry none.
- In none of the 4 does the shared-space graph share more than a graph built on RNA alone.
- Neighbourhood summaries are unstable everywhere.
- "Molecular more than clinical" is not shown anywhere.

# Run 27i: slide-only patients (Dec 1)
Plan: `run27i_slide_only_plan.md` (Final version, 3 judges). Results: `27i/`. Mean AUC over mutation and copy-number calls, held-out hospitals:

| | Shared space | Raw slide neighbours | Slide classifier | Full profile (upper) |
| --- | --- | --- | --- | --- |
| Bladder, all calls | 0.54 | 0.52 | 0.52 | 0.59 |
| Bladder, copy number | 0.56 | 0.50 | 0.51 | 0.64 |
| Kidney, all calls | 0.58 | 0.56 | 0.56 | 0.70 |
| Kidney, broad copy-number changes | 0.65 | 0.59 | 0.63 | 0.75 |

- **Bladder reading: "moot".** The slide classifier's interval reaches 0.50, so a frozen slide alone carries almost no usable molecular signal.
- **Kidney reading: inconclusive.**
- The shared space adds a small, real gain over the simple methods, mostly for copy number, but every arm stays near chance.

**For SAGE:** no tested method gives slide-only patients molecular features reliable enough to use. Topic 6 and the SAGE design note should say that cohorts without omics cannot be filled in from slides.
