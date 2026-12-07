# Missing-modality test: plan and pass rules (draft)

Rules signed off Nov 25 2026, before any run. Choices fixed at implementation, before running: E uses unaligned PCA features per modality (reciprocal-rank, 10 bridges, two-hop weight 0.5); B-D fill from training patients; unknown-hospital version centers test patients by the training mean only.

## Question

If a patient comes in without some modalities, does their embedding still place them near the right patients?

Two cases, reported separately:
- **Case 1: a new patient lacks a modality the model was trained with.** Can be tested now (TCGA-BLCA).
- **Case 2: a dataset has no omics at all.** Cannot be answered by hiding omics at test time, because the space was trained with them. Needs a space trained without omics: slide + text in TCGA, or a no-omics dataset. Out of scope for this run.

## Data

TCGA-BLCA, frozen slides, the run 1 space (gene hub), hospital centering, 5 folds x 5 seeds, held-out hospitals (main) and random. Queries: held-out patients with all five modalities (about 63 per fold). Their modalities are hidden; the pool keeps its own.

Hidden patterns:
- **P1** slide only
- **P2** one omics type only (each in turn)
- **P3** two modalities, drawn at random
- **P4** realistic: patterns drawn from patients who are actually incomplete in TCGA. There are few of these, so report how many. The measured missingness may relate to tissue quality and cannot represent other hospitals.

Centering a hidden-modality patient needs their hospital's mean. Report a second version using only the training mean, as for an unknown hospital.

## Arms

| Arm | What it does |
|---|---|
| A. Available average | Mean of the aligned vectors present (current) |
| B. EHR fill | Missing modality = mean of the 5 training patients closest on age, sex, stage, grade |
| C. Random fill (control) | Same as B, but 5 random training patients |
| D. Cross-modal fill | Missing modality = mean of the 5 training patients nearest in the shared space, using the modalities present |
| E. Linked graphs | One neighbour list per modality; combine by rank; patients with several modalities are the bridges |

Filled values are always flagged. Only A, D and E use biology measured in this patient.

## Outcomes

- **Primary:** retained signal = (AUC of the 6 key features - 0.5) / the full-vector value, pooled over patients, held-out hospitals. The six are the features fixed in notebook 17.
- Secondary: overlap with the full-vector neighbours; same-hospital ratio (bar 1.5); **leakage check:** share of neighbours explained by age, sex and stage alone; distance calibration (are patients with fewer modalities systematically farther away?).

The molecular features favour omics. Slide-only results say nothing about morphology the features do not capture. Four of the six are molecular, one is histology, one is expression-based (partly circular for gene expression).

## Rules

- **Usable:** retained signal >= 0.70, patient-bootstrap lower bound > 0.60, same-hospital ratio <= 1.5 (P1 and P2, held-out hospitals).
- **An arm beats A:** retained signal >= 0.05 higher, bootstrap interval of the difference above 0.
- **EHR fill is useful only if B also beats C** by the same margin. If B = C, filling works by averaging, not by matching patients.
- One primary comparison: best of B, D, E against A on **P1 (slide only)**, with Holm correction over the three.
- Several arms and patterns are compared, so a winner needs confirmation on a second cohort before we adopt it.

## If it passes / fails

| Result | Action |
|---|---|
| A usable everywhere | Keep the average; no filling |
| E or D better on P1 | Use it for slide-only patients, flagged |
| B better than A but not C | Do not use EHR matching |
| Nothing usable on P1 | Report slide-only patients as unsupported |

## Cost

CPU on ICE, about 30-60 minutes, plus about 4 hours of coding. Uses the run 1 cache. Known going in: run 1 gave slide-only 0.75 (frozen, one split seed), so P1 under arm A is partly known.

Updates if adopted: notebook 17, meeting note, docs 02, 03, 10.

## Result, Nov 25 (ICE job 7318136, 20 min; `phoenix_results/runs_nov25/run10`)
Held-out hospitals, 315 or so queries per seed over folds, retained signal (arms A / B / C / D / E): slide only 0.73 / 0.34 / 0.14 / 0.69 / 0.56; gene 0.98 / 0.39 / 0.24 / 0.95 / 0.90; methylation 1.00 / 0.42 / 0.22 / 0.99 / 0.99; miRNA 0.81 / 0.39 / 0.20 / 0.78 / 0.71; protein 0.90 / 0.33 / 0.16 / 0.83 / 0.71.
- Usable (A): every single modality passes; slide only is the closest (0.733, interval 0.652 to 0.812).
- Nothing beats A on slide only: D -0.040 (-0.111 to +0.029), B -0.393, E -0.170.
- EHR fill beats random fill (+0.15 to +0.20 for one modality) but is far below A, so it is not useful.
- Unknown hospital (training mean only): slide only 0.75; same-hospital ratio 1.28 (E 1.50).
- Limits: with four of five modalities filled, the one measured modality is outweighed 4 to 1 in B, C and D (weights not varied); donors' embeddings are training patients'; the realistic pattern is mild; Case 2 (no omics in the dataset) not tested; E is one fixed design.
