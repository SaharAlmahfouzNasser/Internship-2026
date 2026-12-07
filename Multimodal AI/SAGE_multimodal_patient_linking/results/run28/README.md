# Run 28: KEEP zero-shot concept scores vs RNA marker scores, 4 cohorts (Dec 3 2026)

Plan and rules: `../../run28_concept_scores_plan.md`, "Final version (after 3 judges)", fixed before running. ICE job 7506316 (smoke 7506199).
Cohorts: TCGA-BLCA frozen tumour slides (404 patients, 35 hospital clusters), TCGA-KIRC (493, 18 hospital clusters), CPTAC-LUAD (228), HTMCP-CC (123).

**Route.** The tile files hold KEEP's per-tile text-aligned `features` (visual_head output, normalised), so the scores are exact:
no re-encoding and no slide-mean approximation. Text embeddings come from the cached KEEP text tower.

## Verdict: not usable (all three concepts), by the fixed rules

| Concept | R0 validity | R1 signal | R2 consistency (I²) | R3 specificity | Verdict |
| --- | --- | --- | --- | --- | --- |
| immune (primary) | fail | pass | fail (0.87) | pass (4/4) | not usable |
| stromal | fail | fail | fail (0.89) | fail | not usable |
| proliferation | fail | fail | fail (0.73) | fail | not usable |

The FFPE-only repeat (KIRC, LUAD, cervix) gives the same verdicts. Immune passes R1 and R3 there too, but fails R2 (I² 0.78).

**R0 fails.** The nonsense control ("a car / a building / a bicycle", reference not subtracted) tracks the RNA scores in 4 of the 12 cells,
with Bonferroni intervals that exclude [-0.10, 0.10]:
- BLCA immune: rho -0.28
- BLCA stromal: rho -0.18
- BLCA proliferation: rho -0.20
- LUAD proliferation: rho -0.32

So any KEEP text cosine carries a generic slide-appearance signal, strongest in the frozen BLCA slides. Under the plan, this alone makes every concept "not usable".

## What the numbers show (reported, not verdicts)

Own-target rho is the Spearman correlation between a concept's slide score and its own RNA score.

| Cohort | Immune rho [95% CI] | Stromal rho | Proliferation rho | Immune within-hospital | Immune partial on purity |
| --- | --- | --- | --- | --- | --- |
| TCGA-BLCA | 0.58 [0.47, 0.65] | 0.53 | 0.03 | 0.54 | 0.31 |
| TCGA-KIRC | 0.28 [0.20, 0.37] | 0.38 | 0.10 | 0.25 | 0.20 |
| CPTAC-LUAD | 0.49 [0.39, 0.58] | 0.15 | 0.30 | n/a | n/a |
| HTMCP-CC | 0.40 [0.24, 0.54] | 0.08 | 0.06 | n/a | n/a |

**Immune** is the strongest result:
- It is positive and clearly above 0.10 in all 4 cohorts.
- It ranks its own RNA target above stromal in 4 of 4 cohorts.
- It beats the "not tumour cells" (reference-only) control in 4 of 4 cohorts, by +0.24 to +0.34 rho.
- It stays positive within hospitals and after controlling for purity (BLCA 0.31, KIRC 0.20).
- **But** its strength differs across cohorts (0.28 to 0.58; Q = 22, I² = 0.87). Even without the R0 failure, it would only be "signal, not portable".

**Stromal** works in the TCGA cohorts only (BLCA 0.53, KIRC 0.38). **Proliferation** is weak, as expected from 224-px tiles, except in LUAD (0.30).

**Learned comparator (ridge, trained on one cohort and applied to the others).** It beats zero-shot by at least 0.10 rho in 3 of 4 cohorts for
stromal, on both the backbone mean and the text-aligned mean, but not for immune (2 of 4 on the backbone, 1 of 4 on the text-aligned mean). By the consequence fixed in advance,
a frozen named probe score for stromal is the next candidate route; it would need its own test.

## Consequence (as fixed in the plan)
- SAGE does not get KEEP concept scores as named slide features. Slide information for SAGE stays limited to pathology reports.
- Next candidate from this run: a frozen probe score trained once (stromal first), with its own pre-registered test.
- **Open question for the team:** whether to retry the zero-shot immune score with a control that removes the generic text-cosine
  signal (for example, subtracting the nonsense score). That would be a new test with new rules, not a rescue of this one.

## Files
- `verdicts.csv`: R0 to R3 and the verdict per concept, for all 4 cohorts and for the 3 FFPE cohorts.
- `cells.csv`: every score x RNA target x cohort cell, with:
  - rho, 95% CI, Bonferroni CI and z-scale SE;
  - within-hospital rho;
  - partial rho controlling purity.
- `paired_vs_ref_only.csv`: concept minus reference-only control.
- `ridge_transfer.csv` and `ridge_vs_zero_shot.csv`: the learned comparator.
- `slide_scores_<cohort>.csv`: per-slide scores. `text_emb.npz`: the prompt embeddings.
- `r28_7506316.out`: the run log. The code is `run28_concept_scores.py` and `run28.sbatch`.
