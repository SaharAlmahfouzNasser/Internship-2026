# Run 12: missing modality, Case 2 (a dataset with no omics): plan and rules

Nov 27 2026, written before running. Reviewed by three judges (all: "run with changes"); changes adopted where at least two agreed.

## Question
If a whole dataset has no omics, what can the slide be anchored to, and are slide-only neighbours still usable?

## Data and metric (unchanged from run 10)
TCGA-BLCA, frozen slides, hospital centering; 5 folds x 5 seeds; held-out hospitals (main) and random. Queries: held-out patients with all five modalities. Retained signal = (mean AUC over the six key features of notebook 17 of the 5 nearest neighbours' mean against the query's own, minus 0.5) / the same for the full five-modality vector (run 10 denominator kept for comparability). Patient bootstrap (1,000). New here: **the pool is represented without omics as well**.

## Arms
- **R:** raw slide features (hospital-centered, PCA 64 fitted on training patients).
- **BORROW:** slide head of the gene-hub space trained on the training patients with omics. Labelled a **within-TCGA best case** of borrowing a space from a cohort with omics (same cohort, hospitals and pipeline), not a no-omics result.
- **ST:** slide head of a space trained on slide and clinical text only. **Primary text is a clean sentence: histologic subtype and mutation burden removed**, so no arm is given a scored feature.
- Controls (descriptive): BORROW with shuffled gene-slide pairs; ST with shuffled pairs; ST with the full sentence (realistic, inflated); T, clean text alone (a reference for clinical-only matching, outside the rule).
- Reference: run 10 slide-only result (0.73, pool with omics).

Dropped by majority: slide + text averaged at test (uses text at test, overlaps the scored features). Deferred: a cross-cohort check (needs cohort-specific key features fixed in advance).

## Rules
- **Usable** (as run 10): retained >= 0.70, bootstrap lower bound > 0.60, same-hospital ratio <= 1.5; held-out hospitals, six features.
- **Comparisons** (held-out hospitals, six features, Holm over three): BORROW vs R, ST vs R, BORROW vs ST. "Better" = +0.05 retained, bootstrap interval of the difference above 0, Holm p < 0.05.
- **Sensitivity (fixed now):** retained signal on the four key features the full sentence does not touch (drop papillary and FGFR3 mutation, which tracks papillary/luminal tumours); per-feature AUC; absolute AUC minus 0.5; stage III-IV AUC as a clinical reference.

## Cost
ICE CPU, about 1 h. Smoke test first, not read against the rules. Results `~/scratch/runs_nov27/run12`.
