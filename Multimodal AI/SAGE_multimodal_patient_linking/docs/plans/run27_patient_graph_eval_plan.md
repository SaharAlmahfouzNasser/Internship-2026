# Run 27: what the patient graph's edges mean, and whether that holds in other cohorts (plan and rules)

Dec 1 2026, written before any code runs. Three judges reviewed the draft, and all said "run with changes". A change is adopted when at least two judges agreed. **This Final version supersedes the draft below it.** Where they differ, the Final version wins. The draft is kept for the record.

## Final version (after 3 judges)

**Premise correction (found by the judges, checked in run 20's `feature_aucs.csv`).** On held-out hospitals, mean neighbour AUC by group is:

| Group | AUC |
| --- | --- |
| mutations | 0.573 |
| copy number | 0.658 |
| clinical (stage, T, N, papillary) | 0.651 |
| RNA-derived immune/stromal | 0.962 |

So "neighbours share molecular more than clinical state" is **not** supported by the means. A few molecular traits are shared strongly (FGFR3, RB1, TP53, E2F3, PPARG, CDKN2A). On average, mutations are shared less than stage. The hypothesis in Part B is therefore open, not expected to pass.

**Scope changes:**
- **A6** (all-available-pairs training) moves to its own run (all three judges). It retrains the space. Its rule (b) favoured all-pairs by design, because the hub never trains pairs without RNA. A fair version needs equal training steps and its own rules.
- **Order:** Part A first. Then Part B on **KIRC** first, because its space already exists. HTMCP-CC and CPTAC-LUAD follow only after KIRC reads cleanly. HNSC stays descriptive, after run 25.
- The **M2** rerun is dropped. The held-out ratio of 1.05 is carried forward, and only per-cohort values are computed in Part B.

**A1 (edge meaning), as changed:**
- **Concordance metric.** Per binary feature, **co-carrier lift** = P(both carry) / p², where p is the base rate. Also Cohen's kappa. Plain agreement is dropped: for rare features, both-negative pairs dominate it. Features are averaged with equal weight within a group, then groups with equal weight.
- **Groups (fixed):**
  - mutation: the 23 run-20 genes;
  - copy number: the 7 calls;
  - disease-clinical: stage III–IV, pT3–4, N+, papillary, high grade;
  - demographic: age ≥ 70, sex;
  - outcome: death within 3 years;
  - RNA-derived: immune/stromal.

  Only mutation, copy number and disease-clinical enter rules.
- **A1-a:** edges vs **all non-edge pairs**. The pairs near cosine 0 are a descriptive row only. **Primary = held-out pools.** The in-sample released graph must agree in sign, otherwise the result is reported as unstable.
  - Bootstrap: resample patients, keep pairs among the resampled patients, and count duplicate pairs with their multiplicity. Hospitals are resampled for the held-out-hospital pools.
  - A within-hospital version (non-edges from the same hospital) is reported.
  - **Comparators:** the shuffled-pair space and an **RNA-only raw graph**, so "molecular" can be read as beyond what RNA alone gives. This matters because copy-number gains such as PPARG and E2F3 are expressed, and mutations such as TP53, RB1 and FGFR3 have expression signatures. Copy number and mutations are labelled "partly RNA-visible".
- **A1-b:** one non-overlapping binning, fixed now: [−1, 0), [0, 0.1), [0.1, 0.2), [0.2, 0.3), [0.3, 0.35), [0.35, 0.409), [0.409, 0.5), [0.5, 1]. Spearman over bin midpoints, lower bound > 0. Also reported: the gradient within edges (top vs bottom third of edge cosine).
- **Edge cards:** descriptive only.
  - Survival status and the modality list are removed from the cards; the latter can give away forced edges.
  - The rubric is fixed before unblinding: 0 = no shared disease-state or molecular feature beyond the base rate, 1 = one, 2 = two or more.
  - Mean rating by stratum, no rule. The forced-edge check is kept.

**M1 (clinical neighbour agreement), as changed:**
- The test is the interval of the **paired difference** against the shuffled space, above 0. Patients are resampled for random splits and hospitals for held-out hospitals.
- Per-trait results are **uncorrected and descriptive**.
- 3-year death:
  - neighbours censored before 3 years are excluded from the neighbour share (a patient's share needs ≥ 5 evaluable neighbours);
  - patients censored before 3 years are excluded as targets;
  - the numbers dropped are reported.
- The C-index is reported with that selection stated.

**M3 (summary stability), as changed:**
- The 80% subsample is taken from the released graph: the space is retrained on 80% of patients, 5 subsamples.
- **Null:** the correlation of patient i's full-graph summary with a random other patient j's 80% summary, on summaries centred by the cohort mean.
- **Rule:** the median per-patient correlation ≥ 0.6 **and** above the null's 95th percentile.

**M4 and A4, as changed:**
- **r(k)** = overlap of the 10 nearest neighbours with the patient's own full-modality neighbours, averaged over held-out patients with all 5 modalities.
  - Masked sets: RNA + 1, RNA + 2 and RNA + 3 (every combination), the masking patterns actually observed in the cohort, and slide only.
  - Scaled so 5 modalities = 1.
  - Caveat: masking assumes modalities are missing at random, which real gaps may not be.
  - The 4 patients without RNA are outside this design and are flagged in the graph.
- **The edge weight is checked, not just adopted:**
  - concordance (co-carrier lift) by weight tertile in the pools;
  - real 4-modality patients (90) compared with the simulated r(4).
- **Shared-modality similarity:** per-modality cosines are z-scored within each modality before averaging. Degree and hubness are reported by modality count.
  - Rule: adopt it only if both hold:
    - mean feature AUC (disease-clinical, mutation and copy number; RNA-derived excluded) is ≥ +0.01 over patient-vector cosine, with lower bound > −0.005;
    - at 2–3 modalities, its overlap with **its own** full-modality neighbours is not worse (lower bound of the difference > −0.02).

**A5 (neighbourhood summary), as changed:**
- **Candidate set** = the held-out pool, excluding the patient. The base rate is computed on the same candidate set, and the random-10 control is drawn from it too.
- One-sided **binomial** test (the patient is outside the reference). **BH within each patient** (q < 0.10), plus at least 3 carriers. The expected number of false calls per patient is reported.
- **Precision** is compared with the call-weighted base rate of the features actually called.
- **Minimum calls:** at least 30 enriched calls in each arm. If the random control has fewer than 30, the rule falls back to "precision lower bound above the call-weighted base rate", and the control's call count is reported.
- **Trait filter (descriptive):** filtered vs unfiltered precision, and the share of filtered summaries left with fewer than 5 neighbours.
- Fail reading, reworded: if neighbours do not predict the patient's own features beyond the base rate, a neighbourhood summary is not evidence about that patient. SAGE then gets the patient's own features only.

**A2 (figures), as changed:** self-review on Dec 1, after the user approved the direction.
- **Graph drawn.** The released graph `pg_blca_v1_20261127` (411 patients, 2,057 edges). Numbers printed on the figures come from the held-out pools, never from the released graph. The caption says so.
- **Layout.**
  - Computed once in Python: networkx `spring_layout` with weight = cosine, seed 0, 500 iterations.
  - Saved to `layout.csv` and reused by every panel and by the interactive page, so all views show identical positions.
  - A second seed (seed 1) is drawn in the appendix, so nobody reads meaning into one arbitrary arrangement.
- **Marks.**
  - Nodes all the same size; sizing by degree would make hubs look important.
  - Edges grey at low opacity, with the 2 forced edges dashed.
  - Patients without RNA (4) are drawn as hollow rings in every panel.
  - No patient labels on the static figures.
- **Six panels, 2 × 3, same layout.** Chosen to include strong, weak and control traits, not only the best-looking ones:
  1. stage III–IV vs I–II;
  2. papillary vs non-papillary;
  3. FGFR3 mutation (strong);
  4. TP53 mutation (moderate);
  5. hospital, as a leakage check that should look mixed;
  6. number of modalities.

  Each panel title gives that trait's held-out neighbour AUC and the shuffled-space AUC, so the eye is checked by the number. Binary traits use one hue for carriers, light grey for non-carriers and an outline only for "not profiled". Hospital uses the 7 largest plus "other", with the palette checked by the dataviz validator.
- **UMAP figure (separate, 2 panels: FGFR3 and stage).** Labelled "the 64-number space, not the graph", with fixed settings: n_neighbors = 10, cosine metric, seed 0.
- **Calibration figure.** Made after A1: co-carrier lift (y) against cosine bin (x), one line per rule group, the cutoff as a vertical line, and patient-bootstrap bands.
- **Interactive page (private artifact).**
  - Uses the same coordinates.
  - **Hover** a patient to see their traits, modality count and degree.
  - **Click** a patient to highlight their neighbours, listed with cosine, edge confidence weight (A4) and traits.
  - **Filters** for stage group, age group and sex sit in one row above the plot and narrow the highlighted neighbours.
  - The neighbourhood-summary panel (enrichment vs pool base rate) appears only if A5 passes.
- **Outputs.** PNG (300 dpi) and SVG in `phoenix_results/run27/A2/`. Built on the Mac from the saved release files, with no new data.

**Part B, as changed:**
- **Primary contrast** = mean over **disease-clinical** features (stage group, T, N, grade, histology or papillary; whichever exist with the minimum per side) vs mean over mutation and copy-number features.
  - Each feature enters as **AUC minus the shuffled-space AUC**, because prevalence differs between cohorts.
  - Demographics and outcome are reported separately.
- **Pools:** cohorts under 250 patients use 2-fold splits (5 seeds). The degree is set to 12% of the pool size (minimum 3), fixed now; the reference cohort is checked with the same rule.
- **Evaluable cohort:** at least 3 molecular and at least 2 disease-clinical features clear the per-side minimum. A cohort that doesn't is "not evaluable": it neither passes nor fails. An interval crossing 0 means "not shown", not "does not hold".
- **"General"** if the contrast holds in BLCA and in at least 2 of the evaluable primary cohorts. With fewer than 2 evaluable cohorts, no generality claim is made.
- **Feasibility checks before any cohort runs:**
  - list the features that clear the minimum in each cohort;
  - KIRC: 3p loss is in about 90% of patients and is expected to fail the minimum;
  - HTMCP-CC: copy number is continuous log2, so amplification is ≥ +1.0 and deletion is ≤ −1.0, fixed now; sex is constant there, so it is dropped;
  - CPTAC-LUAD: check for an existing MAF in raw/ before downloading, and check that follow-up supports 3-year death;
  - KIRC: check GDC copy-number files already on ICE before using cBioPortal.

**Confirmatory rules:** only A1-a, A5 and the Part B primary. Everything else is descriptive or a design check.

---

# Draft (superseded by the Final version above)

## Why
The TCGA-BLCA patient graph (run 20, `pg_blca_v1_20261127`) passed its rules. But the evidence is averaged over all patients, and several questions are still open:
- No one has looked at individual edges.
- It is unclear whether the 0.409 cutoff means anything.
- Neighbours seem to share molecular state more than clinical state; we don't know whether this is true in other cancers.
- We don't know how much to trust edges for patients with fewer modalities.

Agreed design for the graph handed to SAGE (Dec 1):
1. Neighbourhood summaries against the cohort base rate, not single neighbours.
2. Neighbours filtered by the patient's own clinical traits.
3. An edge confidence weight by modality count.
4. Pinned entity names.

This run tests the pieces those choices rely on. Using the graph in SAGE (metric 5) waits until topic 4 is settled.

## What is fixed (not re-tested)
- **Space.** Gene-hub star: frozen slide, methylation, miRNA and protein each aligned to RNA. KEEP backbone, hospital centering, PCA 64, linear heads, direct contrastive.
- **Patient vector.** Mean of the unit modality vectors the patient has.
- **Edge rule.** One global cosine cutoff giving an average degree of 10, plus a forced nearest neighbour for any isolated patient.
- **Validation setup.** Validation uses held-out pools from run 1's cross-validated embeddings: 5 folds × 5 split seeds, random splits and held-out hospitals. The edge rule is rebuilt inside each pool, exactly as in run 20.

## Known issue found while planning (affects how run 20 is read)
**The immune/stromal feature is circular.** It is defined from 10 RNA marker genes, and RNA is the hub of the space. So its 0.97 neighbour AUC partly measures the space reproducing its own input. From now on it is reported separately as "RNA-derived" and excluded from the "molecular vs clinical" comparison. Mutations and copy-number calls are not inputs to the space, so they stay.

## Part A: TCGA-BLCA

### A1. Edge inspection and what the cosine means
1. **Calibration curve (all pairs, released graph).** Bin all 84,255 patient pairs by cosine: deciles, plus finer bins at [0.30, 0.35), [0.35, 0.409), [0.409, 0.50) and ≥ 0.50. For each bin, compute **trait concordance**: the share of pairs that agree on a feature, divided by the agreement expected from base rates alone (1.0 = chance). Report this:
   - per feature group: mutation, copy number, clinical stage/T/N, papillary, age group, sex, survival status, RNA-derived (reported separately);
   - with patient-bootstrap intervals (each patient appears in many pairs, so patients are resampled, not pairs).

   The released graph used no labels in training, so in-sample concordance is not label leakage. As a check, the same curve is also computed in the held-out pools.
2. **Edge cards: blind reading.** 30 pairs in random order, with the cosine hidden:
   - 6 strongest edges, 6 median edges, 6 edges just above the cutoff (0.409–0.43);
   - the 2 forced edges;
   - 5 pairs just below the cutoff (0.38–0.409);
   - 5 pairs near cosine 0.

   Each card lists, side by side: modalities present, hospital, age, sex, stage, T, N, papillary, grade, the 23 mutation and 7 copy-number calls, and survival status. A subagent with no access to the cosines rates each card for how much the two patients share (0 = little, 1 = some, 2 = a lot) and writes one line naming what they share. Then the cards are unblinded.
3. **Forced edges.** For each of the 2 forced edges, report both patients' modality counts, their 10 nearest patients with cosines, and their features. The question: is their best match genuinely weak, or does it only fall just below an arbitrary line?

**Rules (fixed now):**
- **A1-a, edges carry signal:** the edges' concordance over chance, averaged over the mutation, copy-number and clinical groups, is above that of pairs near cosine 0. The patient-bootstrap interval of the difference must be above 0.
- **A1-b, signal grows with similarity:** Spearman correlation between the bin's cosine midpoint and its concordance over chance > 0, with the bootstrap lower bound > 0.
- **Descriptive, no rule:** whether there is a step at 0.409 (expected: no; a smooth gradient). Blind-rating means by stratum. The forced-edge reading.
- **Reading if A1-a fails:** edges do not share more than random pairs on non-RNA traits. The graph should then be described as "RNA-profile similarity" only.

### A2. Graph map (figures for the meeting)
- **Layout.** A force-directed layout of the released graph's own edges (networkx `spring_layout`, seed 0, weight = cosine). This shows the graph SAGE sees, not a projection of the space. A UMAP of the patient vectors (seed 0, n_neighbors = 10, cosine metric) is a second panel for comparison, because the two layouts can tell different stories.
- **Small multiples, same layout.** 6 panels, each coloured by one trait:
  1. stage I–II vs III–IV;
  2. FGFR3 mutation;
  3. TP53 mutation;
  4. papillary vs non-papillary;
  5. number of modalities;
  6. hospital (top 7 plus "other").

  Edges are thin grey; forced edges dashed. A one-line caption on each: "positions are a 2-D drawing of the graph; distances in the drawing are approximate".
- **Interactive version (private artifact).** Hovering a patient shows their modalities, traits and degree. Clicking highlights their neighbours and shows the **neighbourhood summary** (A5) next to the cohort base rate. A trait filter (stage, age group, sex) narrows the highlighted neighbours. This is a working prototype of the agreed SAGE handoff.
- **Calibration figure.** From A1: concordance over chance against cosine bin, one line per feature group, with the cutoff marked.
- No rule; figures only. Colours follow the dataviz validator. No patient-identifying information beyond TCGA barcodes, which are public.

### A3. Metrics 1–4 (held-out pools, as run 20)
- **M1, clinical neighbour agreement:** neighbour-mean AUC for:
  - age group (≥ 70 vs < 70; the cohort median is about 69);
  - sex;
  - death within 3 years (patients censored before 3 years excluded; the one patient with negative follow-up time excluded);
  - stage, T, N and papillary (repeated from run 20).

  Plus the C-index of "share of neighbours who died within 3 years" against the patient's own overall survival. Controls: the shuffled-pair space and the raw-feature graph.
- **M2, hospital leakage:** same-hospital share of neighbours vs chance, with held-out hospitals and random splits.
- **M3, stability:**
  - neighbour overlap across seeds, already measured: 0.89;
  - 80%-subsample edge Jaccard, already measured: 0.28;
  - new: **summary stability.** For patients in both graphs, the correlation between the full graph and the 80% graph of each patient's neighbourhood-summary vector (enrichment of each feature over base rate). This tests the agreed design: summaries may be stable even where single edges are not.
- **M4, modality count:** only 6 of 411 patients have 3 or fewer modalities, so the natural comparison has almost no power. Instead, simulate it.
  - Take held-out patients with all 5 modalities.
  - Recompute their patient vector after removing modalities. For RNA + slide only, cover all 2-, 3- and 4-modality subsets that keep RNA. For slide-only, the run 10 setup.
  - Measure (a) the overlap of their 10 nearest neighbours with their full-modality neighbours and (b) neighbour-agreement AUC on the features.
  - The result is a reliability curve r(k) by modality count and by which modalities are kept.

**Rules (fixed now):**
- **M1:** reported against the shuffled-pair space; a trait counts as captured if its AUC interval lies above the shuffled space's. **Expected:** age, sex and 3-year death are not captured. This is a description, not a pass/fail on the graph.
- **M2:** ratio ≤ 1.5 on held-out hospitals (as R2).
- **M3:** summary stability: median per-patient correlation ≥ 0.6. If it fails, summaries are reported with a stability warning.
- **M4:** no pass rule. r(k) is the input to A4.

### A4. Edge confidence weight, and similarity on shared modalities as a comparison
- **Weight (to be adopted; no test).** Each edge gets confidence = r(k_i) × r(k_j), where r is the M4 reliability for each end's modality set, scaled so 5 modalities = 1. It is stored as an edge column. Edges are unchanged.
- **Comparison.** Similarity = mean of the per-modality cosines (aligned embeddings) over the modalities both patients have, instead of the cosine of patient vectors. Same edge rule. Evaluated on run 20's features (RNA-derived excluded), M1, and the M4 masking curve.
- **Rule:** adopt shared-modality similarity only if two things hold. Its mean feature AUC on held-out hospitals must be at least +0.01 over patient-vector cosine, with the interval lower bound > −0.005. And its M4 neighbour overlap must be at least as high at 2–3 modalities. Otherwise keep patient-vector cosine (simpler). The simplicity default holds on ties.

### A5. Neighbourhood summary with trait filter (the SAGE handoff, built and checked)
For each held-out patient, compute these quantities for each feature:
- the share of neighbours carrying it;
- the base rate in the **training** patients of that pool (never including the patient; run 21's leave-one-out reference bias is avoided this way);
- the enrichment;
- a one-sided hypergeometric p-value.

A feature is "enriched" when p < 0.05 **and** at least 3 neighbours carry it. With a trait filter (for example same stage group), neighbours are restricted first; summaries with fewer than 5 neighbours left are flagged.

**Rule A5:** for enriched calls on mutation and copy-number features, precision against the patient's own value must exceed two things:
- the base rate (interval lower bound > 0);
- the same pipeline using 10 random training patients as "neighbours" (interval of the difference > 0). This is run 21's L1 control, now with a clean reference.

**Reading if it fails:** neighbourhood summaries add nothing to a patient's own features. SAGE then gets the patient's own features only.

### A6. All-available-pairs training (comparison with the RNA hub)
- **Variant.** One head per modality, as now. The loss sums InfoNCE over every modality pair that co-occurs in the training patients (10 pairs for 5 modalities), with each pair weighted equally. Everything else is identical.
- **Measured in run 1's folds:**
  - top-5 retrieval lift at pool 20 for every modality pair;
  - survival C-index of the patient vector (run 11 setup);
  - run 20's feature AUC;
  - a **no-RNA simulation:** held-out patients with RNA removed; retrieval and neighbour-agreement among their remaining modalities.
- **Rule:** adopt all-pairs only if both hold:
  - (a) it is not worse on the four RNA pairs (each pair's lift difference lower bound > −0.10, mean difference lower bound > −0.05);
  - (b) it is better in the no-RNA simulation (mean retrieval lift difference lower bound > 0).

  Otherwise keep the RNA hub. Either way, the result goes to topic 6.

## Part B: other cohorts (does "molecular more than clinical" hold elsewhere?)
Cohorts. Each must have at least two modalities, clinical labels and existing features.

| Cohort | Patients | Modalities (hub first) | Hospitals | Clinical labels | Molecular labels (not inputs) |
| --- | --- | --- | --- | --- | --- |
| TCGA-KIRC | 493 | RNA; frozen slide, methylation, miRNA, protein | 18 | stage, grade, age, sex, OS (156 deaths) | `mut.csv` on ICE; copy number from cBioPortal (download to ICE) |
| CGCI-HTMCP-CC | about 123 | RNA; diagnostic slide, methylation, miRNA | none | FIGO stage, grade, age, histology, OS (72 deaths) | mutations and copy number in the existing loaders |
| CPTAC-LUAD | about 228 | RNA; slide, methylation, miRNA | none | stage, age, OS (55 deaths) | mutations: GDC open-access MAF (download to ICE) |
| TCGA-HNSC (descriptive, after run 25) | 250 locked | RNA; frozen slide | yes | stage, age, sex, OS, HPV, oral cavity | cBioPortal mutations (download to ICE) |

Excluded:
- **PTRC-HGSOC:** no clinical labels or follow-up.
- **GTEx lung:** no disease labels and only 2 centres. Age and sex would need an extra file. Not worth it for this question.

**CHIMERA is not used.** It is reserved for generalization by the lab lead.

The KIRC star space already exists (`run_kirc_k1.py`, `run1_frozen_shared.fold_record`). HTMCP-CC and CPTAC-LUAD use the run 19 star code per cohort, not run 19's joint four-cohort space. For cohorts without hospitals, centering and held-out hospitals are skipped; random splits only.
Feature inclusion: at least 30 patients on each side (20 for cohorts under 200 patients), as in run 20. Mutation calls use the cohort's sequenced case list: unsequenced patients are "not profiled", not wild-type.

Same recipe per cohort: hub space, patient vector, edge rule, held-out pools (5 folds × 5 seeds; held-out hospitals where there are at least 3 hospitals with ≥ 20 patients), A1 calibration, M1–M3, M4 where there are ≥ 3 modalities.
**Primary comparison (fixed now):** in each cohort,
- molecular AUC: the mean neighbour AUC over non-RNA molecular features (mutations and copy number, from public calls);
- clinical AUC: the mean neighbour AUC over clinical features (stage group, T, N, age group, sex, 3-year death).

**"Molecular more than clinical" holds in a cohort** if the difference has a bootstrap lower bound > 0. **It is general** if it holds in TCGA-BLCA and in at least 2 of the 3 primary others (KIRC, HTMCP-CC, CPTAC-LUAD). HNSC is reported descriptively. Cohorts lacking mutation calls report clinical agreement only.

## Order and cost
1. A1, A2, A3 (M1–M3) and A5: CPU only, on ICE or the Mac, using saved embeddings and run 1's cached folds. About an hour.
2. M4 and A4: CPU, reuse run 1 folds.
3. A6: retraining, 5 folds × 5 seeds × 2 variants. ICE CPU or GPU, a few hours.
4. Part B: per-cohort builds. Data needs are listed in Part B.

No new downloads for Part A. Part B's mutation calls (cBioPortal, a few MB per cohort) download to ICE only (allowed).

## Files
`phoenix_results/run27/`, with one folder per part. The code is `sage_phoenix_notebooks/run27_*.py`, with md5 hashes written to each summary.
