# Run 28: does a KEEP concept score rank patients the same way RNA does, in every cohort? (plan and rules)

Dec 2 2026, written before any code runs. Three judges reviewed the draft; all three said "run with changes". Changes are adopted where at
least two judges agreed. **The Final version supersedes the draft below it.**

## Final version (after 3 judges)
**Question (reworded, all three).** Within each cohort, does a KEEP text-concept score rank patients the way RNA marker scores do, and is
that agreement similar across cohorts? This is not a test of a shared absolute scale; SAGE would only see within-cohort ranks.

**Slide score (all three on routes; two on tile definition).**
- Tiles: the same tissue tiles used for the cached KEEP encoding (TRIDENT segmentation coordinates); one slide per patient as in run 17.
- Tile feature: KEEP `visual_head` output, L2-normalised per tile. Slide score = mean over tiles of [cos(tile, concept) - cos(tile, reference)],
  i.e. the dot product of the mean normalised tile vector with (concept - reference).
- Text embedding: each prompt normalised, averaged over class names x templates, normalised again.
- Routes: per-tile projected features if saved; else per-tile backbone -> `visual_head` -> normalise (exact); else re-encode tiles.
  Applying `visual_head` to the slide mean is used only if it matches the exact route on 30 slides (Spearman > 0.95), and any verdict from it is labelled provisional.
- Reported secondary (two): share of tiles where the concept beats the reference.

**Controls (all three).**
- Nonsense control ("a car; a building; a bicycle") scored WITHOUT subtracting the reference.
- Reference-only control: -cos(slide, reference), a "not tumour cells" score that tracks purity.

**Rules (fixed before running; immune primary, stromal secondary with the same rules, proliferation exploratory):**
- **R0 validity:** for every cohort x RNA score, the Bonferroni-adjusted (12 cells) 95% interval of the nonsense control's rho overlaps [-0.10, 0.10]. Otherwise the run is a prompt artefact.
- **R1 signal:** rho > 0 in all 4 cohorts and percentile-bootstrap lower bound > 0.10 in at least 3 of 4.
- **R3 specificity (new, all three):** in at least 3 of 4 cohorts,
  - the concept's rho with its own RNA target exceeds its rho with the other RNA score (immune vs stromal, stromal vs immune), and
  - the paired-bootstrap lower bound of rho(concept) - rho(reference-only) on its own target is > 0.
- **R2 consistency (changed, two):** Cochran's Q on Fisher-z rho with bootstrap SEs, I-squared < 50%. Q is weakly powered at 4 cohorts; the range and tau are reported too, and passing R2 is not proof of equivalence.
- **Verdicts and actions (two):**
  - R0 + R1 + R2 + R3 -> **usable**: the within-cohort percentile of that concept enters SAGE as a named slide feature in a SAGE run.
  - R0 + R1 + R3 without R2 -> **signal, not portable**: use only in cohorts that pass on their own.
  - otherwise -> **not usable**: slide information for SAGE stays limited to pathology reports.

**Bootstrap (two).** 1,000 percentile draws. Hospitals are resampled as clusters within each TCGA cohort when it has at least 10 hospitals; otherwise patients.

**Learned comparator (all three).** Ridge on standardised features (scaler fitted on the training cohort), alpha chosen by inner 5-fold CV
from {0.1, 1, 10, 100, 1000}, trained on one whole cohort and applied to each other cohort. Run on the backbone mean and on the text-aligned mean.
Consequence fixed now: if transferred ridge beats the zero-shot concept by >= 0.10 rho in at least 3 cohorts, the next candidate route for SAGE is
a named probe score (trained once, frozen), which would need its own test.

**Reported only (two or more).**
- Within-hospital rho (n-weighted, hospitals with >= 10 patients).
- Partial rho controlling tumour purity where a purity estimate is available.
- R1, R2 and R3 repeated on the three FFPE cohorts (KIRC, LUAD, cervix), since BLCA uses frozen slides.

**Limits added (two).** BLCA frozen vs FFPE elsewhere; mitoses are hard to see in 224-px tiles, so proliferation is expected to be weak.

Not adopted (one judge each): KEEP's own prompt vocabulary and extra synonyms; a lymphocyte-only RNA subscore; leave-one-template-out sensitivity;
making the hospital-centred rho a gate.

---

## Draft (superseded)

Dec 2 2026, written before any code runs or any data is inspected beyond file listings.

## Why
SAGE cannot use a raw embedding or a cross-cohort cosine. KEEP is a vision-language model, so a slide can be scored against named
pathology concepts ("lymphocytes", "fibrous stroma"). If those scores track the same RNA-measured biology, in the same direction and with
similar strength in every cohort, they are a named, cohort-portable slide feature SAGE could receive as text ("high lymphocyte score,
top 20% in this cohort"). If not, slide-only information for SAGE stays limited to pathology reports.

## Data (same patients as run 17)
TCGA-BLCA frozen tumour slides (404), TCGA-KIRC (493), CPTAC-LUAD (228), HTMCP-CC (123); one slide per patient as in run 17.

## Slide concept scores
- **Features:** KEEP's text-aligned image embedding (`visual_head` output, unit length), the one KEEP trains against text.
  The cached slide vectors are the 1,024-d backbone mean and cannot be scored against text directly.
  - Primary: per-tile projected features, if the tile-level files hold them; slide score = mean over tiles of the tile score.
  - Fallback 1: if only the backbone is kept per tile, apply `visual_head` and normalise per tile (exact, no re-encoding).
  - Fallback 2: if only slide means exist and `visual_head` is linear, apply it to the slide mean (approximation, stated).
  - Fallback 3: re-encode tiles on an ICE GPU with the run 17 tile settings.
  The route is chosen from file contents and model code only, before any RNA data is read.
- **Prompts (fixed now):** templates "an H&E image of {}", "a histopathology image showing {}", "{} in a tissue section".

| Concept | Class names |
| --- | --- |
| immune (primary) | lymphocytes; dense lymphocytic infiltrate; tumor-infiltrating lymphocytes; inflammatory cells |
| stromal | fibrous stroma; desmoplastic stroma; collagen-rich connective tissue; fibroblasts |
| proliferation | mitotic figures; high mitotic activity; proliferating tumor cells |
| reference (subtracted) | tumor cells; carcinoma; cancer cells |
| nonsense control | a car; a building; a bicycle |

  Text embedding per concept = unit mean over its class names x templates. Tile score = cos(tile, concept) - cos(tile, reference).

## RNA truth (per cohort, as run 17)
Mean within-sample rank of the marker genes present in that cohort, re-ranked within the cohort:
- immune: PTPRC, CD3E, CD8A, CD4, CD68, CD2, CD247, LCK, MS4A1, CD79A;
- stromal: COL1A1, COL1A2, COL3A1, DCN, LUM, ACTA2, PDGFRB, FAP, THY1, SPARC;
- proliferation: run 17's 20 proliferation genes.

## Measures
- Per cohort and concept: Spearman rho(slide concept score, RNA score); 95% interval from 1,000 bootstrap draws
  (hospitals resampled in TCGA cohorts, patients in LUAD and cervix, which have no hospital variable).
- Nonsense control vs each RNA score.
- Reported only:
  - within-hospital rho (hospitals with >= 10 patients, averaged);
  - learned comparator: ridge regression (alpha = 1) on the 1,024-d backbone slide mean, trained on one whole cohort and applied to each other cohort (transfer rho, averaged over source cohorts), plus 5-fold within-cohort ridge as a ceiling;
  - cohort means of each concept score (absolute scale across cohorts; descriptive, stain and scanner can shift it).

## Rules (fixed before running)
- **R0 validity:** nonsense control |rho| < 0.10 against every RNA score in every cohort. If it fails, the run is reported as a prompt artefact and no concept passes.
- **R1 signal (per concept):** rho > 0 in all 4 cohorts and lower bound > 0.10 in at least 3 of 4.
- **R2 consistency (per concept):** max rho - min rho across the 4 cohorts <= 0.25.
- **Verdict per concept:** R0 + R1 + R2 -> "usable as a named, within-cohort-ranked slide feature for SAGE"; R1 only -> "signal but not portable"; otherwise "not usable".
- Immune is the primary concept; stromal and proliferation are judged with the same rules and reported as secondary.

## Limits
- The RNA scores are ranked within each cohort, so this tests within-cohort agreement in every cohort, not an absolute cross-cohort scale.
- RNA comes from a piece next to (frozen) or near the slide; slide-RNA mismatch weakens all rho values equally.
- Prompts are fixed, not tuned; a failure may be the prompts, not KEEP.
- No CHIMERA, no new cohorts.

## Result (Dec 3 2026)
Not usable for all three concepts (R0 failed). Results: `phoenix_results/run28/README.md`.
