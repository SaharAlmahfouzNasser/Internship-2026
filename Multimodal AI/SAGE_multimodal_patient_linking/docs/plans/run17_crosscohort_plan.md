# Runs 17 and 18: one shared space across cohorts, harmonization, transfer; confidence-score retest (plan and rules)

Nov 27 2026, written before any code ran. Reviewed by three judges (all: "run with changes"); changes adopted where at least two agreed.

## Questions
1. If patients from different cohorts share one space, does distance mean anything (similar patients close across cohorts)?
2. How do retrieval (and, descriptively, survival) transfer to a cohort the space never saw, with and without a harmonization step?
3. (Run 18) Can a score tell a patient's adjacent slide from their other-block slide?
4. (Folded in) How much does a patient's vector lose with only one modality, across cohorts?

## Cohorts (same slide pipeline: TRIDENT 20x/256 px, KEEP backbone)
TCGA-BLCA (frozen slides; diagnostic for the shift test), TCGA-KIRC (frozen), CPTAC-LUAD, CGCI-HTMCP-CC; GTEx lung added when encoded. CHIMERA parked (needs the student's OK to re-encode; its transfer test is spent, so exploratory only).

## RNA units, fixed first
log2(TPM + 1), protein-coding genes shared by all cohorts. TCGA-BLCA re-pulled as GDC STAR TPM (cBioPortal RSEM replaced) so every TCGA/CPTAC/CGCI cohort uses the same GDC pipeline; GTEx TPM.

## Features scored (not used as input)
Three marker sets: immune/stromal (PTPRC, CD3E, CD8A, CD4, CD68, COL1A1, COL1A2, DCN, ACTA2, PDGFRB, ...), proliferation (MKI67, TOP2A, CCNB1, BUB1, CDK1, ...), EMT (VIM, ZEB1, SNAI2, FN1, CDH2, TWIST1, ...). The marker genes are removed from the RNA input. Each patient's score = mean within-sample rank of the set's genes (rank-based, unit-free); high vs low = top vs bottom tertile **within its own cohort**.

## Harmonization conditions (the same idea on both modalities)
- H0 none: log2(TPM + 1) and slide features as encoded, no centering of any kind (hospital centering, as used within cohorts so far, already removes each cohort's mean, so it cannot be the baseline)
- H1 per-cohort z-score of each gene + per-cohort centering of slide features
- H2 RNA quantile-normalized to a reference distribution (pooled training cohorts) + per-cohort slide centering
- H1h (secondary) hospital-level z-score / centering inside each cohort (our current practice)
Per-cohort centering of a held-out cohort uses its own mean (no labels) and is stated as transductive. (Clarified before running, 27 Nov.)

## Primary metric (pre-registered) and contrast
**Cross-cohort agreement:** in the joint space trained on the other cohorts (leave one cohort out), each held-out patient's **slide** vector queries the **slide** vectors of patients from the training cohorts; AUC of the 10 neighbours' mean high/low label against the query's own, averaged over the three marker sets. Baselines: neighbours drawn at random (0.5) and a space trained on shuffled pairs.
**Primary contrast:** H1 minus H0. "Harmonization helps" if the patient-bootstrap 95% interval of the difference excludes 0 and the gain exceeds twice the seed SD of H0.

## Secondary (reported, not ruled)
- Leave-one-cohort-out gene↔slide retrieval (lift, pool 20) vs training within the cohort (5-fold).
- Preservation: tissue of origin predicted from the joint embedding (linear probe, cross-validated); tumour vs normal (CPTAC-LUAD vs GTEx lung) when GTEx is ready. Harmonization must not push these to chance.
- Mixing: share of a patient's 10 neighbours from its own cohort, vs chance (reported only; separate tissues are expected to separate). Cohort-ID classifier accuracy.
- Same tissue, slide-type shift: TCGA-BLCA diagnostic slides embedded in the space trained with frozen slides: rank of the patient's own frozen slide among others' (H0 vs H1).
- Modality dropout: agreement and retrieval when a patient has only the slide or only RNA.
- Survival (descriptive, TCGA-BLCA and TCGA-KIRC only, the only cohorts with >= 50 events): Cox with clinical + 10 components of the transferred vs within-cohort embedding.

## Run 18: confidence-score retest (TCGA-BLCA)
Score per RNA-slide pair = similarity z-scored against other patients' slides **of the same slide type** in the same fold (removes the frozen/diagnostic shift). Per patient: is z(own frozen) > z(own diagnostic)? Primary: AUC over patients that the adjacent (frozen) pair scores higher. Rule (as v3 of the score plan): AUC >= 0.62 and patient-bootstrap lower bound > 0.55. Control: the same with slide types swapped at random within each patient (expected 0.5).

## Cost
ICE CPU, a few hours; a ~2 GB GDC download (BLCA STAR counts). Smoke tests first, not read against the rules.

## Added before the full run (27 Nov, descriptive only, no new rule)
Asked for by the student: other ways to test whether cross-cohort distance means anything. Added to the pooled-space block: label transfer from other cohorts only (AUC), silhouette by cohort vs by immune label (the scIB-style pair: batch removed vs biology kept), and the Spearman correlation between embedding distance and marker-score distance over cross-cohort patient pairs. Harmony on the embeddings (H3) was planned but needs a package install, which waits for the student's OK; consensus bladder subtypes need a classifier package too (later, with CHIMERA).

## H3: Harmony (added 27 Nov, written before running; three judges, all "run with changes", changes adopted where at least two agreed)
- **H1p (control):** H1 inputs, then PCA to 64 components per modality (genes: top 2,000 by variance, standardized; slides: standardized), **fitted on the training cohorts only** inside each leave-one-cohort-out fold, held-out cohort projected. No Harmony.
- **H3:** the same PCs, then Harmony (harmonypy 0.0.10) on all patients together with batch = cohort, both modalities, settings fixed now: theta = 2, sigma = 0.1, max_iter_harmony = 20, default cluster count, random_state = seed (re-run per seed). Transductive like H1: the held-out cohort is corrected together with the others, without labels.
- **Primary contrast: H3 minus H1p** (isolates Harmony from the PCA step), slide-query cross-cohort agreement AUC. "Harmony helps" if the patient-bootstrap 95% interval excludes 0, the gain exceeds twice the seed SD **of the difference**, and the difference has the same sign in at least 3 of the 4 held-out cohorts.
- **Guardrails** (H3 vs H1p, all must hold): label transfer from other cohorts and immune silhouette not lower by more than 0.02; distance-vs-marker Spearman not lower by more than 0.02; leave-one-cohort-out retrieval lift not lower by more than 0.2 on average. Cohort here is the same as tissue, so Harmony removes tissue differences by design: the tissue-of-origin probe is expected to fall and is reported, not a guardrail.
- Descriptive: H3 minus H0, shuffled-pair control for H3, own-cohort neighbour share, cohort silhouette, per-cohort retrieval.
