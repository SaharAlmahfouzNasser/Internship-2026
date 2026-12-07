# Local TCGA-BLCA / TCGA-BRCA Dataset Inventory Report

**Scope note on location**: No standalone "SAGE" data directory was found on this machine outside this project. Per your direction, this report treats `/Users/<user>/Agentic-AI-Internship/minds-honeybee-test/` as the dataset root — specifically `data/blca5/` (raw files) and the local Postgres container `minds` (MINDS-ingested GDC clinical metadata). An unextracted archive, `~/Downloads/Multimodal-Cohort-Conditioning-for-SAGE.zip`, was found but **not opened** (extraction would create new files, out of scope for this read-only check without your go-ahead).

Everything below is read-only inspection. Nothing was downloaded, moved, deleted, or modified. The Postgres container was started (`docker start minds`) to run read-only SQL queries against already-ingested data — no new data was fetched from any external source.

---

## CHECK 1 — Modality inventory for TCGA-BLCA

Patient set on disk: 5 patients (`TCGA-2F-A9KQ`, `TCGA-2F-A9KR`, `TCGA-2F-A9KP`, `TCGA-2F-A9KO`, `TCGA-2F-A9KT`) — **Confirmed by inspection** (cross-referenced against `data/blca5/manifest.json` and actual filenames on disk).

### a) Radiology images
**Not found locally.** No DICOM or NIfTI files exist anywhere under the BLCA data directory. Two `.dcm` files do exist elsewhere in the project (`radiology_smoke_test/lung_phantom_ct_slice.dcm`, `idc_smoke_test/lung_phantom_seg.dcm`) — **Confirmed by inspection these are not TCGA-BLCA patient data**; they're a public IDC phantom-collection CT slice used in an earlier, unrelated encoder smoke test, unconnected to any real patient.

### b) Pathology reports vs. pathology slide images (kept separate, as requested)
- **Pathology reports (text/PDF)**: Present for 3/5 patients — `TCGA-2F-A9KQ`, `TCGA-2F-A9KR`, `TCGA-2F-A9KP`. Format: PDF (scanned/OCR'd form). **Confirmed by inspection** (opened and extracted text from these in an earlier session). Total size: ~155 KB (3 files, 45-58 KB each).
- **Pathology slide images (WSI)**: Present for 1/5 patients — `TCGA-2F-A9KQ` only, one `.svs` file (Aperio format), 24 MB. **Confirmed by inspection** (opened via openslide, 44,023×9,616 px, 3 pyramid levels). The other 4 patients have zero slide images locally.

### c) Omics data — by specific type, patient coverage confirmed via manifest cross-reference
| Omic type | Patients covered | Format | Footprint |
|---|---|---|---|
| Gene-level copy number | 5/5 (KO,KP,KQ,KR,KT) | TSV | ~3.4 MB × ~3 variants (raw/ascat2/ascat3/absolute-liftover) per patient, ~40 MB total |
| Copy number segments | 5/5 | TSV (`.seg.txt`) — two pipelines present: GDC `wgs_gdc_realn` segments and an older Affymetrix SNP6 array pipeline (`HERMS_p_TCGAb...` files) | ~10-130 KB per file |
| Mutation (somatic) | 4/5 (KP,KQ,KR,KT — **KO missing**) | MAF, gzip-compressed | 27-125 KB per file |
| Methylation | 3/5 (KP,KQ,KR — **KO,KT missing**) | Plain text beta-values + raw `.idat` (Illumina array raw intensity, Red/Grn channel pairs) | ~13 MB (beta-values) + ~8 MB×2 (idat) per patient |
| miRNA expression | 2/5 (KQ,KR — **KP,KO,KT missing**) | Plain text, both isoform-level and mature-miRNA-level files present | 50-390 KB per file |
| Gene expression (RNA-seq) | 4/5 (KO,KP,KQ,KR — **KT missing**) | TSV | ~4.2 MB per patient — see Check 2 for full detail |
| Protein (RPPA) | 3/5 (KO,KQ,KR — **KP,KT missing**; KP has no RPPA data at all per GDC, not just a local gap) | TSV | ~24 KB per file |

All counts **confirmed by inspection** against `manifest.json` and matched to files actually present on disk (not just listed in the manifest — several manifest entries for methylation/miRNA/mutation are NOT backed by a file on disk, and are excluded from the counts above).

### d) Clinical text / clinical metadata — two distinct local sources, very different coverage
1. **Per-patient XML** (Clinical, Biospecimen, SSF forms): 5/5 patients, one clinical + one biospecimen + one SSF XML each = 15 files. **Confirmed by inspection.**
2. **Cohort-wide legacy TCGA BCR TSV bundle** (`nationwidechildrens.org_clinical_patient_blca.txt` and ~15 sibling files: biospecimen_sample, biospecimen_aliquot, clinical_drug, clinical_follow_up, etc.): **these cover the full 412-patient TCGA-BLCA cohort, not just our 5 local patients** — **Confirmed by inspection** (opened the file, counted 412 unique `bcr_patient_barcode` values). This is a materially larger clinical resource than the 5-patient framing suggests.
3. **Local Postgres DB** (`minds` container, MINDS-ingested GDC clinical schema): also covers the full 412-patient cohort (10 tables: clinical, follow_up, family_history, exposure, sample, portion, analyte, aliquot, slide, pathology_detail). **Confirmed by inspection** (live SQL query, `SELECT DISTINCT project_project_id` → only `TCGA-BLCA`, no other project).

---

## CHECK 2 — Transcriptomics specifically

**Confirmed present.** Opened one file directly (`58c2b884-...rna_seq.augmented_star_gene_counts.tsv`) rather than inferring from the filename.

- **Format**: plain TSV, GENCODE v36 gene model (stated in a `#` header comment).
- **Columns** (confirmed by reading the header row): `gene_id, gene_name, gene_type, unstranded, stranded_first, stranded_second, tpm_unstranded, fpkm_unstranded, fpkm_uq_unstranded` — it contains **raw counts, TPM, and FPKM simultaneously**, not just one.
- **Row count**: 60,666 lines (~60,660 genes after 4 header/summary rows for unmapped/multimapping/no-feature/ambiguous read counts, which are STAR alignment QC stats, not genes).
- **Patient coverage**: 4 of 5 local patients — `TCGA-2F-A9KQ`, `TCGA-2F-A9KP`, `TCGA-2F-A9KR`, `TCGA-2F-A9KO`. **`TCGA-2F-A9KT` has no RNA-seq file locally.**
- **Footprint**: ~4.2 MB per patient file, ~17 MB total across the 4 patients.

---

## CHECK 3 — Muscle-invasive vs. non-muscle-invasive split

Two local clinical sources give **materially different pictures** — reporting both rather than picking one silently.

### Source 1: Legacy TCGA BCR file (`nationwidechildrens.org_clinical_patient_blca.txt`), 412 patients, one row per patient
**Confirmed by inspection** — field name is `ajcc_tumor_pathologic_pt` (column 47). Also present: `noninvasive_bladder_history` (col 14 — a patient's *prior history* of NMIBC before their current tumor, not the current tumor's stage), `ajcc_pathologic_tumor_stage` (col 58, overall stage), `neoplasm_histologic_grade` (col 75).

Distribution (T-stage, all 412 patients, single value per patient):
| T-stage | Count | | T-stage | Count |
|---|---|---|---|---|
| T3b | 82 | | T2a | 26 |
| T3a | 71 | | T1 | 3 |
| T2b | 56 | | TX | 1 |
| T4a | 43 | | T0 | 1 |
| T3 | 43 | | Not Available | 32 |
| T2 | 38 | | **Ta / Tis** | **0 / 0** |
| T4 | 11 | | | |
| T4b | 5 | | | |

Muscle-invasive (T2+): **375/412 (91.0%)**. Non-muscle-invasive (Ta/T1/Tis): **3/412 (0.7%)**, and zero patients at Ta or Tis specifically.

### Source 2: Local Postgres DB (GDC-modern schema), `diagnoses_ajcc_pathologic_t`, 412 patients, multiple rows per patient
**Confirmed by inspection** (live query). This field is messier: **112 of 385 patients with any T-stage value (29%) have more than one distinct T-stage recorded** across different diagnosis rows for the same patient (e.g., one patient shows `[T1, T2a]`, another `[Tis, TX, T3]`) — reflecting multiple diagnosis/staging events per patient in GDC's data model, not a data error. Taking one (arbitrary, first-seen) value per patient: Ta=4, Tis=1, T1=21+T1a=6+T1b=1=28 in total non-muscle-invasive-coded values — notably *not zero* the way Source 1 was, but this reflects the ambiguity above, not a clean second opinion.

### Verdict
**Base the practical answer on Source 1** (single canonical value per patient, no ambiguity): **this dataset, as downloaded, is effectively muscle-invasive-only.** 91% of patients are T2+, and only 3 patients (0.7%) are flagged as T1, with zero Ta/Tis patients — nowhere near enough for a held-out non-muscle-invasive test set. Source 2's multi-valued ambiguity (29% of patients with conflicting T-stage across rows) is itself worth flagging to whoever builds the invasion-based split: if a modern-GDC-schema pipeline is used to define this split downstream, it needs a rule for resolving that ambiguity (e.g., "most severe stage" vs. "first recorded"), since different resolution rules will give different NMIBC counts. This finding is based entirely on the local files — no external literature was consulted.

---

## CHECK 4 — TCGA-BRCA

**Not found locally**, confirmed two ways:
1. Filesystem search (`find`, `grep`) across the entire project for any BRCA/breast-cancer-named file or folder: only incidental mentions inside MINDS' own test fixtures and doc-search index (not actual data) — **Confirmed by inspection** these are not data files.
2. Local Postgres DB: `SELECT DISTINCT project_project_id FROM clinical` returns only `TCGA-BLCA` — **Confirmed by inspection** (live query) — no BRCA project was ever ingested into this database.

No modality inventory or schema comparison is possible — there is nothing to compare.

---

## Summary of tagging discipline used
- Every patient/file count above was derived by opening `manifest.json` and/or the raw files directly, or by running a live SQL query against the local Postgres DB — all marked **Confirmed by inspection**.
- The only "not found" claims (radiology, BRCA) are based on exhaustive filesystem search plus a DB query returning an empty/single-value result, not on absence of a folder name.
- No claim in this report rests on filename inference alone.

---

## Follow-up — TCGA-BRCA online availability & MINDS feasibility (not yet executed)

Asked as a follow-up after Check 4 confirmed no local BRCA data: can TCGA-BRCA be found online, and can MINDS pull a partial sample the way it did for BLCA?

- **TCGA-BRCA is live on GDC** — one of the largest TCGA projects (~1,098 patients). This is a statement of general knowledge about GDC's public catalog, not something inspected locally.
- **Yes, MINDS can pull a partial sample**, reusing the same workaround built for BLCA in the first session: `med_minds.update()` still has no project-level scoping (it would otherwise try to pull all of GDC), so the plan is to call GDC's `clinical_tar`/`biospecimen_tar` endpoints directly filtered to `TCGA-BRCA`, load the result through MINDS' own `DatabaseManager.update()`, then use `build_cohort()` + `.download()` for a handful of patients — checking file sizes before pulling anything, same storage discipline as before (WSI will dominate size, same as it did for BLCA).
- **Caveat flagged**: doing this would add TCGA-BRCA as a second project inside the same local Postgres DB (`minds` container) alongside TCGA-BLCA. MINDS' schema is project-agnostic (a `project_project_id` column distinguishes rows), so this is safe, but it means "the local DB" would then hold two projects, not one.

**Status: proposed, not yet run.** No BRCA data has been downloaded or ingested as of this report. Awaiting go-ahead before executing.
