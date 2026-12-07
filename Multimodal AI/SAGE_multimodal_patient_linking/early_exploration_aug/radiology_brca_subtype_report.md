# Radiology Investigation, TCGA-BRCA Pull, and Molecular Subtype Check

Follow-up to `local_dataset_inventory_report.md`. All Part 1 and Part 3 findings are read-only. Part 2 involved real downloads via MINDS, executed with your go-ahead.

---

## PART 1 — Prior radiology find: located, and it's not what a fresh search would suggest

### a-b) Session history check

Checked `~/.claude/projects/-Users-<user>-Agentic-AI-Internship/` — this machine retains prior Claude Code session transcripts as `.jsonl` files. Found two prior sessions predating this one and grepped both for DICOM/NIfTI/TCIA/IDC references. **Confirmed by inspection** (read the actual transcript text, not just filenames):

> *"Yes — the BLCA cohort has real IDC-linked data, separate from the GDC WSI files, but it predates this session. The manifest from the earlier session has genuine `"source": "IDC"` SEG (segmentation) DICOM series for 2 of 5 patients (`TCGA-2F-A9KR`, `TCGA-2F-A9KP`), collection `tcga_blca`, hosted on `gs://idc-open-data/...`. Since this had to have come through the now-dead v2 endpoint, the v2 API was working when that manifest was generated and has since been shut off."*

**This is a `DICOM SEG` (segmentation mask) reference, not raw CT/MR radiology pixel data.** SEG objects are derived annotation overlays that point back to an underlying image series — a genuinely different thing from the CT/MR series itself. Exact detail, pulled directly from the still-existing `data/blca5/manifest.json` (**confirmed by inspection**, re-opened just now):

| Patient | SEG series count | Source | Example GCS path |
|---|---|---|---|
| `TCGA-2F-A9KR` | 7 | IDC | `gs://idc-open-data/bd84cef6-3399-4efc-a904-ab403b2ba208/4e7fba96-acea-481e-81ac-319e197a2ba9.dcm` |
| `TCGA-2F-A9KP` | 14 | IDC | `gs://idc-open-data/c76481de-9881-484b-9f69-87f8506d3812/7bbf7e23-abd4-415a-9714-806de51f364b.dcm` |

Source is **IDC** (Imaging Data Commons), not TCIA — files live on Google Cloud Storage (`gs://idc-open-data/...`), not the AWS S3 bucket used for the earlier lung-phantom smoke test.

**This metadata was reachable only through IDC's now-dead v2 API.** A prior session confirmed `IDC_BASE_URL=".../v2"` (hardcoded in med-minds) now returns `410 Gone` ("IDC v2 API has been deprecated, replaced by v3") — the manifest entries above are a snapshot from before that shutdown, not something reproducible today via the same code path.

### c) Is the actual DICOM data on disk anywhere?

**No.** Ran a full filesystem search (root of the disk, not just this project) for `.dcm`/`.nii`/`.nii.gz` files, and separately for any file/path containing any of the 5 patient IDs. **Confirmed by inspection** (search actually executed, not inferred):

```
find / -xdev \( -iname "*.dcm" -o -iname "*.nii" -o -iname "*.nii.gz" \) ...
```
Results: only our own two phantom smoke-test files (`radiology_smoke_test/lung_phantom_ct_slice.dcm`, `idc_smoke_test/lung_phantom_seg.dcm` — unrelated public IDC test data, not BLCA patients) and unrelated OpenCV test fixtures. Zero hits for any of the 5 patient IDs anywhere on the machine.

### d) Verdict

**The earlier find was a metadata reference only — 21 SEG series across 2 patients, sourced from IDC, never downloaded, and now unreachable through med-minds' own code because IDC v2 is dead.** No raw radiology imaging (DICOM CT/MR pixel data) was ever found or downloaded in any prior session. This is consistent with, and now more precise than, the "Not found locally" conclusion from the earlier inventory report.

**Fallback not triggered** — the prior find was located via session history, so the TCIA fallback plan was not needed. No TCIA/imaging download was attempted.

---

## PART 2 — TCGA-BRCA MINDS pull (executed)

### a) Clinical/biospecimen ingestion
Called GDC's `clinical_tar`/`biospecimen_tar` endpoints filtered to `TCGA-BRCA`, loaded through MINDS' `DatabaseManager.update()`. **Confirmed by inspection** (ran it, watched it complete): 101.5s for 51,250 rows across 10 tables (vs. BLCA's 19.3s / ~17,167 rows — roughly 3x the rows, but took ~5x longer; this run was visibly I/O-wait bound between individual row-insert round-trips rather than CPU-bound, worth knowing if this gets repeated for larger cohorts).

**Postgres now holds two projects**, confirmed live:
```
project_project_id | n
TCGA-BLCA           | 412
TCGA-BRCA           | 1098
```
This is expected, not an error — `project_project_id` distinguishes rows, per the plan.

### b) 5-patient sample — sizes checked before downloading, oversized files flagged not pulled

Patients: `TCGA-4H-AAAK`, `TCGA-3C-AALI`, `TCGA-3C-AAAU`, `TCGA-3C-AALK`, `TCGA-3C-AALJ`.

Manifest check (metadata only) found **4 WSI files over 500MB** — flagged, not silently pulled:

| Patient | Slide Image total | Largest single file |
|---|---|---|
| TCGA-4H-AAAK | 1223 MB | 970 MB |
| TCGA-3C-AALI | 3739 MB | 1983 MB |
| TCGA-3C-AALK | 2134 MB | 1688 MB |
| TCGA-3C-AALJ | 3848 MB | 1786 MB |
| TCGA-3C-AAAU | 475 MB | 475 MB (under threshold, still excluded for consistency) |

Total across all 5 patients including WSI: 11.42 GB. **Downloaded everything except Slide Image** (same approach as BLCA) — final footprint: **74 MB**, 50 files.

One download stall, same failure mode as BLCA's first attempt: the process hung on IDC's per-patient lookup (same dead-v2-endpoint issue documented in Part 1). Killed the stalled process and extracted the 12 leftover per-file tarballs that had already downloaded but not yet unpacked — no data lost, same recovery procedure used for BLCA.

### d) Modality inventory (BRCA, 5-patient sample) — **Confirmed by inspection** via manifest cross-reference against files actually on disk

| Modality | Patients | Format |
|---|---|---|
| Gene Expression Quantification (RNA-seq) | 3/5 (AAAU, AALI, AALK) | TSV, same GENCODE v36 schema as BLCA — **confirmed present, real transcriptomics data** |
| Methylation | 2/5 (AAAU, AALI) | Plain text beta-values |
| miRNA | 1/5 (AAAU) | Plain text |
| Mutation (MAF) | 0/5 | **Not present in this sample** |
| Protein (RPPA) | 1/5 (AALK) | TSV |
| Pathology report | 1/5 (AAAU) | PDF |
| Slide Image (WSI) | 0/5 | Excluded by design (size) |
| Gene-level copy number | 1/5 (AAAU) | TSV |

Coverage is thinner than the BLCA 5-patient sample across the board — this is a smaller/different random draw of 5 out of 1098 patients, not a BRCA-specific data gap; no inference should be drawn about BRCA's overall completeness from 5 patients.

### e) Full-cohort clinical metadata — same structure as BLCA, confirmed by inspection

The legacy BCR-style bundle (`nationwidechildrens.org_clinical_patient_brca.txt` + ~15 sibling files) arrived automatically as part of the "Clinical Supplement" download, exactly as it did for BLCA (GDC bundles these per-project, not per-case).

- **Patient count**: 1,097 unique `bcr_patient_barcode` values in the legacy file (**confirmed by inspection**) vs. 1,098 in Postgres (off by one — not investigated further, likely one edge-case record; noting the discrepancy rather than picking one silently).
- **Gender**: 1,085 Female / 12 Male.
- **Field count**: 112 columns in the legacy BRCA file vs. 80 in the BLCA equivalent — **schema is not identical between projects**. BRCA has breast-cancer-specific fields not present in BLCA's version (e.g. `menopause_status`, `histologic_diagnosis_other`), confirmed by direct header comparison. Common fields (`gender`, `race`, `vital_status`, `tumor_status`, etc.) use the same names in both, but any pipeline built against BLCA's exact 80-column schema will not directly generalize to BRCA's 112-column version without a mapping step.

---

## PART 3 — Molecular subtype field check (TCGA-BLCA, existing 412-patient data, no new download)

### a) Field search — both local clinical sources

- **Legacy BCR file** (`nationwidechildrens.org_clinical_patient_blca.txt`, 412 patients): keyword search across all 80 column headers for subtype/molecular/classification/basal/luminal/cluster terms found exactly one match — **`histologic_subtype`** (column 41). **Confirmed by inspection.**
- **Postgres GDC-schema `clinical` table** (202 columns): same keyword search found 5 matches, but **all are generic GDC fields unrelated to bladder cancer** — `diagnoses_child_pugh_classification` (liver disease staging), `diagnoses_eln_risk_classification` (leukemia risk), `diagnoses_medulloblastoma_molecular_classification` (brain tumor), `diagnoses_wilms_tumor_histologic_subtype` (kidney tumor). **Confirmed by inspection** — none apply to BLCA; there is no BLCA-relevant molecular/expression subtype column in this table.

### b) `histologic_subtype` distribution (only real match, but not the same thing you're likely looking for)

| Value | Count |
|---|---|
| Non-Papillary | 274 |
| Papillary | 133 |
| Not Available | 4 |
| Discrepancy | 1 |

**Important distinction**: this is a **histologic** subtype (papillary vs. non-papillary growth pattern under the microscope), not the TCGA consensus **molecular/expression** subtype system (basal-squamous, luminal-papillary, luminal-infiltrated, etc.) that the question was actually asking about. No field matching the latter exists in either local clinical source.

### c) Is it derivable from the RNA-seq data instead?

**Not precomputed — but the raw material to compute it exists locally.** We have real RNA-seq gene-expression matrices (GENCODE v36, counts+TPM+FPKM) for 4 of 5 BLCA sample patients. A molecular/expression subtype call is not a value that ships with GDC's clinical export — it's normally produced by running a classifier (e.g., a consensusMIBC-style algorithm) against the expression matrix. That computation was **not run** as part of this check (out of scope — this task was inspection-only). Stating this plainly per your instruction: this is "not precomputed, would require running a classifier against expression data we already have," not "not available."

### d) No external literature was consulted for any part of this check — all findings are from the local clinical/omics files described above.

---

## Summary of tagging discipline
Every claim above is either **Confirmed by inspection** (file opened, query run, search executed) or explicitly marked as a genuine gap ("Not found," "Not precomputed"). No claim rests on filename inference alone.
