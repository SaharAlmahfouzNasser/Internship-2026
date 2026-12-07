# IDC v3 Radiology Sizing (TCGA-BLCA) + Shared BLCA/BRCA Clinical Schema

Both parts are read-only. No files were downloaded in either part.

---

## PART 1 — TCGA-BLCA radiology via IDC v3 (metadata/sizing only)

### a) API structure and med-minds compatibility

**Confirmed by inspection**: `med_minds`' own code (`MINDS/app/med_minds/aggregator.py:68`) hardcodes `IDC_BASE_URL = "https://api.imaging.datacommons.cancer.gov/v2"`, and every IDC call in that file (`idc_files()`) is built around v2's specific endpoints (`/cohorts/manifest/preview`, `/cohorts/query/preview`) and response shape (`manifest_data` key). IDC v3 uses a completely different structure — a single SQL endpoint (`/v3/sql`) that takes a `{"sql": "..."}` body and returns `{columns, rows}` — not just a different base URL.

**This is not a one-line URL swap.** Pointing med-minds at v3 would require rewriting the request/response handling in `idc_files()`, not just changing a constant. Per your instruction, **I did not modify med-minds' source** — all queries below were made as standalone calls directly against `https://api.imaging.datacommons.cancer.gov/v3/sql`, the same approach used in earlier sessions. No new authentication, SDK, or setup was required — this is the same public, unauthenticated endpoint already used successfully before. **No blocker to report.**

### b) Per-patient series query — all 44 series returned, none are radiology

Queried the `index` table filtered to `collection_id = 'tcga_blca'` and our 5 patient IDs. **Confirmed by inspection** (live query, full result inspected, not sampled):

| Patient | Any imaging? | Modalities present | Series count | Instances per series | Total size |
|---|---|---|---|---|---|
| TCGA-2F-A9KQ | Yes, but not radiology | SM (3), SEG (4), ANN (1) | 8 | 1-5 | ~3.06 GB |
| TCGA-2F-A9KR | Yes, but not radiology | SM (2), SEG (3), ANN (1) | 6 | 1-5 | ~5.27 GB |
| TCGA-2F-A9KP | Yes, but not radiology | SM (3), SEG (6), ANN (2) | 11 | 1-5 | ~9.15 GB |
| TCGA-2F-A9KO | Yes, but not radiology | SM (3), SEG (4), ANN (1) | 8 | 1-5 | ~5.46 GB |
| TCGA-2F-A9KT | Yes, but not radiology | SM (3), SEG (6), ANN (2) | 11 | 1-5 | ~10.67 GB |

**Every single series across all 5 patients is SM (Slide Microscopy — this is IDC's copy of the same WSI already on disk from GDC), SEG (segmentation masks derived from those slides), or ANN (bulk annotations, also slide-derived).** Zero CT, MR, PT, or any cross-sectional radiology modality exists for any of these 5 patients in IDC. This directly confirms and extends the prior session's SEG finding (KR/KP) — those SEG objects are pathology-slide-derived annotations, not radiology, consistent with what Task 6 found for the full 412-patient cohort (only 120/412 BLCA patients have any real radiology at all, predominantly CT).

**Exhaustive check**: also queried IDC for whether these 5 patient IDs appear under *any* collection besides `tcga_blca` — they do not. This isn't a matter of looking in the wrong collection.

### c) "If we picked one patient" — moot, because none qualify

**There is no patient among our 5 with actual radiology imaging to pick.** The question "is the download size small enough for a laptop" doesn't apply — the answer isn't "yes, small" or "no, too big," it's **zero available**. The sizes above (3-10.7 GB per patient) are for SM/SEG/ANN data we've already established isn't what "radiology imaging" means here — and notably, even that non-radiology imaging data is far larger than the ~75MB-per-patient footprint used for other modalities, for context if it ever becomes relevant.

To get real CT/MR for TCGA-BLCA patients, per Task 6's cohort-wide finding, you'd need to query the 120 (of 412) patients in the full cohort who do have radiology — none of which are among our current 5-patient sample.

### d) No downloads attempted, as instructed. This was purely metadata/sizing.

---

## PART 2 — Common clinical schema between TCGA-BLCA and TCGA-BRCA

Compared `nationwidechildrens.org_clinical_patient_blca.txt` (80 columns) and `nationwidechildrens.org_clinical_patient_brca.txt` (112 columns) — both already on disk from the prior session's downloads. **Confirmed by inspection** (header rows read directly, full column lists diffed programmatically, not spot-checked).

### a) Confirmed common columns — identical name in both files (47 total)

```
age_at_diagnosis                         icd_o_3_site
ajcc_metastasis_pathologic_pm            informed_consent_verified
ajcc_nodes_pathologic_pn                 initial_pathologic_dx_year
ajcc_pathologic_tumor_stage              last_contact_days_to
ajcc_staging_edition                     lymph_nodes_examined
ajcc_tumor_pathologic_pt                 lymph_nodes_examined_count
anatomic_neoplasm_subdivision            lymph_nodes_examined_he_count
bcr_patient_barcode                      metastasis_site
bcr_patient_uuid                         method_initial_path_dx
birth_days_to                            method_initial_path_dx_other
clinical_M                               new_tumor_event_dx_indicator
clinical_N                               patient_id
clinical_T                               pharmaceutical_tx_adjuvant
clinical_stage                           project_code
days_to_initial_pathologic_diagnosis     prospective_collection
death_days_to                            race
disease_code                             radiation_treatment_adjuvant
ethnicity                                retrospective_collection
extranodal_involvement                   stage_other
form_completion_date                     tissue_source_site
gender                                   tumor_status
histological_type                        tumor_tissue_site
history_neoadjuvant_treatment            vital_status
history_other_malignancy
icd_10
icd_o_3_histology
```

This is the safe, ready-to-use shared schema for any pipeline step needing identical fields across both cancer types (demographics, AJCC staging fields, vital status/follow-up timing, and consent/administrative fields).

### b) Possible equivalent, different name — flagged separately, not included above

Only **one** pair was found that plausibly represents the same underlying concept under different names:

| BLCA field | BRCA field | Note |
|---|---|---|
| `metastatic_site_other` | `metastasis_site_other` | Both are free-text "other" fields paired with a metastasis-site value; naming variant only (metastatic vs. metastasis) |

**Everything else unique to each file is genuinely cancer-type-specific, not a naming mismatch of a shared concept** — checked deliberately rather than assumed:
- BLCA-only fields are almost entirely bladder-specific: BCG treatment history (`bcg_tx_*`), muscle-invasion history (`noninvasive_bladder_*`), and performance-status scores (`karnofsky_score`, `ecog_score`) that BRCA's file doesn't capture at all.
- BRCA-only fields are almost entirely breast-specific biomarker assays with no bladder-cancer equivalent: ER/PR/HER2 status and scoring (`er_status_by_ihc`, `her2_fish_status`, `pr_positivity_scale_used`, etc.), menopause status, and surgical margin fields.
- `neoplasm_histologic_grade` (BLCA) and BRCA's surgical/margin fields were specifically checked for a cross-file counterpart and found to have none — BRCA's legacy file simply doesn't carry a grade field in this bundle, and BLCA's doesn't carry margin/surgical-procedure fields.

### c) Reference table for pipeline use

**Use the 47-column list in (a) as the canonical shared clinical schema.** Add `metastatic_site_other`/`metastasis_site_other` as a manually-mapped pair if that specific field is needed cross-project — treat it as one field with two source names, not as two separate fields. Do not assume any other BLCA-only or BRCA-only field has a hidden counterpart in the other project; the ones checked above were confirmed absent, not just unmatched by name.
