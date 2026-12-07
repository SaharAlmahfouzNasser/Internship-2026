"""Clinical text serialization: one natural-language description per patient, built from the cBioPortal clinical tables.

Three tiers (each includes the one before it):
  base      the 12 fields used for the first GatorTron embeddings (reproduces the original sentence exactly)
  rich      adds informative fields available at diagnosis / surgery that are only weakly tied to the tissue source site
  extended  adds fields that are informative but are strong proxies for the site, the era, or institutional practice
            (free-text occupation / family history / anatomical subsite, diagnosis year, lymph-node counts, performance scores)
Never used, whatever the tier: outcome and follow-up fields (survival, tumor status, new tumor events, treatment response, days to
death / follow-up), the tissue source site itself, identifiers, dates and study-administration fields.
Post-surgical treatment (adjuvant radiation / drug therapy) is available only through include_post_surgery=True, because it is a
consequence of risk assessment and can leak prognostic information into a survival model.
"""
from pathlib import Path

import numpy as np
import pandas as pd

PLACEHOLDERS = {"", "[Not Available]", "[Not Applicable]", "[Unknown]", "[Discrepancy]", "[Not Reported]", "[Not Evaluated]", "nan", "NaN"}

# TCGA coding of TOBACCO_SMOKING_HISTORY_INDICATOR (the table stores only the number). Check against the TCGA/GDC clinical dictionary
# before relying on it; the counts (111 / 89 / 114 / 72 / 12) are plausible for bladder cancer.
SMOKING_MAP = {"1": "lifelong non-smoker", "2": "current smoker", "3": "current reformed smoker for more than 15 years",
               "4": "current reformed smoker for 15 years or less", "5": "current reformed smoker, duration not specified"}
UNINFORMATIVE = {"Other method, specify:"}

# columns that must never reach the text (checked by assert_no_leakage)
NEVER_USE = {
    "OS_STATUS", "OS_MONTHS", "DFS_STATUS", "DFS_MONTHS", "DAYS_TO_DEATH", "DAYS_TO_LAST_FOLLOWUP", "TUMOR_STATUS",
    "NEW_TUMOR_EVENT_AFTER_INITIAL_TREATMENT", "TREATMENT_OUTCOME_FIRST_COURSE", "TX_90DAYS_POST_RESECTION",
    "TX_COMPLETE_RESPONSE", "TX_INDUCTION_COURSES_INDICATOR", "TX_MAINTENANCE_COURSES_INDICATOR", "TIME_TO_COMPLETE_RESPONSE",
    "TISSUE_SOURCE_SITE", "PATIENT_ID", "OTHER_PATIENT_ID", "FORM_COMPLETION_DATE", "DAYS_TO_INITIAL_PATHOLOGIC_DIAGNOSIS",
    "PROSPECTIVE_COLLECTION", "RETROSPECTIVE_COLLECTION", "INFORMED_CONSENT_VERIFIED", "PROJECT_CODE", "DISEASE_CODE",
    "PATHOLOGY_REPORT_FILE_NAME", "PATHOLOGY_REPORT_UUID", "OTHER_SAMPLE_ID", "SAMPLE_ID",
}
POST_SURGERY = {"RADIATION_TREATMENT_ADJUVANT", "PHARMACEUTICAL_TX_ADJUVANT"}


def load_clinical(cbio_dir):
    """Patient table plus the two useful sample-level fields; one row per patient (Primary sample preferred)."""
    cbio_dir = Path(cbio_dir)
    p = pd.read_csv(cbio_dir / "data_clinical_patient.txt", sep="\t", comment="#", low_memory=False)
    s = pd.read_csv(cbio_dir / "data_clinical_sample.txt", sep="\t", comment="#", low_memory=False)
    s = s.sort_values("SAMPLE_TYPE", key=lambda x: x != "Primary").drop_duplicates("PATIENT_ID", keep="first")
    return p.merge(s[["PATIENT_ID", "SAMPLE_TYPE", "TMB_NONSYNONYMOUS"]], on="PATIENT_ID", how="left")


def val(row, col):
    v = row.get(col)
    if v is None or (not isinstance(v, str) and pd.isna(v)):
        return None
    v = str(v).strip()
    return None if v in PLACEHOLDERS else v


def _num(row, col):
    v = val(row, col)
    try:
        return float(v) if v is not None else None
    except ValueError:
        return None


def _tnm(value, letter):
    if value is None:
        return None
    return value if value.upper().startswith(letter) else f"{letter}{value}"


def _lc(v):
    return v.lower() if v is not None else None


def serialize(row, tier="rich", include_post_surgery=False):
    """One sentence-per-section description. Missing fields are simply left out."""
    assert tier in ("base", "rich", "extended")
    rich, ext = tier in ("rich", "extended"), tier == "extended"
    parts = []

    # ---- demographics
    age, sex, race = _num(row, "AGE"), val(row, "SEX"), val(row, "RACE")
    demo = f"{int(age)}-year-old" if age is not None else ""
    demo += f" {sex}" if sex else ""
    demo += f", race {race}" if race else ""
    if rich:
        eth = val(row, "ETHNICITY")
        demo += f", ethnicity {eth}" if eth else ""
        h, w = _num(row, "HEIGHT"), _num(row, "WEIGHT")
        if h and w and 120 <= h <= 220 and 30 <= w <= 250:
            demo += f", BMI {w / (h / 100) ** 2:.1f}"
    if demo.strip():
        parts.append(f"Patient is a {demo.strip()}.")

    # ---- lifestyle and history (rich)
    if rich:
        hist = []
        smoking, pack = val(row, "TOBACCO_SMOKING_HISTORY_INDICATOR"), _num(row, "SMOKING_PACK_YEARS")
        if smoking:
            hist.append(f"smoking history: {SMOKING_MAP.get(smoking, smoking)}")
        if pack is not None:
            hist.append(f"{pack:g} pack-years")
        if hist:
            parts.append("Lifestyle: " + ", ".join(hist) + ".")
        prior = []
        for col, label in (("HISTORY_OTHER_MALIGNANCY", "history of other malignancy"),
                           ("HISTORY_NEOADJUVANT_TRTYN", "neoadjuvant treatment before surgery"),
                           ("NONINVASIVE_BLADDER_HISTORY", "history of non-invasive bladder cancer"),
                           ("INCIDENTAL_PROSTATE_CANCER", "incidental prostate cancer")):
            v = val(row, col)
            if v:
                prior.append(f"{label}: {_lc(v)}")
        v = val(row, "NONINVASIVE_BLADDER_CA_TX_TYPE")
        if v:
            prior.append(f"prior non-invasive bladder cancer treatment: {_lc(v)}")
        if prior:
            parts.append("History: " + "; ".join(prior) + ".")
        if ext:
            fam, occ = val(row, "FAMILY_HISTORY_CANCER_TYPE"), val(row, "OCCUPATION_PRIMARY")
            occx = val(row, "OCCUPATION_PRIMARY_CHEMICAL_EXPOSURE")
            extra = []
            if fam:
                extra.append(f"family history of cancer: {_lc(fam)}")
            if occ:
                extra.append(f"primary occupation: {_lc(occ)}")
            if occx:
                extra.append(f"occupational chemical exposure: {_lc(occx)}")
            if extra:
                parts.append("Background: " + "; ".join(extra) + ".")

    # ---- diagnosis
    subtype = val(row, "HISTOLOGICAL_SUBTYPE")
    dx = "Diagnosed with" + (f" {subtype}" if subtype else "") + " bladder urothelial carcinoma"
    if rich:
        codes = []
        icdo, icd10 = val(row, "ICD_O_3_HISTOLOGY"), val(row, "ICD_10")
        if icdo:
            codes.append(f"ICD-O-3 histology {icdo}")
        if icd10:
            codes.append(f"ICD-10 {icd10}")
        if codes:
            dx += " (" + "; ".join(codes) + ")"
    if ext:
        site, year = val(row, "PRIMARY_SITE_PATIENT"), val(row, "INITIAL_PATHOLOGIC_DX_YEAR")
        dx += f", primary site {_lc(site)}" if site else ""
        dx += f", diagnosed in {year}" if year else ""
    parts.append(dx + ".")

    # ---- staging and pathology
    stage, grade = val(row, "AJCC_PATHOLOGIC_TUMOR_STAGE"), val(row, "GRADE")
    tnm = [x for x in (_tnm(val(row, "AJCC_TUMOR_PATHOLOGIC_PT"), "T"), _tnm(val(row, "AJCC_NODES_PATHOLOGIC_PN"), "N"),
                       _tnm(val(row, "AJCC_METASTASIS_PATHOLOGIC_PM"), "M")) if x]
    bits = []
    if stage:
        bits.append(f"AJCC stage {stage}")
    if tnm:
        bits.append("(" + " ".join(tnm) + ")")
    if grade:
        bits.append(f"tumor grade {grade}")
    if bits:
        parts.append(" ".join(bits) + ".")
    if rich:
        path = []
        for col, label in (("ANGIOLYMPHATIC_INVASION", "angiolymphatic invasion"), ("LYMPH_NODES_EXAMINED", "lymph nodes examined"),
                           ("EXTRACAPSULAR_EXTENSION", "extracapsular extension")):
            v = val(row, col)
            if v:
                path.append(f"{label}: {_lc(v)}")
        pos = _num(row, "LYMPH_NODES_EXAMINED_HE_COUNT")
        if pos is not None:
            path.append(f"positive lymph nodes by H&E: {pos:g}")
        if ext:
            n_ex = _num(row, "LYMPH_NODE_EXAMINED_COUNT")
            if n_ex is not None:
                path.append(f"{n_ex:g} lymph nodes examined")
            ms = val(row, "METASTATIC_SITE_PATIENT")
            if ms:
                path.append(f"metastatic site: {_lc(ms)}")
            ct = val(row, "CLIN_T_STAGE")
            if ct:
                path.append(f"clinical T stage {ct}")
        if path:
            parts.append("Pathology: " + "; ".join(path) + ".")
        if ext:
            perf = []
            for col, label in (("KARNOFSKY_PERFORMANCE_SCORE", "Karnofsky performance score"), ("ECOG_SCORE", "ECOG score")):
                v = val(row, col)
                if v:
                    perf.append(f"{label} {v}")
            if perf:
                parts.append("Performance status: " + ", ".join(perf) + ".")

    # ---- sample, mutational burden, smoking (base ordering kept for the base tier)
    sample_type = val(row, "SAMPLE_TYPE")
    if sample_type and sample_type != "Primary":
        parts.append(f"Sample collected from a {sample_type.lower()} site.")
    if rich:
        proc = val(row, "METHOD_OF_INITIAL_SAMPLE_PROCUREMENT")
        if proc and proc not in UNINFORMATIVE:
            parts.append(f"Initial tumor sample obtained by {_lc(proc)}.")
    tmb = _num(row, "TMB_NONSYNONYMOUS")
    if tmb is not None:
        parts.append(f"Tumor mutational burden: {tmb:.1f} mutations/Mb.")
    if not rich:
        smoking = val(row, "TOBACCO_SMOKING_HISTORY_INDICATOR")
        if smoking:
            parts.append(f"Smoking history: {smoking}.")

    if include_post_surgery:
        post = []
        for col, label in (("RADIATION_TREATMENT_ADJUVANT", "adjuvant radiation"), ("PHARMACEUTICAL_TX_ADJUVANT", "adjuvant drug therapy")):
            v = val(row, col)
            if v:
                post.append(f"{label}: {_lc(v)}")
        if post:
            parts.append("After surgery: " + "; ".join(post) + ".")
    return " ".join(parts)


def build_texts(clin, tier="rich", include_post_surgery=False):
    return pd.Series([serialize(r, tier, include_post_surgery) for _, r in clin.iterrows()], index=clin["PATIENT_ID"].values, name=tier)


def assert_no_leakage(source=None):
    """Static check: no forbidden column name appears as a quoted column in this module's serialize() code."""
    import inspect
    code = inspect.getsource(serialize)
    bad = [c for c in NEVER_USE if f'"{c}"' in code]
    assert not bad, f"forbidden columns used in serialize(): {bad}"
    return True


def field_site_association(clin, columns):
    """Normalized mutual information between each field and the tissue source site (0 = unrelated, 1 = identical);
    being missing counts as a value. A high value marks a field that mostly says where the patient was treated."""
    from sklearn.metrics import normalized_mutual_info_score as nmi
    site = clin["PATIENT_ID"].str[5:7]
    rows = []
    for c in columns:
        raw = clin[c]
        x = pd.to_numeric(raw, errors="coerce")
        if x.notna().sum() > 0.5 * raw.notna().sum() and raw.nunique() > 8:
            v = pd.Series("MISSING", index=clin.index)
            ok = x.notna()
            if ok.sum() > 5:
                v[ok] = np.minimum((x[ok].rank(pct=True) * 5).astype(int), 4).astype(str)
        else:
            s = raw.astype(str)
            v = s.where(~s.isin(PLACEHOLDERS), "MISSING")
        rows.append({"field": c, "present": round(float((v != "MISSING").mean()), 2), "n_values": int(v.nunique()),
                     "nmi_with_site": round(float(nmi(site, v)), 3)})
    return pd.DataFrame(rows).sort_values("nmi_with_site", ascending=False)


# fields behind each tier (for display and auditing)
TIER_FIELDS = {
    "base": ["AGE", "SEX", "RACE", "HISTOLOGICAL_SUBTYPE", "AJCC_PATHOLOGIC_TUMOR_STAGE", "AJCC_TUMOR_PATHOLOGIC_PT",
             "AJCC_NODES_PATHOLOGIC_PN", "AJCC_METASTASIS_PATHOLOGIC_PM", "GRADE", "TOBACCO_SMOKING_HISTORY_INDICATOR",
             "SAMPLE_TYPE", "TMB_NONSYNONYMOUS"],
    "rich (added)": ["ETHNICITY", "HEIGHT", "WEIGHT", "SMOKING_PACK_YEARS", "HISTORY_OTHER_MALIGNANCY", "HISTORY_NEOADJUVANT_TRTYN",
                     "NONINVASIVE_BLADDER_HISTORY", "NONINVASIVE_BLADDER_CA_TX_TYPE", "INCIDENTAL_PROSTATE_CANCER",
                     "ICD_O_3_HISTOLOGY", "ICD_10", "ANGIOLYMPHATIC_INVASION", "LYMPH_NODES_EXAMINED",
                     "LYMPH_NODES_EXAMINED_HE_COUNT", "EXTRACAPSULAR_EXTENSION", "METHOD_OF_INITIAL_SAMPLE_PROCUREMENT"],
    "extended (added; site-proxy-prone)": ["FAMILY_HISTORY_CANCER_TYPE", "OCCUPATION_PRIMARY", "OCCUPATION_PRIMARY_CHEMICAL_EXPOSURE",
                                           "PRIMARY_SITE_PATIENT", "INITIAL_PATHOLOGIC_DX_YEAR", "LYMPH_NODE_EXAMINED_COUNT",
                                           "METASTATIC_SITE_PATIENT", "CLIN_T_STAGE", "KARNOFSKY_PERFORMANCE_SCORE", "ECOG_SCORE"],
    "post-surgery (off by default)": sorted(POST_SURGERY),
}
