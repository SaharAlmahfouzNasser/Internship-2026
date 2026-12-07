"""Extract a fixed set of pathology features from TCGA bladder-cancer pathology reports with the Claude API.

Why: the raw report text is almost perfectly predictable from the tissue source site (balanced accuracy 0.95), so it cannot be
used as an anchor directly. Here every report is reduced to answers from CLOSED vocabularies ("present" / "absent" /
"not_stated", fixed category names), which carry no site-specific wording, and a standardized sentence is built from them.

Design rules
  * extract only what the report explicitly says about the primary bladder tumor; never infer; "not_stated" is always allowed
  * every non-"not_stated" answer carries a short verbatim quote (audit trail)
  * every response is cached to disk (raw text, parsed fields, token usage, request id), so a rerun costs nothing and results
    are inspectable; the model name is pinned in the cache record
  * identifiers are scrubbed with simple patterns before anything is sent (dates, long digit strings, e-mails, phone numbers,
    URLs, "Dr. Name"); this is a heuristic, not a guarantee
Credentials: the Anthropic SDK reads ANTHROPIC_API_KEY (or an `ant auth login` profile). Never put a key in a notebook or file.
Note: claude-opus-5-5 accepts no temperature / top_p / top_k, so runs are not bit-for-bit repeatable; the cache is the record.
"""
import argparse
import json
import re
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd

DEFAULT_MODEL = "claude-opus-5-5"
EFFORT = "medium"
FALLBACK_MODELS = {"claude-fable-5-1", "claude-opus-5-5", "claude-opus-5", "claude-sonnet-5-5"}   # models that accept server-side fallbacks
PRICES = {"claude-opus-5-5": (4.0, 20.0), "claude-sonnet-5-5": (2.0, 10.0), "claude-haiku-5-5": (0.10, 0.50),
          "claude-opus-5": (5.0, 25.0), "claude-fable-5-1": (10.0, 50.0)}                      # USD per million tokens (input, output)

PS = ["present", "absent", "not_stated"]
SCHEMA = {
    "type": "object",
    "properties": {
        "growth_pattern": {"type": "string", "enum": ["papillary", "non_papillary", "both_papillary_and_non_papillary", "not_stated"]},
        "variant_features": {"type": "array", "items": {"type": "string", "enum": [
            "squamous_differentiation", "glandular_differentiation", "micropapillary", "nested", "plasmacytoid", "sarcomatoid",
            "small_cell_neuroendocrine", "lipid_rich", "clear_cell", "other_variant"]}},
        "grade": {"type": "string", "enum": ["low_grade", "high_grade", "not_stated"]},
        "depth_of_invasion": {"type": "string", "enum": [
            "non_invasive", "lamina_propria", "muscularis_propria", "perivesical_tissue", "adjacent_organs", "not_stated"]},
        "carcinoma_in_situ": {"type": "string", "enum": PS},
        "lymphovascular_invasion": {"type": "string", "enum": PS},
        "perineural_invasion": {"type": "string", "enum": PS},
        "necrosis": {"type": "string", "enum": PS},
        "inflammation": {"type": "string", "enum": ["none_or_minimal", "mild", "moderate", "marked", "not_stated"]},
        "margins": {"type": "string", "enum": ["negative", "positive", "not_stated"]},
        "multifocality": {"type": "string", "enum": ["multifocal", "unifocal", "not_stated"]},
        "tumor_size": {"type": "string", "enum": ["under_3_cm", "3_to_5_cm", "over_5_cm", "not_stated"]},
        "lymph_nodes": {"type": "string", "enum": ["no_positive_nodes", "positive_nodes", "not_examined_or_not_stated"]},
        "prostate_involvement": {"type": "string", "enum": PS},
        "specimen": {"type": "string", "enum": ["transurethral_resection", "cystectomy", "biopsy", "other", "not_stated"]},
        "evidence": {"type": "array", "items": {"type": "object", "properties": {
            "field": {"type": "string"}, "quote": {"type": "string"}}, "required": ["field", "quote"], "additionalProperties": False}},
    },
    "required": ["growth_pattern", "variant_features", "grade", "depth_of_invasion", "carcinoma_in_situ", "lymphovascular_invasion",
                 "perineural_invasion", "necrosis", "inflammation", "margins", "multifocality", "tumor_size", "lymph_nodes",
                 "prostate_involvement", "specimen", "evidence"],
    "additionalProperties": False,
}
FIELDS = [k for k in SCHEMA["properties"] if k != "evidence"]

SYSTEM_PROMPT = """You extract structured findings from the text of a pathology report for a patient with bladder urothelial carcinoma. The text was produced by OCR and may contain spelling errors, odd line breaks and administrative content; ignore anything that is not a finding.

Rules:
- Report only what the text explicitly states about the PRIMARY bladder tumor. Never infer or use outside knowledge. If a finding is not stated, use "not_stated" (or "not_examined_or_not_stated" for lymph nodes). Use "absent" or "no_positive_nodes" only when the report explicitly says the feature is absent, not identified or negative.
- If the report covers several specimens (for example a prior resection and a cystectomy), describe the most definitive one (cystectomy over transurethral resection over biopsy) and use "specimen" to say which.
- variant_features lists every variant or divergent differentiation the report names; leave it empty if none is named.
- depth_of_invasion is the deepest invasion stated. "non_invasive" means papillary or in situ disease with no invasion.
- lymph_nodes: "positive_nodes" if any lymph node is reported to contain tumor; "no_positive_nodes" if nodes were examined and all are reported negative.
- For every field you answer with something other than not_stated (and for each variant), add one entry to evidence with the field name and a short VERBATIM quote of at most 20 words from the report. Do not paraphrase in quotes.
Respond only with the JSON object that matches the schema."""

DATE_PATTERNS = [
    r"\b\d{1,2}/\d{1,2}/\d{2,4}\b", r"\b\d{4}-\d{2}-\d{2}\b", r"\b\d{1,2}-\d{1,2}-\d{2,4}\b",
    r"\b(?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Sept|Oct|Nov|Dec)[a-z]*\.?\s+\d{1,2}(?:st|nd|rd|th)?,?\s+\d{2,4}\b",
]
OTHER_PATTERNS = [(r"\b[\w.+-]+@[\w-]+\.[\w.]+\b", "[EMAIL]"), (r"https?://\S+", "[URL]"), (r"\(?\b\d{3}\)?[-.\s]\d{3}[-.\s]\d{4}\b", "[PHONE]"),
                  (r"\b\d{6,}\b", "[NUMBER]"),
                  (r"\b(?:Dr|DR|Doctor)\.?\s+[A-Z][A-Za-z'-]+(?:\s+[A-Z]\.?)?(?:\s+[A-Z][A-Za-z'-]+)?", "[PERSON]")]


def scrub(text):
    """Heuristic removal of dates, long numbers, e-mails, phones, URLs and 'Dr. Name'. Returns (text, number of replacements)."""
    n = 0
    for pat in DATE_PATTERNS:
        text, k = re.subn(pat, "[DATE]", text, flags=re.I)
        n += k
    for pat, rep in OTHER_PATTERNS:
        text, k = re.subn(pat, rep, text)
        n += k
    return text, n


def load_reports(csv_path, patients=None):
    df = pd.read_csv(csv_path)
    df["patient"] = df["patient_filename"].str[:12]
    if patients is not None:
        df = df[df.patient.isin(set(patients))]
    return df.drop_duplicates("patient").reset_index(drop=True)


def _make_client():
    import anthropic
    return anthropic.Anthropic(max_retries=3)


def call_model(client, model, text, use_fallback=None):
    """One request. Returns (response, fallback_used_flag)."""
    kwargs = dict(model=model, max_tokens=16000, system=SYSTEM_PROMPT,
                  messages=[{"role": "user", "content": f"<report>\n{text}\n</report>"}],
                  output_config={"effort": EFFORT, "format": {"type": "json_schema", "schema": SCHEMA}})
    if use_fallback is None:
        use_fallback = model in FALLBACK_MODELS
    if use_fallback:
        return client.beta.messages.create(betas=["server-side-fallback-2026-07-01"], fallbacks="default", **kwargs)
    return client.messages.create(**kwargs)


def extract_one(client, patient, text, model, cache_dir, use_fallback=None):
    f = Path(cache_dir) / f"{patient}.json"
    if f.exists():
        return json.loads(f.read_text())
    clean, n_scrub = scrub(text)
    rec = {"patient": patient, "model": model, "effort": EFFORT, "n_scrubbed": n_scrub, "n_chars_sent": len(clean)}
    t0 = time.time()
    try:
        resp = call_model(client, model, clean, use_fallback)
        rec.update(stop_reason=resp.stop_reason, request_id=getattr(resp, "_request_id", None), model_served=getattr(resp, "model", model),
                   input_tokens=resp.usage.input_tokens, output_tokens=resp.usage.output_tokens)
        txt = next((b.text for b in resp.content if b.type == "text"), "")
        rec["raw"] = txt
        if resp.stop_reason == "refusal":
            rec["status"] = "refusal"
        elif resp.stop_reason == "max_tokens":
            rec["status"] = "truncated"
        else:
            rec["fields"] = json.loads(txt)
            rec["status"] = "ok"
    except Exception as e:                                  # record the failure; a rerun retries it
        rec["status"] = "error"
        rec["error"] = f"{type(e).__name__}: {str(e)[:300]}"
        return rec                                          # not cached, so it is retried next time
    rec["seconds"] = round(time.time() - t0, 1)
    f.write_text(json.dumps(rec))
    return rec


def run(reports, model, cache_dir, workers=6, limit=None, seed=0, client=None):
    """Extract every report (or a seeded random sample of `limit`), cached per patient. Returns a DataFrame of records."""
    Path(cache_dir).mkdir(parents=True, exist_ok=True)
    df = reports if limit is None else reports.sample(min(limit, len(reports)), random_state=seed)
    client = client or _make_client()
    recs = []
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(extract_one, client, r.patient, r.text, model, cache_dir): r.patient for r in df.itertuples()}
        for i, fu in enumerate(as_completed(futs), 1):
            recs.append(fu.result())
            if i % 10 == 0 or i == len(futs):
                bad = sum(r["status"] != "ok" for r in recs)
                print(f"  {i}/{len(futs)} done ({bad} not ok)", flush=True)
    return pd.DataFrame(recs)


def usage_summary(recs, model):
    ok = recs[recs.get("input_tokens").notna()] if "input_tokens" in recs else recs.iloc[0:0]
    pin, pout = PRICES.get(model, (float("nan"), float("nan")))
    tin, tout = float(ok.input_tokens.sum()) if len(ok) else 0.0, float(ok.output_tokens.sum()) if len(ok) else 0.0
    return {"requests": len(ok), "input_tokens": int(tin), "output_tokens": int(tout),
            "estimated_cost_usd": round(tin / 1e6 * pin + tout / 1e6 * pout, 2)}


def to_table(recs):
    """One row per patient, one column per field (variant_features joined with '+')."""
    rows = []
    for r in recs.to_dict("records"):
        if r.get("status") != "ok":
            continue
        d = dict(r["fields"])
        d["variant_features"] = "+".join(sorted(d["variant_features"])) or "none_named"
        d["patient"] = r["patient"]
        rows.append(d)
    return pd.DataFrame(rows).set_index("patient")[FIELDS] if rows else pd.DataFrame(columns=FIELDS)


PHRASE = {
    "growth_pattern": {"papillary": "papillary growth pattern", "non_papillary": "non-papillary (flat or infiltrating) growth pattern",
                       "both_papillary_and_non_papillary": "both papillary and non-papillary growth patterns"},
    "grade": {"low_grade": "low grade", "high_grade": "high grade"},
    "depth_of_invasion": {"non_invasive": "no invasion", "lamina_propria": "invasion into the lamina propria",
                          "muscularis_propria": "invasion into the muscularis propria", "perivesical_tissue": "invasion into perivesical tissue",
                          "adjacent_organs": "invasion into adjacent organs"},
    "margins": {"negative": "negative surgical margins", "positive": "positive surgical margins"},
    "multifocality": {"multifocal": "multifocal tumor", "unifocal": "unifocal tumor"},
    "tumor_size": {"under_3_cm": "tumor size under 3 cm", "3_to_5_cm": "tumor size 3 to 5 cm", "over_5_cm": "tumor size over 5 cm"},
    "lymph_nodes": {"no_positive_nodes": "no positive lymph nodes", "positive_nodes": "positive lymph nodes"},
    "specimen": {"transurethral_resection": "examined specimen: transurethral resection", "cystectomy": "examined specimen: cystectomy",
                 "biopsy": "examined specimen: biopsy", "other": "examined specimen: other"},
    "inflammation": {"none_or_minimal": "no or minimal inflammation", "mild": "mild inflammation", "moderate": "moderate inflammation",
                     "marked": "marked inflammation"},
}
PS_LABEL = {"carcinoma_in_situ": "carcinoma in situ", "lymphovascular_invasion": "lymphovascular invasion",
            "perineural_invasion": "perineural invasion", "necrosis": "necrosis", "prostate_involvement": "prostate involvement"}


def sentence_from_fields(d):
    """Fixed-format sentence from the closed-vocabulary answers; fields that are not stated are left out."""
    bits = []
    for f in ("growth_pattern", "grade", "depth_of_invasion", "tumor_size", "multifocality"):
        if d.get(f) in PHRASE[f]:
            bits.append(PHRASE[f][d[f]])
    var = [v for v in str(d.get("variant_features", "")).split("+") if v and v != "none_named"]
    if var:
        bits.append("variant features: " + ", ".join(v.replace("_", " ") for v in var))
    for f, label in PS_LABEL.items():
        if d.get(f) in ("present", "absent"):
            bits.append(f"{label} {d[f]}")
    for f in ("inflammation", "margins", "lymph_nodes", "specimen"):
        if d.get(f) in PHRASE[f]:
            bits.append(PHRASE[f][d[f]])
    return ("Pathology report findings: " + "; ".join(bits) + ".") if bits else ""


def _comparisons(table, clin):
    """Joined table plus, for each field both sources record, (name, extracted field, extracted values, clinical values, note)."""
    c = clin.set_index("PATIENT_ID")
    t = table.join(c, how="inner")

    def pt_group(v):
        v = str(v).upper().strip()
        if v.startswith(("TA", "TIS", "T0")):
            return "non_invasive"
        m = re.match(r"T?(\d)", v)
        return {"1": "lamina_propria", "2": "muscularis_propria", "3": "perivesical_tissue", "4": "adjacent_organs"}.get(m.group(1)) if m else None
    sub = t["HISTOLOGICAL_SUBTYPE"].map({"Papillary": "papillary", "Non-Papillary": "non_papillary"})
    gp = t["growth_pattern"].where(t["growth_pattern"].isin(["papillary", "non_papillary"]))
    gr = t["GRADE"].map({"High Grade": "high_grade", "Low Grade": "low_grade"})
    lv = t["ANGIOLYMPHATIC_INVASION"].map({"YES": "present", "NO": "absent"})
    ptg = t["AJCC_TUMOR_PATHOLOGIC_PT"].map(pt_group)
    di = t["depth_of_invasion"].where(t["depth_of_invasion"] != "not_stated")
    pn = t["AJCC_NODES_PATHOLOGIC_PN"].astype(str).str.upper().map(
        lambda v: "no_positive_nodes" if v.startswith("N0") else ("positive_nodes" if v[:2] in ("N1", "N2", "N3") else None))
    ln = t["lymph_nodes"].where(t["lymph_nodes"] != "not_examined_or_not_stated")
    return t, [
        ("growth_pattern vs HISTOLOGICAL_SUBTYPE", "growth_pattern", gp, sub, "'both' and 'not_stated' excluded"),
        ("grade vs GRADE", "grade", t["grade"].where(t["grade"] != "not_stated"), gr, ""),
        ("lymphovascular_invasion vs ANGIOLYMPHATIC_INVASION", "lymphovascular_invasion",
         t["lymphovascular_invasion"].where(t["lymphovascular_invasion"] != "not_stated"), lv, ""),
        ("depth_of_invasion vs AJCC_TUMOR_PATHOLOGIC_PT", "depth_of_invasion", di, ptg, "coarse T category"),
        ("lymph_nodes vs AJCC_NODES_PATHOLOGIC_PN", "lymph_nodes", ln, pn, ""),
    ]


def validate_against_clinical(table, clin):
    """Agreement of the extracted answers with the clinical table for the fields both record (a check on extraction accuracy)."""
    t, comps = _comparisons(table, clin)
    rows = []
    for name, field, a, b, note in comps:
        m = a.notna() & b.notna()
        rows.append({"field": name, "compared": int(m.sum()), "agreement": round(float((a[m] == b[m]).mean()), 3) if m.sum() else float("nan"),
                     "extracted_not_stated": int(t[field].isin(["not_stated", "not_examined_or_not_stated"]).sum()), "note": note})
    return pd.DataFrame(rows)


def disagreements(table, clin, cache_dir=None):
    """One row per patient/field where the extracted answer and the clinical table both have a value and differ, with the
    extractor's verbatim evidence quote (read from the cache) so each case can be judged by eye."""
    t, comps = _comparisons(table, clin)
    rows = []
    for name, field, a, b, note in comps:
        m = a.notna() & b.notna() & (a != b)
        for p in t.index[m]:
            quote = ""
            if cache_dir is not None and (Path(cache_dir) / f"{p}.json").exists():
                ev = json.loads((Path(cache_dir) / f"{p}.json").read_text()).get("fields", {}).get("evidence", [])
                quote = " | ".join(e["quote"] for e in ev if e["field"] == field)
            rows.append({"patient": p, "field": field, "extracted": a[p], "clinical_table": b[p],
                         "clinical_raw": t.loc[p, {"growth_pattern": "HISTOLOGICAL_SUBTYPE", "grade": "GRADE",
                                                   "lymphovascular_invasion": "ANGIOLYMPHATIC_INVASION",
                                                   "depth_of_invasion": "AJCC_TUMOR_PATHOLOGIC_PT",
                                                   "lymph_nodes": "AJCC_NODES_PATHOLOGIC_PN"}[field]], "evidence": quote})
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--reports", required=True, help="TCGA_Reports.csv")
    ap.add_argument("--clinical", required=True, help="data_clinical_patient.txt (restricts to these patients and validates)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--model", default=DEFAULT_MODEL)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--dry-run", action="store_true", help="no API calls: show scrubbing counts and a rough cost estimate")
    a = ap.parse_args()
    clin = pd.read_csv(a.clinical, sep="\t", comment="#", low_memory=False)
    reports = load_reports(a.reports, clin.PATIENT_ID)
    n = len(reports) if a.limit is None else min(a.limit, len(reports))
    if a.dry_run:
        w = reports.text.fillna("").str.split().str.len()
        tok_in = int((w * 1.5).mean() + 900)
        pin, pout = PRICES.get(a.model, (float("nan"), float("nan")))
        print(f"{n} reports; about {tok_in} input tokens each; output (thinking + JSON) assumed 2,000 to 4,000 tokens each")
        print(f"rough cost on {a.model}: ${n * tok_in / 1e6 * pin + n * 2000 / 1e6 * pout:.0f} to ${n * tok_in / 1e6 * pin + n * 4000 / 1e6 * pout:.0f}")
        return
    recs = run(reports, a.model, Path(a.out_dir) / f"cache_{a.model}", a.workers, a.limit)
    print(usage_summary(recs, a.model), recs.status.value_counts().to_dict())
    table = to_table(recs)
    table.to_csv(Path(a.out_dir) / f"extracted_fields_{a.model}.csv")
    print(validate_against_clinical(table, clin).to_string(index=False))


if __name__ == "__main__":
    main()
