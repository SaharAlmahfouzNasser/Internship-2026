"""Two checks for numbers the report still states without a saved result behind them. Reads saved files only (no API calls, no GPU).

    python check_report_numbers.py depth    # direction of the depth-of-invasion disagreements (extraction vs clinical table)
    python check_report_numbers.py keep     # KEEP's own tile-size statement (the report says 256 px at 20x, which was assumed)
"""
import sys
from pathlib import Path

import pandas as pd

import report_extraction as RE

SCRATCH = Path("/path/to/scratch")
CBIO_DIR = SCRATCH / "TCGA-BLCA" / "blca_tcga_pub_2017"
EXTRACT_DIR = SCRATCH / "sage_outputs" / "text" / "report_extraction"
MODEL = "claude-haiku-5-5"
ORDER = ["non_invasive", "lamina_propria", "muscularis_propria", "perivesical_tissue", "adjacent_organs"]


def depth_direction(table, clin):
    """For patients where the report and the clinical table both give a depth, cross-tabulate the two and count how often the
    report says less deep / more deep than the table (the table holds the cystectomy pT; some reports describe a TURBT)."""
    _, comps = RE._comparisons(table, clin)
    name, field, ext, tab, note = [c for c in comps if c[1] == "depth_of_invasion"][0]
    m = ext.notna() & tab.notna()
    both = pd.DataFrame({"report": ext[m], "clinical_table": tab[m]})
    print(f"{int(m.sum())} patients with a depth in both sources; agreement {float((both.report == both.clinical_table).mean()):.3f}")
    print("\nrows = clinical table (pT group), columns = what the report says")
    print(pd.crosstab(both.clinical_table, both.report).reindex(index=ORDER, columns=ORDER).fillna(0).astype(int).to_string())
    r = both.report.map(ORDER.index)
    c = both.clinical_table.map(ORDER.index)
    wrong = both[r != c]
    print(f"\n{len(wrong)} disagreements: report less deep than table in {int((r < c).sum())}, "
          f"report deeper than table in {int((r > c).sum())}")
    print("\nTable pT category among the 'report less deep' cases:")
    print(c[r < c].map(lambda i: ORDER[i]).value_counts().to_string())


def keep_tile_statement():
    """Print the lines of KEEP's model card that mention tile / patch size or magnification."""
    from huggingface_hub import hf_hub_download
    path = hf_hub_download("Astaxanthin/KEEP", "README.md")
    lines = open(path, encoding="utf-8").read().splitlines()
    hits = [(i, l) for i, l in enumerate(lines) if any(k in l.lower() for k in ("patch", "tile", "20x", "40x", "magnif", "224", "256", "clam", "resolution"))]
    print(f"{len(hits)} relevant lines in KEEP's README:")
    for i, l in hits:
        print(f"  {i}: {l[:200]}")


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else ""
    if what == "depth":
        clin = pd.read_csv(CBIO_DIR / "data_clinical_patient.txt", sep="\t", comment="#", low_memory=False)
        table = pd.read_csv(EXTRACT_DIR / f"extracted_fields_{MODEL}.csv", index_col="patient")
        depth_direction(table, clin)
    elif what == "keep":
        keep_tile_statement()
    else:
        print(__doc__)
