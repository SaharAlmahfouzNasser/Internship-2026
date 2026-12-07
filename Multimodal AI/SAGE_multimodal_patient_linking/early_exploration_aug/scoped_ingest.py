"""
BLCA-scoped ingestion smoke test.

med_minds.update() (the library's built-in ETL) hardcodes a filter of
"all open-access GDC cases" with no project scoping (see MINDS/app/med_minds/update.py).
Confirmed by replay: that request didn't finish building the archive within 30s.

This script reuses the clinical/biospecimen TSVs already fetched directly from the
GDC clinical_tar / biospecimen_tar endpoints scoped to cases.project.project_id = TCGA-BLCA
(see probe/blca_clinical.tar.gz, probe/blca_biospecimen.tar.gz), and loads them through
MINDS's own DatabaseManager.update() — the same DB-loading code path the real tool uses,
just scoped to one project instead of all of GDC.
"""
import os
import shutil
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "MINDS", "app"))
os.chdir(os.path.join(os.path.dirname(__file__), "MINDS"))

SRC_EXTRACTED = os.path.join(os.path.dirname(__file__), "probe", "extracted")
TMP_LOAD_DIR = os.path.join(os.path.dirname(__file__), "MINDS", "tmp")

if os.path.exists(TMP_LOAD_DIR):
    shutil.rmtree(TMP_LOAD_DIR)
os.makedirs(TMP_LOAD_DIR)

for fname in os.listdir(SRC_EXTRACTED):
    shutil.copy(os.path.join(SRC_EXTRACTED, fname), os.path.join(TMP_LOAD_DIR, fname))

print(f"Loading {len(os.listdir(TMP_LOAD_DIR))} TSV files (BLCA-scoped) into Postgres...")

import med_minds  # noqa: E402  (imported after chdir/.env is in place)

t0 = time.time()
med_minds.db.update(TMP_LOAD_DIR)
print(f"Done in {time.time() - t0:.1f}s")
