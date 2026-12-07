# Errors, corrections and lessons

A record of mistakes found along the way (by the student or the assistant) and how they were fixed. Useful for anyone repeating the work.

## Methodology
- **Leakage in the omics encoder** (feature selection and imputation outside the folds) inflated the first result from 0.6265 to 0.6888. Always refit selection inside each training fold.
- **Early reading of the fusion result was wrong:** it looked like fusion helped until a plain Cox baseline (0.657), the clinical-four baseline, a placebo (random-branch) control and a pre-specified confirmation run showed no benefit.
- **Same-site share rose with accuracy** (a correct top-1 match is same-site by definition). Replaced by the errors-only rate.
- **A pass rule can be unreachable.** R2 in the stain study could not be met because the centered baseline was already at its floor. It was documented as a limit of the rule, and the 20b rule was amended before the run (+center arms descriptive).
- **A colour-check metric that stays high when within-hospital variance also shrinks** was replaced (before any real data) by excess between-hospital variance in chroma channels.
- **A "retained signal at 0.7" rule** is 1 at chance and about 1/3 for perfect retrieval in one test; replaced by a within-stratum ratio rule, disclosed as post hoc.
- **Filter rule bug:** a first version compared R squared with the median and dropped nothing in a synthetic test; replaced by a share-of-total-variance comparison, then failed the pre-set rule on real data without further tuning.
- **Claims corrected after checking:** "GatorTron beats BGE" (not established); "averaging is best in every set" (concatenation was +0.017 on one set); "no task shows aligned above raw" (cross-modal neighbours is a gain); "stage is not readable" (weakly readable, 0.57 to 0.61); "scanner centering lowers hospital probe more" (true for one encoder only); "normalization adds nothing after centering" (rule limit, not a finding); noise level of text pairs (up to 0.8 lift, not 0.3).
- **Learning-curve statement:** it showed the alignment model, not survival, was data-limited.

## Data and paths
- Radiology "purge" theory was wrong; a notebook pointed at the wrong folder (`.../TCGA-BLCA/blca_radiology` vs `.../blca_radiology`).
- A patient was said to have no omics; they have all omics and a slide but no clinical row (kept as separate flags).
- Total slide size was about 711 GB, not 460 GB.
- The cBioPortal export lives one level deeper than first assumed.
- The pasted public-challenge analysis said 368 patients; only 176 are public training cases.
- The "duplicated content" claim for the public pathology-report release came from an unverified preprint and was not seen.
- A notebook description said `max_patches` caps patches; it actually selects the pyramid level.
- Notebook 9's CT branch loads the Merlin file by name and does not pick up RadCLIP automatically (corrected in notebooks 10 and 11).

## Environment
- **Hugging Face on shared clusters:** `hf auth login` (not `huggingface-cli login`); `HF_HUB_DISABLE_XET=1`; `HF_HOME` on scratch; set both before importing `transformers`.
- **Installs from Jupyter (`!pip`) go to the wrong environment;** install from a terminal with the environment active and redirect pip cache and TMPDIR to scratch.
- **`check_env.py` misreported conch as missing** (namespace packages have no `__file__`); verify with a real import.
- **Wrong Python for a subprocess** (TRIDENT launched with plain `python` hit the base env); use `sys.executable`.
- **TRIDENT/segmentation multiprocessing crash** at about 243 of 457 slides: `--max_workers 0` worked but was slow (3 min per slide); `trident_run.py` with the file_system sharing strategy and retry loops reached about 33 s per slide.
- **Preempted jobs leave stale `*.lock` files** that make slides get skipped; remove them. Retry loops should stop when a try adds nothing.
- **DataLoader "pin memory thread exited" in Jupyter:** return NumPy arrays, use a NumPy collate and `pin_memory=False`.
- **KEEP load error:** its remote code swaps in a layer class without device and dtype arguments; patched in `wsi_utils.load_encoder`.
- **torch cu130 build has no V100 support;** use the cu126 build on V100 nodes.
- **Memory per core times cores is the total memory** on the Phoenix Jupyter form (32 GB per core times 8 cores is 256 GB and long waits). CPU session that works: 8 cores, 4 GB per core, 4 h, 0 GPUs.
- **Jupyter sessions:** do not run `scancel` for the session from inside that session's terminal.
- **rsync** creates only the last path component (run `mkdir -p` first); run pulls on the laptop, not on the cluster; dry runs can print "created directory" misleadingly; an ssh ControlMaster socket (3 h) avoids repeated two-factor prompts and goes stale (delete and reopen).
- **zsh:** an unmatched glob aborts `&&` chains; avoid globs in `rm`.
- **VPN:** two VPN clients conflicted on the laptop; turn one off.
- **Non-atomic cache saves** left an empty results CSV after an interrupted run. All caches now write through `safe_io.py` (atomic), and caches are verified before saying a rerun is cheap.
- **Long cells:** never "Run All" a notebook whose cache is gone; warn before cells that retrain for hours; run time estimates were repeatedly too short (one probe notebook took 36 minutes).

## Cross-cohort work (18 to 19 Nov)
- **GDC downloads from Phoenix reset about two in three connections.** Fixed with many short retries, HTTP Range resume, md5 checks and atomic `.part` files.
- **Phoenix free queue (embers) rejects wall times above 8 hours;** long downloads must be split or resumable. **ICE login nodes kill long downloads;** run them as ICE CPU batch jobs.
- **A slide regex starting with "-" was read as a flag;** pass it as `--slide-regex='-(TS|BS)...'`.
- **The first HTMCP-CC download fetched IHC slides as well;** restarted as H&E only (the 289 IHC slides are unused).
- **Methylation loader too slow** (pandas fill across 866,000 probe columns) and a row-order bug; rewritten with NumPy and patients sorted explicitly.
- **KEEP must load after UNI:** KEEP's remote code swaps timm's LayerScale class, which breaks a later UNI load. Encoder order is fixed to `uni,keep`.
- **CHIMERA tiles cover about 2.6 times the tissue mask;** a whole-slide mean includes background, so "tissue only" and "random tissue" control arms were added before comparing with the RNA region.
- **TEMI-style port:** the exponential was applied twice to the logit scale; fixed before the reported run.
- **CPTAC DICOM completeness check was wrong twice:** a partial download went on to segmentation (stopped, partial outputs deleted), then the check compared MiB with the archive's MB (1e6) and counted leftover temp files (`*.dcm<digits>`). Fixed to bytes / 1e6 over `.dcm` files only; 192 temp files deleted.
- **HEST h5ad matrices come as csr, csc or dense,** and trailing all-zero gene columns shrink the inferred csr shape; read with the explicit shape and check the encoding type.
- **`pkill -f <pattern>` over ssh kills the ssh shell itself** when the pattern appears in its own command line; kill by process ID.
- **ssh ControlMaster sockets expire;** use `ControlPersist=8h` and `ServerAliveInterval=60`. ICE cannot reach Phoenix without the student's password and two-factor; relaying through the laptop ran at about 4 MB/s vs 80 to 87 MB/s directly.
- **aspera-cli (TCIA downloads) failed under Ruby 4.0;** installed with Ruby 3.3 and compilers in its own env, with `GEM_HOME` / `GEM_PATH` set.
- **Keep download tools out of the analysis env:** `idc-index` lives in its own env (`conda_envs/idc`) so `stain_enc` is unchanged.
- **Over-claim corrected:** the 12 Nov script line "names are normalized" (types and relations are; names have no standard IDs).

## Notion
- Insert or update operations can garble escapes (literal `n`, `t`); verify by fetching and parsing.
- Escaped quotes in HTML-style tables fail validation; use plain quotes.
- Auto-linked file names break search anchors; use shorter anchors.
- `update_content` cannot match image blocks; `replace_content` wipes comments. After the student began editing a page, only targeted edits were used.
- Large page fetches exceed limits; save to a file and parse with Python.
- Image upload flow: create a file upload, POST multipart with the returned header, then reference it in the page.
