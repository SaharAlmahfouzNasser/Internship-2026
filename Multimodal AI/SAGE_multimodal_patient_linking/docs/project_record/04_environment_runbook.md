# Environment and runbook

Replace `<user>` with your own username. Nothing here contains credentials. Problems already solved are in `08_errors_and_lessons.md`.

## PACE-Phoenix (main cluster)
- **Scratch** (15 TB quota; home is 20 GB): `/storage/scratch1/6/<user>/`. Data root `TCGA-BLCA/` holds the cBioPortal export `blca_tcga_pub_2017/`, `svs/` (456 md5-verified diagnostic slides plus one added), `blca_radiology/` (717 CT series), `mirna/`, `manifests/`. Outputs go to `sage_outputs/` (subfolders include `wsi`, `joint_space`, `classification_check`, `stain_study`, `site_signal`, `text`, `clinical_text`).
- **Code and notebooks** are uploaded to a home folder (`~/multimodal_ai_sage` was used); helper modules must sit next to the notebooks.
- **Conda env** `sage` (Python 3.10) under `conda_envs/`; Jupyter kernel "sage (Phoenix)". Installed: torch 2.14.1+cu130 (sm_75 and newer, no V100), timm, openslide, TRIDENT 0.3.2, CONCH, HoneyBee, onnxruntime, lifelines. `HF_HOME=/storage/scratch1/6/<user>/hf_cache`. Gated models used: UNI, UNI2-h, CONCH, KEEP, TITAN access was reviewed.
- **Slurm:** the lab's charge account; QoS `inferno` (charged) or `embers` (free, preemptible, jobs ended after about 2 to 3 h). GPU partitions used: gpu-l40s, gpu-a100, gpu-h100, gpu-h200, gpu-rtxpro-blackwell, gpu-rtx6000. GPU requests often sat pending for hours in November 2026 (`squeue --start`, `sinfo -o "%25G %10T %D"`, `pace-check-queue -c inferno`, `sprio`, `sshare` help diagnose).
- **Jupyter on demand:** "memory per core" times cores is the total. CPU-only session that works: Intel (Cascade Lake), 8 cores, 4 GB per core, 4 h, 0 GPUs. GPU sessions for slide encoding: 1 GPU, 8 cores, 4 GB per core, 8 h.
- **Files from the older ICE work** were copied to `ice_import/`: `radiology_embeddings` (RadCLIP, Merlin, RadImageNet), `omics_retrain` (per-fold Cox rankings, miRNA matrix), `embeddings`, `wsi_embeddings`, `aligned_multimodal`, `radclip_weights`, `radimagenet_weights`, `fusion` (ICE per-fold C-index JSONs), `scripts`, the ICE notebooks, 13 extra CT patient folders, and conda recipes.
- **Lab project storage** exists (`/storage/project/...`); the student has no write access, so uploads need another person. Phoenix scratch reportedly deletes files after 60 days (not verified), so important outputs need a lab-owned home.

## PACE-ICE (backup compute and the first pipeline)
- Scratch `~/scratch/` (268.9 of 300 GB used, 89.6%; about 470,000 files; home 21.3 of 30 GB). `~/scratch` is a symlink to `/storage/ice1/5/6/<user>/`, so `find` and `du` need a trailing slash or the real path; `du` over all of scratch times out. The cBioPortal export is at `~/scratch/TCGA-BLCA/blca_tcga_pub_2017` (not directly under `~/scratch/`). Other scratch folders: `blca_radiology`, `radiology_embeddings`, `embeddings`, `omics_retrain`, `hf_cache`, `radimagenet_weights`, `stain_ice/` (Nov 2026 stain-study working folder with `code/`, `data/` about 47 GB of slides, `arms_all/`, `score_out/`, `nb17/`, `nb17_out/`, `wsi_none/`).
- **GPU route that worked (Nov 2026):** `-A cse -q coc-ice -p ice-gpu --gres=gpu:rtx_6000:1`. Environments under `~/scratch/conda_envs/`: `stain_enc` (torch cu130, sm_75 and newer) and `stain_enc_v100` (torch cu126, includes V100). Check free GPUs with `sinfo -p ice-gpu -N -O "NodeList,GresUsed"`. An existing on-demand session can be reused with `srun --jobid=<id> --overlap <cmd>`.
- Scripts built for ICE CPU/GPU: `score_ice.py` (stain study scoring), `run20b_ice.py` (stability filter), `step14_ice.py` (missing-modality figure), `encode_desktop.py` and `run_ice_encode.sbatch` (encoding), `list_missing_slides.py`.
- The ICE account is semester-based and may be deactivated; everything needed was copied to Phoenix. Coursework folders there are unrelated to this project.
- **Update 19 Nov (cross-cohort work).** Phoenix GPU sessions were not granted, so all GPU work runs on ICE on-demand RTX 6000 sessions, driven with `srun --jobid=<id> --overlap`; `gpu_handover.sh` resumes on the next session when one ends. CPU analyses run as ICE CPU jobs: `sbatch -A cse -q coc-ice -p ice-cpu -N1 -c 8 --mem=48G`. `stain_enc` now also holds the TRIDENT dependencies (geopandas, shapely, scikit-image, segmentation-models-pytorch, matplotlib, einops, einops_exts) and lifelines; TRIDENT source is at `~/scratch/TRIDENT`; Hugging Face weights under `~/scratch/stain_ice/hf_cache`. `idc-index` (Imaging Data Commons downloads) is in its own env `~/scratch/conda_envs/idc`. Code in `~/scratch/sage_code` (analysis) and `~/scratch/scripts` (pipelines); Phoenix inputs copied to `~/scratch/phx_copy` (selected with env vars such as `SAGE_TCGA`). Cohort folders: `TCGA-BLCA-frozen`, `HTMCP-CC`, `CPTAC-LUAD` (omics, features), `HEST` (data about 101 GB, features), `PTRC-HGSOC` (batched slide copies, features), results under `~/scratch/crosscohort/`. ICE scratch was 195 of 300 GB on 19 Nov; earlier cleanup removed `hf_cache`, `stain_ice/data` and the CT folders after checksum-verified copies on Phoenix.
- **Phoenix (19 Nov):** new data folders `TCGA-BLCA/svs_frozen/` and `svs_frozen_features/`, `HTMCP-CC/`, `chimera_task3/` (coordinates, RNA masks), `PTRC-HGSOC/` (slides, proteome), `CPTAC-LUAD/raw/`; an Aspera client env `conda_envs/aspera` for TCIA downloads. The free embers queue allows at most 8 hours.
- **ICE to Phoenix:** ICE needs the student's password and two-factor to reach Phoenix; the student opens a ControlMaster socket on a specific ICE login node (`ssh -o ControlMaster=yes -o ControlPath=~/.ssh/cm-phx -o ControlPersist=8h -fN <user>@login-phoenix.pace.gatech.edu`), and jobs that copy must run on that node (in tmux).

## Executed ICE notebooks (added)
`sage_pace_notebooks/` holds (outputs stripped for the public repo) notebooks 01 to 10 plus `01_tcga_blca_clinical_gatortron_encode.ipynb`, `scripts/` (`download_mirna.py`, `encode_clinical.py`) and `env/` (conda and pip recipes `biomed_ai`, `simpl310`). Notebook 11 (fusion ablation) was only run on Phoenix. Stain-study scoring outputs and run logs from ICE are in `ice_results/`.

## Embedding export
- `export_embeddings.py` exports saved TCGA-BLCA embeddings (6 slide-encoder variants for 457 slides from 386 patients, 4 clinical-text sets for 411 patients, 3 CT encoders for 107 patients) as one `csv.gz` per set with patient IDs plus a manifest and README. 13 sets were shared with the team through the lab's OneDrive (no omics, no aligned vectors, no CHIMERA). Aligned embeddings are not saved (see `03_open_items.md`).

## Transfers
- From an ICE login node, inside tmux: `rsync -avuHWP <src> <user>@login-phoenix.pace.gatech.edu:/storage/scratch1/6/<user>/ice_import/` (login plus two-factor once; measured 87 MB/s). An ssh ControlMaster socket (3 h) avoids repeated prompts; delete the socket file if it goes stale. Globus is not available on ICE. Create destination parents with `mkdir -p` first; run pulls to the laptop from the laptop.
- Verify copies with a checksum dry run.

## Practical pitfalls
- Set `HF_HUB_DISABLE_XET=1` and `HF_HOME` on scratch before importing any Hugging Face library.
- Install packages from a terminal with the environment active, with pip cache and TMPDIR on scratch.
- Keep each notebook's setup-cell paths consistent; a wrong data path once propagated through several notebooks.
- The two libraries used early (MINDS, HoneyBee) have gaps: MINDS ingestion has no project filter; HoneyBee's preprocessing implements only part of its paper's steps; some documented encoders are not implemented.
- Do not run `scancel` for a session from inside that session.

## Not in the repo
Raw data, slide images, embeddings, caches, model weights and conda environments are not stored in git. Rebuild with the notebooks, or copy from the lab storage location described above.
