# Data download scripts

The scripts that fetched raw data onto the cluster. Paths are placeholders (`/path/to/scratch`); edit them before running.

| Folder | Script | What it fetches |
|---|---|---|
| `TCGA-BLCA/` | `make_manifests.py` | Queries the GDC API for TCGA-BLCA diagnostic slides, miRNA files and CT series, and writes manifests (needs `S` set to the data folder) |
| `TCGA-BLCA/` | `dl_gdc.sh` | Downloads one GDC file by id, with resume and retries |
| `TCGA-BLCA/` | `run_downloads.sh` | Runs the downloads in parallel from the manifests (miRNA and slides from the GDC, CT from the IDC public bucket) |
| `CPTAC-LUAD/` | `dl.sh` | First attempt: all CPTAC-LUAD slides from TCIA (package 1095, about 430 GB) through Aspera (`ascli`). Not used in the end; the slides analysed were one per patient from the Imaging Data Commons (`pipeline_phoenix/cptac_luad_ice.sh`) |
| `PTRC-HGSOC/` | `dl.sh` | PTRC-HGSOC slides from TCIA through Aspera |

Other cohorts were fetched with scripts in `pipeline_phoenix/` (`download_htmcp_cc.py`, `download_chimera_s3.py`, `download_hest.py`, and the `download_*.sbatch` files). The cBioPortal TCGA-BLCA export was downloaded by hand from cbioportal.org.
