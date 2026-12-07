# Data export scripts

Scripts that built the clinical sheet, per-modality blocks and 255 combinations shared for the TCGA-BLCA analysis. The files themselves are not in this repo.

| Script | Output |
|---|---|
| `build_patient_table.py` | `clinical.csv` and the slide, text and CT embedding files |
| `build_omics_and_combos.py` | `blocks/`, `combos/`, `manifest_blocks.csv`, `manifest_combos.csv`; rewrites `clinical.csv` with `has_<block>` flags |

Run `build_patient_table.py` first. Outputs are written next to the scripts.

## Inputs (paths are set at the top of each script)
- `~/Desktop/blca_tcga_pub_2017/`: the cBioPortal TCGA-BLCA 2017 export (clinical, mRNA, methylation, RPPA, mutations).
- `~/Downloads/sage_embeddings_export/`: slide, text and CT embeddings exported from the Phoenix results.
- `inputs/mirna_log1p_matrix.csv`: miRNA matrix (patients x miRNAs, log1p), copied from Phoenix `ice_import/omics_retrain/`.

These are local paths on the original machine. Edit them to run elsewhere. The full build takes a while, mostly the mutation file and writing the 255 combinations (about 2 GB).

The choices behind the outputs (variance-based feature selection, mutation definition, median fill, scaling) are described in the README shipped with the data.
