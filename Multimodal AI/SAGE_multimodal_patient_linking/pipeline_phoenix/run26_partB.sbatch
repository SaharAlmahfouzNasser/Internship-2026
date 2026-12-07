#!/bin/bash
#SBATCH -J run26B
#SBATCH -A <charge-account>
#SBATCH -q inferno
#SBATCH -N 1 -n 8
#SBATCH --mem=64G
#SBATCH -t 8:00:00
#SBATCH -o /path/to/scratch/sage_outputs/run26/logs/%x_%j.out
set -e
cd $HOME/multimodal_ai_sage
PY=$HOME/scratch/conda_envs/sage/bin/python
R=/path/to/scratch/sage_outputs/run26
$PY -I run26_partB_pool.py /path/to/scratch/chimera_task3 $R/partB_pool
$PY -I -c "import sys; sys.path.insert(0, \".\"); sys.argv=[\"x\",\"$R/partB_pool/keep\",\"chimera_prepared\",\"$R/partB_align_keep\"]; import chimera_mask_align as M; M.ARMS=(*M.ARMS,\"random_contig\"); M.main()"
$PY -I chimera_mask_align.py $R/partB_pool/uni chimera_prepared $R/partB_align_uni
$PY -I run26_partB_score.py --pool $R/partB_pool --align_keep $R/partB_align_keep --out $R/partB --pc_genes run26_protein_coding_genes.txt
