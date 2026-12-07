#!/bin/bash
#SBATCH -J run23_cpu
#SBATCH -A cse -q coc-ice -p ice-cpu
#SBATCH -c 8 --mem=48G -t 02:00:00
#SBATCH -o /path/to/ice_home/scratch/run23/%x_%j.out
export HF_HOME=$HOME/scratch/hf_cache
cd $HOME/scratch/run23/code
PY=$HOME/scratch/conda_envs/stain_enc/bin/python
$PY -I run23_cpu_roundtrip.py --graph ../data/bladder_cancer_kg_latest.graphml \
  --map_dir ../data/kg_map_blca_v1.1_20261128 --out ../$OUTDIR $EXTRA
