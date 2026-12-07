#!/bin/bash
#SBATCH -J sage_env
#SBATCH -A cse -q coc-ice -p ice-cpu -c 4 --mem=16G -t 02:00:00
#SBATCH -o /path/to/ice_home/scratch/run23/%x_%j.out
set -e
source ~/.bashrc || true
export CONDA_PKGS_DIRS=$HOME/scratch/conda_pkgs PIP_CACHE_DIR=$HOME/scratch/cache/pip
conda create -y -p $HOME/scratch/conda_envs/sage_agents python=3.11
P=$HOME/scratch/conda_envs/sage_agents/bin/pip
cd $HOME/scratch/run23/sage_repo
$P install -r requirements.txt
$P install -e GraphReasoning -e HypothesisGeneration-pkg
$HOME/scratch/conda_envs/sage_agents/bin/python -c "import autogen_agentchat, torch, transformers, HypothesisGeneration, GraphReasoning; print('env ok', torch.__version__, transformers.__version__)"
du -sh $HOME/scratch/conda_envs/sage_agents
