# encode HEST patches on GPU job $1; reruns pick up sections downloaded since the last run
export HF_HOME=$HOME/scratch/stain_ice/hf_cache HF_HUB_OFFLINE=1
cd $HOME/scratch/scripts
srun --jobid=$1 --overlap $HOME/scratch/conda_envs/stain_enc/bin/python -u encode_hest.py $HOME/scratch/HEST/data/patches $HOME/scratch/HEST/features
