# second encoding worker on GPU job $1, slides in reverse order (writes are atomic; a slide done by both is only wasted time)
export HF_HOME=/path/to/ice_home/scratch/stain_ice/hf_cache HF_HUB_OFFLINE=1
cd /path/to/ice_home/scratch/scripts
srun --jobid=$1 --overlap /path/to/ice_home/scratch/conda_envs/stain_enc/bin/python encode_slides.py --slides-csv /path/to/ice_home/scratch/CPTAC-LUAD/slides_rev.csv --coords-root /path/to/ice_home/scratch/CPTAC-LUAD/trident --out-dir /path/to/ice_home/scratch/CPTAC-LUAD/features_none --encoders uni,keep --stain none --max-tiles 20000 --batch-size 128 --num-workers 6
