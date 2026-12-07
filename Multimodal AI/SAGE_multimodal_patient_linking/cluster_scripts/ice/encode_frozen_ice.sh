# UNI before KEEP (KEEP swaps timm LayerScale). Resumable: finished slides are skipped.
export HF_HOME=$HOME/scratch/stain_ice/hf_cache
export HF_HUB_OFFLINE=1
JOBID=${1:-7160860}; CSV=${2:-slides_all.csv}
cd $HOME/scratch/scripts
srun --jobid=$JOBID --overlap $HOME/scratch/conda_envs/stain_enc/bin/python encode_slides.py --slides-csv $HOME/scratch/TCGA-BLCA-frozen/$CSV   --coords-root $HOME/scratch/TCGA-BLCA-frozen/trident --out-dir $HOME/scratch/TCGA-BLCA-frozen/features_none --encoders uni,keep   --stain none --max-tiles 20000 --batch-size 128 --num-workers 6
