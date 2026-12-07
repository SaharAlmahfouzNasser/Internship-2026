export HF_HOME=$HOME/scratch/stain_ice/hf_cache
export HF_HUB_OFFLINE=1
cd $HOME/scratch/scripts
$HOME/scratch/conda_envs/stain_enc/bin/python encode_slides.py --slides-csv $HOME/scratch/HTMCP-CC/slides_all.csv   --coords-root $HOME/scratch/HTMCP-CC/trident --out-dir $HOME/scratch/HTMCP-CC/features_none --encoders uni,keep   --stain none --max-tiles 20000 --batch-size 128 --num-workers 6
