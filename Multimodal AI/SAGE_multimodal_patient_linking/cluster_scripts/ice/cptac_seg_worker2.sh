# second TRIDENT segmentation worker on GPU job $1, same job dir (per-slide locks avoid duplicates); reversed slide order
export TRIDENT=/path/to/ice_home/scratch/TRIDENT HF_HOME=/path/to/ice_home/scratch/stain_ice/hf_cache
python3 -c "import csv;r=list(csv.reader(open(\"/path/to/ice_home/scratch/CPTAC-LUAD/trident_list.csv\")));open(\"/path/to/ice_home/scratch/CPTAC-LUAD/trident_list_rev.csv\",\"w\").write(\"\\n\".join([\",\".join(r[0])]+[\",\".join(x) for x in r[1:][::-1]])+\"\\n\")"
cd /path/to/ice_home/scratch/scripts
srun --jobid=$1 --overlap /path/to/ice_home/scratch/conda_envs/stain_enc/bin/python trident_run.py --task seg --wsi_dir /path/to/ice_home/scratch/CPTAC-LUAD/dicom --custom_list_of_wsis /path/to/ice_home/scratch/CPTAC-LUAD/trident_list_rev.csv --search_nested --job_dir /path/to/ice_home/scratch/CPTAC-LUAD/trident --gpus 0 --segmenter hest --remove_artifacts --remove_penmarks
