# when the frozen-slide download reports done, segment + tile them on the new GPU session (same TRIDENT settings)
until grep -q "^done;" $HOME/scratch/TCGA-BLCA-frozen/logs/dl.log; do sleep 60; done
srun --jobid=7160860 --overlap bash $HOME/scratch/scripts/seg_coords_ice.sh $HOME/scratch/TCGA-BLCA-frozen/raw/Slide_Image $HOME/scratch/TCGA-BLCA-frozen/trident > $HOME/scratch/TCGA-BLCA-frozen/logs/seg.log 2>&1
