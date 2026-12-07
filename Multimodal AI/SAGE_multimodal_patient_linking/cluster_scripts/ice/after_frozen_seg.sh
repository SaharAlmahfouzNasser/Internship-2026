# start encoding once segmentation + coordinates are finished
until grep -q "^\[done\]" $HOME/scratch/TCGA-BLCA-frozen/logs/seg.log 2>/dev/null; do sleep 60; done
bash $HOME/scratch/scripts/encode_frozen_ice.sh 7160860 slides_half1.csv >> $HOME/scratch/TCGA-BLCA-frozen/logs/encode.log 2>&1
