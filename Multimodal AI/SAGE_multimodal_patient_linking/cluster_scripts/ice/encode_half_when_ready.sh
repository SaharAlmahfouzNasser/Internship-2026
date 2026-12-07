# wait for segmentation + coordinates, then encode one half of the frozen slides on the given GPU job
J=$1; CSV=$2; LOG=$3
until grep -q "^\[done\]" $HOME/scratch/TCGA-BLCA-frozen/logs/seg.log 2>/dev/null; do sleep 30; done
bash $HOME/scratch/scripts/encode_frozen_ice.sh $J $CSV >> $HOME/scratch/TCGA-BLCA-frozen/logs/$LOG 2>&1
