#!/bin/bash
S=/path/to/scratch/TCGA-BLCA
M=$S/manifests
awk -F'\t' -v d="$S/mirna" '{print $1, $2, d"/"$1}' $M/mirna_manifest.tsv | xargs -P 8 -L 1 bash $S/dl_gdc.sh
awk -F'\t' '{print $1, $2}' $M/ct_manifest.tsv | xargs -P 8 -L 1 aws s3 cp --no-sign-request --recursive --only-show-errors
awk -F'\t' -v d="$S/svs" '{print $1, $2, d}' $M/wsi_manifest.tsv | xargs -P 2 -L 1 bash $S/dl_gdc.sh
echo ALL DONE
