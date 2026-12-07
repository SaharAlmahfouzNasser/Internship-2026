# Resume CPTAC-LUAD segmentation/encoding on the next GPU session once the current one (7164884) has ended.
OLD=7164884
while true; do
  NEW=$(squeue -u $USER -h -t R -o "%i %b" | grep gpu | awk -v o=$OLD "\$1!=o{print \$1}" | head -1)
  [ -n "$NEW" ] && break; sleep 60
done
echo "new GPU job $NEW running"
while squeue -j $OLD -h 2>/dev/null | grep -q .; do sleep 60; done
pkill -u $USER -f "cptac_luad_ice.sh process" ; sleep 5
echo "old job ended; resuming CPTAC on $NEW"
bash $HOME/scratch/scripts/cptac_luad_ice.sh process $NEW >> $HOME/scratch/CPTAC-LUAD/logs/process.log 2>&1
