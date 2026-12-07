# wait for the CPTAC download job, then segment + encode on the GPU job (the size check inside stops it if anything is missing)
while squeue -j 7165340 -h 2>/dev/null | grep -q .; do sleep 60; done
bash $HOME/scratch/scripts/cptac_luad_ice.sh process 7164884
