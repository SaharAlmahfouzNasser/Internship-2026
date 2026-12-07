# wait for the old GPU job to end, then resume encoding on the new one (finished slides are skipped)
while squeue -j 7158908 -h 2>/dev/null | grep -q .; do sleep 30; done
sleep 20
srun --jobid=7160860 --overlap bash $HOME/scratch/scripts/encode_htmcp_ice.sh >> $HOME/scratch/HTMCP-CC/logs/encode_ice.log 2>&1
