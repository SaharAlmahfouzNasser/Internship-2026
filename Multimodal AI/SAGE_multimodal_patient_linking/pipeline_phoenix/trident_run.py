"""Run TRIDENT's run_batch_of_slides.py with PyTorch's 'file_system' tensor-sharing strategy.

Job 13871052 died with a multiprocessing socket error (resource_sharer ... FileNotFoundError), the same failure family as the
DataLoader pin-memory error seen in the notebook. The default 'file_descriptor' strategy passes tensors between worker processes
over a unix socket; 'file_system' does not. Usage is identical to the original script:
    python trident_run.py --task seg --wsi_dir ... --job_dir ... [other run_batch_of_slides.py args]
"""
import os
import runpy
import sys

import torch.multiprocessing as mp

mp.set_sharing_strategy("file_system")
script = os.path.join(os.environ.get("TRIDENT", "/path/to/scratch/TRIDENT"), "run_batch_of_slides.py")
sys.argv = [script] + sys.argv[1:]
sys.path.insert(0, os.path.dirname(script))
runpy.run_path(script, run_name="__main__")
