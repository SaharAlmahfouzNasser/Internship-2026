import sys, importlib, os
from pathlib import Path
print("python:", sys.executable)
for m in ["torch","torchvision","timm","h5py","cv2","openslide","sklearn","transformers","pandas","tqdm","conch","trident","honeybee"]:
    try:
        mod = importlib.import_module(m)
        print(f"{m:13s} OK       {getattr(mod,'__version__','')!s:12s} {Path(mod.__file__).parent}")
    except Exception as e:
        print(f"{m:13s} MISSING  {type(e).__name__}: {str(e)[:70]}")
import torch; print("cuda:", torch.cuda.is_available(), torch.cuda.get_device_name(0) if torch.cuda.is_available() else "")
print("TRIDENT folder exists:", Path("/path/to/scratch/TRIDENT/run_batch_of_slides.py").exists())
os.environ["HF_HOME"] = "/path/to/scratch/hf_cache"
from huggingface_hub import auth_check
for r in ["MahmoodLab/UNI", "MahmoodLab/UNI2-h", "MahmoodLab/CONCH"]:
    try: auth_check(r); print("access OK:", r)
    except Exception as e: print("NO ACCESS:", r, type(e).__name__)
