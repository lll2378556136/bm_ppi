"""Run predict_list_PPI.py inside the SE3nv container with a fixed RNG seed.

The upstream script has no seed option; MSAFeaturize uses torch.randperm and
random masking, so we seed all relevant RNGs before delegating via runpy.
"""

import random
import runpy
import sys

import numpy as np
import torch

SEED = 20261020

random.seed(SEED)
np.random.seed(SEED)
torch.manual_seed(SEED)
torch.cuda.manual_seed_all(SEED)

sys.path.insert(0, "/home/RoseTTAFold2-PPI/src")
sys.argv = ["predict_list_PPI.py", *sys.argv[1:]]
runpy.run_path("/home/RoseTTAFold2-PPI/src/predict_list_PPI.py", run_name="__main__")

if torch.cuda.is_available():
    print(f"GPU_PEAK_MEM_MB={torch.cuda.max_memory_allocated() / 1e6:.1f}")
