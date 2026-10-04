import time, sys, numpy as np
from bcr_common import *
size, x, C, c, Om = load(8)
for bm in (4, 16):
    t = time.time(); B = J.block(C, c, Om, 1, 0, bm); print(f"block(1,0,bm={bm}) {time.time()-t:.1f}s nnz {B.nnz}", flush=True)
