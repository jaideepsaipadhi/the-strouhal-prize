import numpy as np
from common323 import *
import street323 as st
k=1
for kw in [dict(n=64),dict(n=96),dict(n=64,M=12),dict(n=64,tail=0),dict(n=96,tail=0)]:
    n=kw.pop('n'); so = st.solve(st.build(k, n, 20000.0, **kw))
    for h in [4.0]:
        e, r = true_residual(k, so['Yfun'], so['dYfun'], S=20000.0, h=h)
        print(n, kw, h, "TRUE [0,4700]", f"{np.abs(r[e<=4700]).max():.2e}", " [0,10000]", f"{np.abs(r[e<=10000]).max():.2e}", flush=True)
