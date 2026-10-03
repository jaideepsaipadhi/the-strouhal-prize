import numpy as np
from common323 import *
k=1
for n in [64,128,256]:
    so = old_solve(k, n)
    for h in [2.0, 0.5]:
        e, r = true_residual(k, so['Yfun'], so['dYfun'], S=8000.0, h=h, srows=np.r_[0.01,0.05,0.1,0.3,1,3])
        m = e<=10
        print(n, h, " ".join(f"{a:.2f}:{abs(b):.1e}" for a,b in zip(e[m][:12], r[m][:12])))
    print("   nodes s<10:", np.round(so['s'][so['s']<10],3))
