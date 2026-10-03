import numpy as np
from common323 import *
import street323 as st
k=1
so = st.solve(st.build(k, 64, 20000.0))
e, r = true_residual(k, so['Yfun'], so['dYfun'], S=20000.0, h=4.0, srows=np.r_[0.01,0.03,0.1,0.3,0.6,1,1.5,2,3])
m = e<=40
print(" ".join(f"{a:.2f}:{abs(b):.1e}" for a,b in zip(e[m], r[m])))
