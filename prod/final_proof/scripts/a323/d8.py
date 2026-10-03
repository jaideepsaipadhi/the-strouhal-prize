import numpy as np, sys, itertools
from common323 import *
import street323 as st
k=int(sys.argv[1]); S=float(sys.argv[2])
sp = np.linspace(0, S, 8001)
def run(n, **kw):
    so = st.solve(st.build(k, n, S, **kw)); return so['ufun'](sp), so['vfun'](sp), so
for kw in [dict(), dict(a=0.5), dict(a=8.0), dict(hmax=1.0), dict(M=12), dict(bu=3.0)]:
    U={}; V={}
    for n in [24,32,48,64,96,128]: U[n],V[n],_=run(n, **kw)
    print(kw, "u:", " ".join(f"{np.abs(U[n]-U[128]).max():.1e}" for n in [24,32,48,64,96]), "| v:", " ".join(f"{np.abs(V[n]-V[128]).max():.1e}" for n in [24,32,48,64,96]), flush=True)
