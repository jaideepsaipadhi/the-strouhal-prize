import sys, time, numpy as np
from zsolve import *
import gal_bc as gb
NT = 2048; a, b, K = 60.0, 200.0, 1; Mt = 300
exec(open('study.py').read().split("t0 = time.time()")[0].split("a, b, K = 60.0, 200.0, 1")[1].split("def wake_data")[0]) if False else None
th = 2*np.pi*np.arange(NT)/NT - np.pi
def wake_data(r, d):
    B = hb.basis_rderivs(r, th, 0, 4, 0.8, NU); S = B[d][-1]; G = B[d][1:5]; G0 = B[0][1:5]
    e = 0.05*np.exp(-4e-3*(r-a)); de = -4e-3*e
    p1 = e*(G[1] + 0.5j*G[2]) if d == 0 else e*(G[1] + 0.5j*G[2]) + de*(G0[1] + 0.5j*G0[2])
    return np.array([0.5/(2*np.pi)*S, p1])
t0 = time.time(); cl = gb.closure_for(Mt, b, 65.0); T0 = gb._base_trace(b, Mt); print(f"closure M={Mt} built {time.time()-t0:.1f}s", flush=True)
Dw = 0.5   # psi jump of the wake = drag/U; consistent with the data
A = Annulus(a, b, K, 10, NT, hybrid(8, 20), UC=1.0, bc_a=('data', lambda d: wake_data(a, d)), bc_b=('dtn', Dw, Mt, cl, T0, 1.0))
x = A.solve(its=3)
S = A.strong_residual(x, list(np.linspace(a+5, b-5, 9)))
print(f"DtN outflow: strong residual/max|zeta| k=0 max {S[:,0].max():.1e} med {np.median(S[:,0]):.1e} | k=1 max {S[:,1].max():.1e} med {np.median(S[:,1]):.1e} ({time.time()-t0:.0f}s)")
