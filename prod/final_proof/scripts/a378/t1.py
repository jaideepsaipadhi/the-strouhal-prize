import os, sys, time, numpy as np
os.environ.setdefault('GAL_R','100'); os.environ.setdefault('GAL_BC_M0','DTN'); os.environ.setdefault('OMP_NUM_THREADS','1')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from galred import *
import gal_newton as gn
gn.set_re(65)
S = sys.argv[1] if len(sys.argv) > 1 else '8,6,160,1'
t0 = time.time(); R = Reduced(S, r_d=float(sys.argv[2]) if len(sys.argv) > 2 else 30.0, M_in=24, n=12)
print('elems', [(round(a,1), round(b,1)) for a, b in R.el], f'build {time.time()-t0:.1f}s')
rng = np.random.default_rng(0); y = rng.standard_normal(R.N)*1e-3; y[-1] = 0.44
print('round trip red(full(y)) - y:', np.abs(R.red(R.full(y)) - y).max())
gc.set_phase_ref(S, gc.unpack_x(R.full(y), S)[0])
t0 = time.time(); f = R.F(y); print(f'F_red ok, |F| {np.linalg.norm(f):.3e}  ({time.time()-t0:.1f}s)')
v = rng.standard_normal(R.N); v /= np.linalg.norm(v)
Jv = R.Jv(y, v)
for h in (1e-4, 1e-6):
    fd = (R.F(y + h*v) - R.F(y - h*v))/(2*h); print(f' jcheck h={h}: rel err {np.linalg.norm(Jv - fd)/np.linalg.norm(fd):.2e}')
