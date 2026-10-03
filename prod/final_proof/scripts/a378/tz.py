import os, sys, time, numpy as np
os.environ.setdefault('GAL_R','100'); os.environ.setdefault('GAL_BC_M0','DTN')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from galred import *
import gal_newton as gn
gn.set_re(65)
y = np.load('/tmp/claude-0/red_orbit_y.npy')
out = {}
for S in ('8,6,320,2', '8,6,320,2,Z~31.7:24'):
    R = Reduced(S, r_d=30.0, M_in=24, n=12)
    gc.set_phase_ref(S, gc.unpack_x(R.full(y), S)[0])
    t0 = time.time(); f = R.F(y); out[S] = f; print(f"{S}: |F_red| {np.linalg.norm(f):.3e}  F time {time.time()-t0:.2f}s", flush=True)
a, b = out.values(); print("zone vs full F_red diff", np.linalg.norm(a-b))
S='8,6,320,2,Z~31.7:24'; R = Reduced(S, r_d=30.0, M_in=24, n=12, log=lambda *a: None)
print("zone round trip", np.abs(R.red(R.full(y)) - y).max())
act = np.asarray(R.C.zone.act); print("zone act per dof: active m-count", [int(a.sum()) for a in act.T])
print("dims per dof", R.dims)
