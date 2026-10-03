import os, sys, time, numpy as np
os.environ.setdefault('GAL_R','100'); os.environ.setdefault('GAL_BC_M0','DTN'); os.environ.setdefault('OMP_NUM_THREADS','2')
os.environ.setdefault('GAL_PC_MODE','oseen'); os.environ.setdefault('GAL_PC_BM','1')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from galred import *
import gal_newton as gn, gal_pc, scipy.sparse.linalg as spl
gn.set_re(65)
S = sys.argv[1] if len(sys.argv) > 1 else '8,6,320,1'
R = Reduced(S, r_d=30.0, M_in=24, n=12)
rng = np.random.default_rng(0); y = rng.standard_normal(R.N)*1e-3; y[-1] = 0.44
xf = R.full(y); gc.set_phase_ref(S, gc.unpack_x(xf, S)[0])
t0 = time.time(); P = gal_pc.make_pc(xf, S, memcap_gb=3.0); print(f"full PC built {time.time()-t0:.1f}s", flush=True)
b = rng.standard_normal(R.N); b /= np.linalg.norm(b)
A = spl.LinearOperator((R.N, R.N), matvec=lambda v: R.Jv(y, v))
Mred = spl.LinearOperator((R.N, R.N), matvec=lambda v: R.red(P.apply(R.full(v))))
for name, M_ in (("Q^T P_full Q", Mred), ("none", None)):
    it = [0]; t0 = time.time()
    x_, info = spl.gmres(A, b, M=M_, rtol=1e-8, restart=200, maxiter=1, callback=lambda r: it.__setitem__(0, it[0]+1), callback_type='pr_norm')
    print(f"GMRES with {name}: {it[0]} its, info {info}, true rel res {np.linalg.norm(A@x_ - b):.1e} ({time.time()-t0:.0f}s)", flush=True)
