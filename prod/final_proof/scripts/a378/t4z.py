"""step 4: reduced Newton–Krylov from the transferred seed (R=100, K=2, M=320 band, r_d 30, M_in 24, Hermite n 12)."""
import os, sys, time, numpy as np
os.environ.setdefault('GAL_R','100'); os.environ.setdefault('GAL_BC_M0','DTN'); os.environ.setdefault('OMP_NUM_THREADS','2')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from galred import *
import gal_newton as gn, scipy.sparse.linalg as spl
gn.set_re(65); S = '8,6,320,2,Z~31.7:24'
x0, meta = gn.load_checkpoint('/tmp/claude-0/seed100.npz')[:2]
xf = gn.prolong_gal(x0, '8,6,24,2', '8,6,320,2'); import gal_fourier as gf_; c_, O_ = gc.unpack_x(xf, '8,6,320,2'); xf = gc.pack_x(c_, O_, S)
R = Reduced(S, r_d=30.0, M_in=24, n=12)
y = R.red(xf); print(f"seed: |full - Q red(full)| / |full| = {np.linalg.norm(R.full(y) - xf)/np.linalg.norm(xf):.2e}", flush=True)
gc.set_phase_ref(S, gc.unpack_x(R.full(y), S)[0])
f = R.F(y); print(f"it 0: |F_red| {np.linalg.norm(f):.3e}  Omega {y[-1]:.8f}", flush=True)
for it in range(1, 9):
    t0 = time.time(); R.build_pc(y)
    A = spl.LinearOperator((R.N, R.N), matvec=lambda v: R.Jv(y, v)); Mr = spl.LinearOperator((R.N, R.N), matvec=R.pc_apply)
    nl = [0]; dx, info = spl.gmres(A, -f, M=Mr, rtol=1e-6, restart=150, maxiter=3, callback=lambda r: nl.__setitem__(0, nl[0]+1), callback_type='pr_norm')
    lam = 1.0; nf = np.linalg.norm(f)
    while lam > 1e-3:
        fn = R.F(y + lam*dx)
        if np.linalg.norm(fn) < nf: break
        lam /= 2
    y = y + lam*dx; f = fn
    print(f"it {it}: |F_red| {np.linalg.norm(f):.3e}  Omega {y[-1]:.8f}  (gmres {nl[0]} its, lam {lam}, {time.time()-t0:.0f}s)", flush=True)
    if np.linalg.norm(f) < 1e-10: break
np.save('/tmp/claude-0/red_orbit_zone_y.npy', y)
