import os, sys, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import gal_core as gc, gal_newton as gn, gal_fourier as gf
size = sys.argv[1]; Om0 = float(sys.argv[2]); amp = float(sys.argv[3])
C = gc._core_for(size); K, M, n = C.K, C.M, C.n
rng = np.random.default_rng(0)
c = np.zeros((2*K+1, 2*M+1, n), complex)
if K >= 1:
    c[K+1, M+1] = amp*(rng.standard_normal(n)+1j*rng.standard_normal(n))
c = gf.P_S(gf.make_real(c), -1)
x0 = gc.pack_x(c, Om0).real
c0,_ = gc.unpack_x(x0, size)
try: gc.set_phase_ref(size, c0)
except Exception as e: print("phase_ref fail", e)
print("Re", gc.RE, "n", x0.size, "|R0|", np.linalg.norm(gc.residual(x0, size)), "ref finite", np.all(np.isfinite(gc.PHASE_REF.get(gc.size_str(size), 0))))
prob = gn.load_galerkin_problem(size)
t=time.time()
try:
    x, info = gn.newton_krylov(prob, x0, tol=1e-9, maxit=25, log=print)
    print("INFO", info["converged"], ["%.1e"%h for h in info["hist"]])
    cc,Om = gc.unpack_x(x,size); print("Omega", Om, "|c_k| per k", [float(np.linalg.norm(cc[k])) for k in range(2*K+1)])
except Exception as e:
    print("EXC", type(e).__name__, e)
print("wall", time.time()-t)
