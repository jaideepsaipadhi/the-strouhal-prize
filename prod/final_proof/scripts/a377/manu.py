"""manufactured test: psi* in the hybrid space (k=0 erf wake, k=1 decaying Hermite street), forcing = residual of psi*; data from psi*."""
import sys, time, numpy as np
from zsolve import *
from math import comb
n, Nr = int(sys.argv[1]), int(sys.argv[2]); NT = 2048; a, b, K = 60.0, 200.0, 1
th = 2*np.pi*np.arange(NT)/NT - np.pi
def psi_star(r):
    B = hb.basis_rderivs(r, th, 0, 4, 0.8, NU); g = -4e-3; e = 0.05*np.exp(g*(r-a))
    out = []
    for d in range(5):
        p0 = 0.5/(2*np.pi)*B[d][-1]
        p1 = sum(comb(d, q)*(g**q*e)*(B[d-q][2] + 0.5j*B[d-q][3]) for q in range(d+1))
        out.append(np.array([p0, p1]))
    return out
A = Annulus(a, b, K, Nr, NT, hybrid(8, n), UC=1e12, bc_a=("data", lambda d: psi_star(a)[d]), bc_b=('data', lambda d: psi_star(b)[d]))
full = lambda P: [np.concatenate([np.conj(p[1:][::-1]), p], 0)[None] for p in P]
A.force = [hres_b.residual_b(full(psi_star(r)), r, K, OM, NU, NT, base=base_d(r, th))[0][K:] for r in A.rq]
t0 = time.time(); x = A.solve(its=4)
err = max(np.abs(A.fields_at(x[None], r)[0][0, K:] - psi_star(r)[0]).max() for r in np.linspace(a+3, b-3, 7))
print(f"manufactured n={n} Nr={Nr}: final |F| {np.linalg.norm(A.F(x)):.2e}, max|psi - psi*| {err:.2e}  ({time.time()-t0:.0f}s)")
