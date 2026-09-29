"""WHY THE FIRST NEWTON STEP DIVERGED: is the finite-difference Jacobian noise-dominated?

orbnewt it 0 -> it 1 took |F| from 2.0067e-06 to 1.0792e-01 with gmres info = 12 (maxiter, NOT
converged). The suspicion is ARITHMETIC, not mathematics: F itself is ~2e-6, and Jv = (resid(X+tv)-F)/t
differences two nearly equal residuals. Too small a t and the difference is roundoff; too large and it is
nonlinearity.

TEST: compute Jv for a FIXED v across eight decades of t and compare consecutive results.
  A PLATEAU in |Jv| with small relative change  => a usable window exists, and it names the right t.
  NO PLATEAU                                    => finite differences cannot be used at this residual
     level and the Jacobian must be ASSEMBLED ANALYTICALLY -- which is ordinary work, since the harmonic
     coupling blocks have exactly the form of omann's production terms, already written and validated.
"""
import numpy as np, steadyom, hopfom, orbit

K = orbit.K
a, psi0, om0, D0, hh = steadyom.solve(orbit.Nr, orbit.Nt, orbit.Rn, 50.0, verbose=False, amap=orbit.AM)
_, _, _, _, le, vec = hopfom.hopf(orbit.Nr, orbit.Nt, orbit.Rn, 50.0, verbose=False, a=orbit.AM)
n = a.n; Om0 = le.imag
om1 = vec[n:2*n]/np.linalg.norm(vec[n:2*n]); phi = om1.copy()
N = 2*n*(K+1) + 3
X = np.zeros(N, complex)
X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel(); X[-3] = D0; X[-2] = Om0; X[-1] = 50.0
eps = 5e-4
X[2*n:3*n] = eps*vec[:n]/np.linalg.norm(vec[n:2*n]); X[3*n:4*n] = eps*om1

F = orbit.resid(a, X, eps, phi)
print("|F| = %.4e   |X|_max = %.4e   N = %d" % (np.abs(F).max(), np.abs(X).max(), N), flush=True)

rng = np.random.default_rng(0)
v = rng.standard_normal(N) + 1j*rng.standard_normal(N); v /= np.linalg.norm(v)

print("\n      t          |Jv|          rel. change vs previous t", flush=True)
prev = None
for e in range(-10, -1):
    t = 10.0**e
    Jv = (orbit.resid(a, X + t*v, eps, phi) - F)/t
    nj = np.linalg.norm(Jv)
    rc = "" if prev is None else "    %.3e" % (np.linalg.norm(Jv-prev)/max(nj, 1e-300))
    print("   1e%-4d   %.6e%s" % (e, nj, rc), flush=True)
    prev = Jv
print("\n  PLATEAU => use that t in orbnewt.  NO PLATEAU => assemble the Jacobian analytically.", flush=True)
