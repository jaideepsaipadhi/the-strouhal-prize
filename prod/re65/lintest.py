"""THE MATHEMATICS OF THE FAILURE: IS J COMPLEX-LINEAR AT ALL?

GMRES builds a Krylov space with COMPLEX coefficients and assumes J(alpha v) = alpha J(v). That is an
assumption about the operator, not about the preconditioner -- and it is the one assumption nothing in
§§58-61 tested.

THE DERIVATION. orbit.resid imposes reality by CONSTRUCTION:
      P[-k] = conj(ps[k]),   O[-k] = conj(om[k]),
and the advection sums over j from -K to K, so the residual depends on BOTH X AND conj(X). The drag row
takes om[0].real and the amplitude row splits amp into .real and .imag. *** THE MAP X -> resid(X) IS
THEREFORE NOT HOLOMORPHIC: IT IS ONLY REAL-LINEAR IN ITS DERIVATIVE. *** For such a map
      J(i v)  =  A (i v) + B conj(i v)  =  i(A v - B conj(v))  !=  i(A v + B conj(v))  =  i J(v)
unless the antiholomorphic part B vanishes. A Krylov method run in complex arithmetic on a merely
real-linear operator is not solving any linear system, which is exactly what "gmres info = maxiter,
independent of the preconditioner" looks like.

THE TEST, one line and decisive:  compare J(i v) against i J(v).
      equal to roundoff  ->  J is complex-linear, this diagnosis is dead, and the suspect list moves on
                             to the harmonic off-diagonal coupling;
      different at O(1)  ->  the antiholomorphic part B is the mechanism, and GMRES was never solving
                             the system. THE FIX IS THEN STANDARD AND CHEAP: REALIFY -- carry (Re, Im) as
                             separate real unknowns of twice the length, so the operator is genuinely
                             linear over R, and run GMRES in real arithmetic.
It also measures ||B||/||A||, i.e. HOW non-holomorphic, via   |J(iv) - iJ(v)| / |2 i J(v)|.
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
t = 1e-5
def Jv(v): return (orbit.resid(a, X + t*v, eps, phi) - F)/t

rng = np.random.default_rng(0)
print("|F| = %.4e ,  t = %.0e\n" % (np.abs(F).max(), t), flush=True)
print("   trial     |J(v)|        |J(iv) - i J(v)|     ratio  (0 = holomorphic, ~1 = fully real-linear)", flush=True)
for trial in range(3):
    v = rng.standard_normal(N) + 1j*rng.standard_normal(N); v /= np.linalg.norm(v)
    Jvv = Jv(v); Jiv = Jv(1j*v)
    d = np.linalg.norm(Jiv - 1j*Jvv)
    print("   %5d   %.6e   %.6e   %.4f" % (trial, np.linalg.norm(Jvv), d, d/(2*np.linalg.norm(Jvv))), flush=True)
print("\n  ratio ~ 0      => complex-linear; diagnosis dead.", flush=True)
print("  ratio O(0.1-1) => ANTIHOLOMORPHIC PART PRESENT; GMRES in complex arithmetic was never solving", flush=True)
print("                    the system, and the fix is to REALIFY the unknowns.", flush=True)
