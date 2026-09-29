"""STEP 1 OF §62: IS J NEARLY SINGULAR, AND IF SO WHERE DOES THE NEAR-KERNEL LIVE?

THE METHOD: SHRINK UNTIL THE OBJECT IS EXACTLY COMPUTABLE. At the production size N = 16003 the Jacobian
is only available through matvecs, and sigma_min needs J^H too. So drop to K = 1, Nr = 24, Nt = 20
(N = 1923) where J can be formed COLUMN BY COLUMN from 1923 residual evaluations and the SVD is exact.
A defect that is STRUCTURAL -- a missing constraint, an inconsistent ladder closure, an unkilled
symmetry -- is present at every size; only a resolution-dependent one would hide here. (J was verified
complex-linear in §62, ratio 5e-5, so column-by-column construction is legitimate.)

WHAT THE ANSWER MEANS:
  sigma_min/sigma_max ~ 1e-12   -> J IS SINGULAR. The huge Newton step is CORRECT, Newton is following a
      near-kernel, and the defect is a MISSING CONSTRAINT -- mathematics, not numerics. The right
      singular vector then NAMES it: print how its norm is distributed over (psi_k, om_k) per harmonic
      and over interior/wall/outer rows, and compare it against the TIME-TRANSLATION mode
      delta om_k = i k om_k, which the phase row is supposed to kill.
  sigma_min/sigma_max ~ 1e-3    -> J is healthy and the failure is conditioning of M J; go to §62 step 2
      (the field of values).
"""
import os, numpy as np, steadyom, hopfom, orbit

orbit.K = int(os.environ.get('SK', '1'))
orbit.Nr = int(os.environ.get('SNR', '24')); orbit.Nt = int(os.environ.get('SNT', '20'))
orbit.Rn = float(os.environ.get('SRN', '8.0')); orbit.AM = float(os.environ.get('SAM', '0.60'))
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
print("K=%d Nr=%d Nt=%d R_n=%.0f  N=%d   |F|=%.3e   steady |res|=%.1e  sigma=%+.5f Om=%.5f"
      % (K, orbit.Nr, orbit.Nt, orbit.Rn, N, np.abs(F).max(), hh[-1], le.real, Om0), flush=True)

t = 1e-5
J = np.empty((N, N), complex)
for j in range(N):
    e = np.zeros(N, complex); e[j] = 1.0
    J[:, j] = (orbit.resid(a, X + t*e, eps, phi) - F)/t
print("  J formed (%d x %d)" % (N, N), flush=True)

U, S, Vh = np.linalg.svd(J)
print("\n  sigma_max = %.6e   sigma_min = %.6e   cond = %.4e" % (S[0], S[-1], S[0]/S[-1]), flush=True)
print("  smallest six singular values: " + "  ".join("%.4e" % s for s in S[-6:]), flush=True)

v = Vh[-1].conj()
def blk(lbl, sl): return "%s %.4f" % (lbl, np.linalg.norm(v[sl])/np.linalg.norm(v))
parts = []
for k in range(K+1):
    parts.append(blk("psi%d" % k, slice(2*n*k, 2*n*k+n)))
    parts.append(blk("om%d" % k,  slice(2*n*k+n, 2*n*k+2*n)))
parts.append(blk("scalars", slice(-3, None)))
print("\n  RIGHT NULL VECTOR, fraction of norm per block:\n    " + " | ".join(parts), flush=True)

# where in the annulus? interior vs wall vs outer, on the om_1 block
w = v[2*n+n:2*n+2*n].reshape(a.Nr, a.Nt)
tot = np.linalg.norm(w)
if tot > 0:
    print("    within om_1: wall row %.4f | outer row %.4f | interior %.4f"
          % (np.linalg.norm(w[0])/tot, np.linalg.norm(w[-1])/tot, np.linalg.norm(w[1:-1])/tot), flush=True)

# compare against the TIME-TRANSLATION mode delta om_k = i k om_k
t2 = np.zeros(N, complex)
for k in range(1, K+1):
    s = 2*n*k
    t2[s:s+n] = 1j*k*X[s:s+n]; t2[s+n:s+2*n] = 1j*k*X[s+n:s+2*n]
if np.linalg.norm(t2) > 0:
    t2 /= np.linalg.norm(t2)
    print("\n  |<null vector, time-translation mode>| = %.6f   (1 = the phase row failed to kill it)"
          % abs(np.vdot(t2, v)), flush=True)
    print("  |J @ time-translation mode| / sigma_max = %.4e   (0 = it IS an exact kernel direction)"
          % (np.linalg.norm(J@t2)/S[0]), flush=True)
