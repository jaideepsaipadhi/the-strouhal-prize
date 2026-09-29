"""GAP 1, THE RE-SEED: FIND Re_c, SEED THE LADDER THERE, AND TAKE THE STEP WITH A DIRECT SOLVE.

§63 showed the first continuation step failed because the eps-parametrisation was seeded at Re = 50 where
sigma = +0.047, not at Re_c where sigma = 0: at sigma != 0 the k=1 block is invertible, L_1 om_1 = 0
forces om_1 = 0, and <om_1,phi> = eps is inconsistent at leading order, leaving Re constrained only at
O(eps) and J singular to that order (sigma_min/sigma_max = 4.7e-11).

TWO DELIBERATE CHOICES THAT MAKE THIS DECISIVE RATHER THAN SUGGESTIVE:
  * SIZE. K=1, Nr=24, Nt=20, R_n=8 -- the configuration where §63 formed J exactly. N = 1923, so the
    Jacobian is DENSE-SOLVABLE. NO GMRES, NO PRECONDITIONER. Every preconditioner suspect (§§58, 60, 61,
    62) is removed from the experiment by construction, so what is tested is the MATHEMATICS of the
    re-seed and nothing else.
  * PREDICTION, from §63 and stated before the run: seeded at Re_c, sigma_min(J) must rise from 3.3e-08
    to O(sigma' eps) ~ 1e-06 or better, and Newton must CONVERGE.

STEP 1: bisect sigma(Re) = 0 with hopfom to locate Re_c on THIS operator and grid.
STEP 2: seed the ladder at Re_c, eps = 0, and report sigma_min(J) -- the falsifiable number.
STEP 3: Newton with direct dense solves at a small eps, then continue.
"""
import os, numpy as np, steadyom, hopfom, orbit

orbit.K = 1; orbit.Nr = 24; orbit.Nt = 20; orbit.Rn = 8.0; orbit.AM = 0.60
K, Nr, Nt, Rn, AM = orbit.K, orbit.Nr, orbit.Nt, orbit.Rn, orbit.AM


def sig(Re):
    _, _, _, _, le, _ = hopfom.hopf(Nr, Nt, Rn, Re, verbose=False, a=AM)
    return le.real, le.imag


print("STEP 1: bisect sigma(Re) = 0 at Nr=%d Nt=%d R_n=%.0f" % (Nr, Nt, Rn), flush=True)
lo, hi = 30.0, 50.0
slo, _ = sig(lo); shi, _ = sig(hi)
print("   sigma(%.2f) = %+.6f    sigma(%.2f) = %+.6f" % (lo, slo, hi, shi), flush=True)
if slo*shi > 0:
    print("   NO BRACKET -- widening"); lo = 20.0; slo, _ = sig(lo)
    print("   sigma(%.2f) = %+.6f" % (lo, slo), flush=True)
for it in range(9):
    mid = 0.5*(lo+hi); sm, Om_m = sig(mid)
    if sm*slo > 0: lo, slo = mid, sm
    else: hi, shi = mid, sm
    print("   it %d  Re = %.5f  sigma = %+.3e  Om = %.5f" % (it, mid, sm, Om_m), flush=True)
Rec = 0.5*(lo+hi); s_c, Om_c = sig(Rec)
print("   *** Re_c = %.5f   sigma = %+.3e   Om_c = %.6f   St = %.4f ***" % (Rec, s_c, Om_c, Om_c/np.pi), flush=True)

print("\nSTEP 2: seed the ladder at Re_c and measure sigma_min(J)", flush=True)
a, psi0, om0, D0, hh = steadyom.solve(Nr, Nt, Rn, Rec, verbose=False, amap=AM)
_, _, _, _, le, vec = hopfom.hopf(Nr, Nt, Rn, Rec, verbose=False, a=AM)
n = a.n
om1 = vec[n:2*n]/np.linalg.norm(vec[n:2*n]); phi = om1.copy()
N = 2*n*(K+1) + 3


def build(X, eps):
    F = orbit.resid(a, X, eps, phi)
    J = np.empty((N, N), complex); t = 1e-5
    for j in range(N):
        e = np.zeros(N, complex); e[j] = 1.0
        J[:, j] = (orbit.resid(a, X + t*e, eps, phi) - F)/t
    return F, J


X = np.zeros(N, complex)
X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel(); X[-3] = D0; X[-2] = Om_c; X[-1] = Rec
eps0 = 5e-4
X[2*n:3*n] = eps0*vec[:n]/np.linalg.norm(vec[n:2*n]); X[3*n:4*n] = eps0*om1
F, J = build(X, eps0)
S = np.linalg.svd(J, compute_uv=False)
print("   |F| = %.4e   sigma_max = %.4e  sigma_min = %.4e  ratio = %.4e"
      % (np.abs(F).max(), S[0], S[-1], S[-1]/S[0]), flush=True)
print("   *** §63 at Re=50 gave ratio 4.7e-11.  PREDICTION: this must be far larger. ***", flush=True)

print("\nSTEP 3: Newton with DIRECT dense solves (no GMRES, no preconditioner)", flush=True)
for eps in (5e-4, 1e-3, 2e-3, 4e-3):
    if eps != eps0:
        X[2*n:3*n] *= eps/eps0; X[3*n:4*n] *= eps/eps0; eps0 = eps
    print("   --- eps = %.2e ---" % eps, flush=True)
    for it in range(6):
        F, J = build(X, eps)
        nrm = np.abs(F).max()
        print("      it %d  |F| = %.4e   Om = %.6f  Re = %.5f  C_D = %.5f"
              % (it, nrm, X[-2].real, X[-1].real, X[-3].real), flush=True)
        if nrm < 1e-10: print("      CONVERGED", flush=True); break
        X = X + np.linalg.solve(J, -F)
