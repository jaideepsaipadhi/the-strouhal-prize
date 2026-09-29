"""GAP 1: IS THE SYSTEM INCONSISTENT? THE SOLVER-FREE MEASUREMENT.

THE OBSERVATION THAT KILLED THE LAST TWO EXPLANATIONS. Newton stalls after removing a FIXED ~15% of the
residual, and the fraction is the SAME at eps = 5e-4 (cond 1.1e10) and at eps = 1e-2 (cond 5.5e8):
      eps = 5e-4 : |F| 7.3679e-10 -> 6.2507e-10   (drop 1.18x)
      eps = 1e-2 : |F| 2.9472e-07 -> 2.5032e-07   (drop 1.18x)
Twenty times better conditioning, IDENTICAL convergence. So the limiter is NOT conditioning (this run's
predecessor), and it is NOT the Hopf-normal-form eps-singularity (which does exist -- cond = 5.46e6/eps
was confirmed to four digits -- but is evidently not what stops Newton). Both explanations are dead.

A FIXED UNREACHABLE FRACTION, INDEPENDENT OF eps AND OF CONDITIONING, IS THE SIGNATURE OF AN
INCONSISTENT SYSTEM: F has a component outside range(J), and no dX can remove it.

THIS IS MEASURABLE EXACTLY AND WITHOUT ANY SOLVER. With J = U S V^H,
      unreachable fraction  =  || (I - P_range) F || / ||F||,   P_range = sum over s_i > tol of u_i u_i^H
and lstsq gives min_dX ||J dX + F|| directly. Neither depends on GMRES, on the preconditioner, on the
line search, or on the conditioning. THIS IS THE NUMBER THE WHOLE LEDGER HAS BEEN CIRCLING.

WHAT THE ANSWER MEANS, stated before the run:
  fraction ~ 0.85        -> the ladder as written has NO SOLUTION near the seed. A residual component
                            lives in a direction the unknowns cannot reach, and the fix is a MISSING
                            UNKNOWN or a WRONG EQUATION -- structural, not numerical. The block
                            decomposition of the unreachable part then NAMES which equation it is.
  fraction ~ 1e-8        -> the system is consistent and the stall is the LINE SEARCH or the step
                            computation, i.e. my own driver, and Newton needs a better globalisation.

IT ALSO SETTLES THE SECOND HARMONIC. K = 1 cannot represent the k=2 content that the quadratic
self-interaction of the k=1 mode generates at O(eps^2), and orbit.resid DROPS those terms
(`if abs(m) <= K`) rather than aliasing them. If the unreachable residual sits in the k=1 rows, the
truncation is the suspect and K = 2 is the fix; if it sits in the k=0 rows, it is the mean-flow
correction and something else is wrong.
"""
import numpy as np, steadyom, hopfom, orbit

orbit.K = 1; orbit.Nr = 24; orbit.Nt = 20; orbit.Rn = 8.0; orbit.AM = 0.60
K, Nr, Nt, Rn, AM = orbit.K, orbit.Nr, orbit.Nt, orbit.Rn, orbit.AM
REC = 26.901815


def mode_at(Re, prev=None, itmax=12, relax=0.6, tol=1e-10):
    a, psi, om, D0, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=AM)
    le, vec, _ = hopfom.modes(a, psi, om, 0.0, 8, 0.02+0.45j, prev=prev)
    for _ in range(itmax):
        new, vec, _ = hopfom.modes(a, psi, om, le, 8, 0.02+0.45j, prev=vec)
        step = abs(new-le); le = le + relax*(new-le)
        if step < tol: break
    return a, psi, om, D0, le, vec


prev = None
for Re in (20.0, 22.0, 24.0, 26.0):
    a, psi0, om0, D0, le, prev = mode_at(Re, prev)
a, psi0, om0, D0, le, vec = mode_at(REC, prev)
n = a.n; Om_c = le.imag
om1 = vec[n:2*n]/np.linalg.norm(vec[n:2*n]); phi = om1.copy()
ps1 = vec[:n]/np.linalg.norm(vec[n:2*n])
N = 2*n*(K+1) + 3
BL = [("psi_0", slice(0, n)), ("om_0", slice(n, 2*n)),
      ("psi_1", slice(2*n, 3*n)), ("om_1", slice(3*n, 4*n))]

for eps in (1e-2, 5e-4):
    X = np.zeros(N, complex)
    X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel()
    X[-3] = D0; X[-2] = Om_c; X[-1] = REC
    X[2*n:3*n] = eps*ps1; X[3*n:4*n] = eps*om1
    F = orbit.resid(a, X, eps, phi)
    J = np.empty((N, N), complex); t = 1e-5
    for j in range(N):
        e = np.zeros(N, complex); e[j] = 1.0
        J[:, j] = (orbit.resid(a, X + t*e, eps, phi) - F)/t
    U, S, Vh = np.linalg.svd(J)

    print("\n=== eps = %.3e   |F|_inf = %.4e   |F|_2 = %.4e ===" % (eps, np.abs(F).max(), np.linalg.norm(F)), flush=True)
    nF = np.linalg.norm(F)
    print("   WHERE F LIVES: " + " | ".join("%s %.4f" % (b, np.linalg.norm(F[s])/nF) for b, s in BL)
          + " | D %.4f | ampR %.4f | ampI %.4f"
          % (abs(F[-3])/nF, abs(F[-2])/nF, abs(F[-1])/nF), flush=True)

    for tol in (1e-6, 1e-9, 1e-12):
        keep = S > tol*S[0]
        Pf = U[:, keep] @ (U[:, keep].conj().T @ F)
        print("   rank tol %.0e: rank %4d   unreachable ||(I-P)F||/||F|| = %.6e"
              % (tol, keep.sum(), np.linalg.norm(F - Pf)/nF), flush=True)

    dX, *_ = np.linalg.lstsq(J, -F, rcond=None)
    res = np.linalg.norm(J @ dX + F)/nF
    print("   lstsq min ||J dX + F||/||F|| = %.6e     |dX| = %.4e" % (res, np.linalg.norm(dX)), flush=True)
    print("   (Newton in practice removed only ~15%%, i.e. ratio 0.85)", flush=True)

    p = U[:, -1]
    print("   |<p,F>|/||F|| = %.6e   (p = left null vector)" % (abs(np.vdot(p, F))/nF), flush=True)

    r = F - U[:, S > 1e-9*S[0]] @ (U[:, S > 1e-9*S[0]].conj().T @ F)
    nr = np.linalg.norm(r)
    if nr > 0:
        print("   UNREACHABLE PART LIVES: " + " | ".join("%s %.4f" % (b, np.linalg.norm(r[s])/nr) for b, s in BL)
              + " | D %.4f | ampR %.4f | ampI %.4f"
              % (abs(r[-3])/nr, abs(r[-2])/nr, abs(r[-1])/nr), flush=True)

print("\n  unreachable ~ 0.85  => NO SOLUTION near the seed: a missing unknown / wrong equation.", flush=True)
print("  unreachable ~ 1e-8  => consistent; the stall is my Newton driver, not the mathematics.", flush=True)
