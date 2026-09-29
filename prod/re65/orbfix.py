"""GAP 1, THE FIX: GAUSS-NEWTON WITH THE NEAR-NULL DIRECTION TRUNCATED (and an LM control).

WHAT IS NOW ESTABLISHED, all measured, none assumed:
  * consist.py: J has FULL RANK 1923 and F lies ENTIRELY in range(J) --
        lstsq min ||J dX + F||/||F|| = 2.74e-12 (eps=1e-2) and 2.58e-15 (eps=5e-4).
    THE SYSTEM IS CONSISTENT. No missing unknown, no wrong equation, no missing harmonic.
  * The seed residual is 100% IN THE k=0 VORTICITY ROW -- purely the O(eps^2) mean-flow / Reynolds
    stress correction, exactly what the linear Hopf seed must be wrong by, and exactly what om_0 is
    free to absorb. |F| = 2.95 eps^2 to three digits.
  * border.py: sigma_min/sigma_max = 1.83e-7 * eps EXACTLY (p = 1.0000), i.e. cond = 5.46e6/eps,
    confirmed to four digits (5.458e8 at eps = 1e-2). This is the HOPF NORMAL FORM (Re - Re_c ~ eps^2),
    not a defect, and it is not removable -- the Om-column scan was flat over eight decades.
  * nullvec.py: the right null vector IS the steady-branch tangent (Re 0.95, om_0 0.29, psi_0 0.11,
    k=1 block EXACTLY 0.000); the left null vector is entirely in the k=1 rows; s_min(L_1)/s_max(L_1)
    = 4.45e-14, which is the DEFINITION of Re_c, not a bug.

WHY NEWTON STALLED ANYWAY. At the seed F is 100% in om_0, a WELL-CONDITIONED direction, so the first
step is clean -- LU gave |dX| = 1.79e-5 against lstsq's 1.90e-5, the same step. After that step the
remaining residual picks up a component along the NEAR-NULL direction, where a plain LU solve amplifies
it by 1/sigma_min ~ 1.6e7. The step explodes and no lambda down to 6e-5 reduces |F|. That is precisely
the `no descent at |dX| = ...` seen at BOTH eps = 5e-4 and eps = 1e-2 with identical 1.18x drops --
identical because the mechanism is the solve, not the conditioning (20x better conditioning, same
result) and not the mathematics (the system is consistent).

THE FIX. The singular spectrum has a CLEAN GAP: ... 4.2164e-03, 4.3866e-05, 6.3964e-08 -- three orders
between the last two. The direction below the gap is the steady-branch tangent, which is pinned by eps
and NOT by the equations, so Newton must not solve along it. Two standard cures, both run here:
  (A) TRUNCATED SVD / pseudoinverse: drop singular directions below a cut placed in the gap.
  (B) LEVENBERG-MARQUARDT: solve (J^H J + mu I) dX = -J^H F, which damps the same direction smoothly.
Success criterion, stated in advance: |F| must fall by at least three orders and keep falling, and
mu = Re - Re_c must come out POSITIVE with mu/eps^2 roughly constant (supercritical Hopf branch).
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
print("Re_c = %.6f  Om_c = %.6f  N = %d\n" % (REC, Om_c, N), flush=True)


def jac(X, eps):
    F = orbit.resid(a, X, eps, phi)
    J = np.empty((N, N), complex); t = 1e-5
    for j in range(N):
        e = np.zeros(N, complex); e[j] = 1.0
        J[:, j] = (orbit.resid(a, X + t*e, eps, phi) - F)/t
    return F, J


def seed(eps):
    X = np.zeros(N, complex)
    X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel()
    X[-3] = D0; X[-2] = Om_c; X[-1] = REC
    X[2*n:3*n] = eps*ps1; X[3*n:4*n] = eps*om1
    return X


def run(mode, eps, nit=7, cut=1e-6):
    X = seed(eps); F0 = np.abs(orbit.resid(a, X, eps, phi)).max()
    print("--- %s   eps = %.3e   |F_seed| = %.4e ---" % (mode, eps, F0), flush=True)
    for it in range(nit):
        F, J = jac(X, eps)
        nr = np.abs(F).max()
        print("   it %d  |F| = %.4e   Om = %.8f  Re = %.7f  C_D = %.6f"
              % (it, nr, X[-2].real, X[-1].real, X[-3].real), flush=True)
        if nr < 1e-12: print("   CONVERGED", flush=True); break
        if mode == "TSVD":
            U, S, Vh = np.linalg.svd(J)
            k = int((S > cut*S[0]).sum())
            dX = -(Vh[:k].conj().T @ ((U[:, :k].conj().T @ F)/S[:k]))
            if it == 0: print("      rank kept %d/%d  (cut %.0e, s_k = %.3e)" % (k, N, cut, S[k-1]), flush=True)
        else:
            JH = J.conj().T; g = JH @ F; A = JH @ J
            lm = 1e-8*np.trace(A).real/N
            dX = -np.linalg.solve(A + lm*np.eye(N), g)
        lam = 1.0
        for _ in range(16):
            if np.abs(orbit.resid(a, X + lam*dX, eps, phi)).max() < nr: break
            lam *= 0.5
        else:
            print("   no descent; |dX| = %.3e" % np.linalg.norm(dX), flush=True); break
        X = X + lam*dX
    nr = np.abs(orbit.resid(a, X, eps, phi)).max()
    mu = X[-1].real - REC
    print("   RESULT |F| %.4e -> %.4e  (drop %.2e x)" % (F0, nr, F0/max(nr, 1e-300)), flush=True)
    print("   mu = %+.6e  mu/eps^2 = %+.6e  Om = %.8f  St = %.6f  C_D = %.6f\n"
          % (mu, mu/eps**2, X[-2].real, X[-2].real/np.pi, X[-3].real), flush=True)
    return X


for eps in (1e-2, 3e-2):
    run("TSVD", eps)
    run("LM", eps)
print("drop >= 1e3 and mu/eps^2 positive & steady => GAP 1 IS A SOLVE, AND IT WORKS.", flush=True)
