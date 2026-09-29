"""GAP 1c: THE PRODUCTION CONTINUATION. K=2, TRUNCATED-SVD NEWTON, CONTINUED IN eps.

RUN:   cd /root/cyl/prod && nohup python3 -u orbprod.py > orbprod.log 2>&1 &
       tail -f orbprod.log
KNOBS (environment): PK (harmonics, default 2), PNR/PNT (grid, default 32/28), PRN (R_n, default 12),
       PCUT (TSVD cut, default 1e-6), PEPS (comma list of eps).
COST: one Jacobian = N residual evaluations + one SVD, N = 2*Nr*Nt*(K+1)+3. At 32x28/K=2, N = 5379:
       expect ~8-15 min per Jacobian and ~2-4 h for the whole sweep. It is embarrassingly serial; do
       NOT run it alongside anything that wants the cores.

WHY THIS CONFIGURATION, from the fifty-fifth closeout (all measured, none assumed):
  * The ladder is CONSISTENT: rank 1923/1923, lstsq min ||J dX + F||/||F|| = 2.7e-12. The defect was
    never the mathematics.
  * The defect is the LINEAR SOLVE. Plain LU amplifies the leftover residual along the near-null
    direction by 1/sigma_min ~ 1.6e7 and stalls at a 1.18x drop. TRUNCATED-SVD Newton, dropping the one
    direction below the spectral gap, took |F| from 2.9472e-07 to 4.4417e-11 IN ONE STEP.
  * The near-null direction IS the steady-branch tangent (right null vector: Re 0.95, om_0 0.29,
    psi_0 0.11, k=1 block EXACTLY 0.000). It is pinned by eps, not by the equations, so Newton must not
    solve along it. That is what the truncation expresses.
  * cond(J) = 5.46e6/eps EXACTLY (p = 1.0000): CONDITIONING IMPROVES WITH LARGER eps. The standard
    instinct to start at eps -> 0 is backwards here. Hence the sweep starts at 1e-2, not 1e-4.
  * |F_seed| = 2.95 eps^2, entirely in the k=0 vorticity row (the mean-flow correction).

WHY K = 2 AND NOT 1. The quadratic self-interaction of the k=1 mode generates a SECOND HARMONIC at
O(eps^2), and orbit.resid DROPS those terms (`if abs(m) <= K`) rather than aliasing them. At K=1 the
residual therefore cannot fall below the truncation error, which is why orbfix plateaued at 4.4e-11.
K=2 admits the harmonic the physics generates. K=3 is the next rung if the K=2 plateau is still visible.

THE TWO THINGS THIS RUN MUST ESTABLISH:
  (1) |F| falls by >= 3 orders at every eps and the plateau DROPS when K goes 1 -> 2 (confirming the
      plateau was truncation, not noise);
  (2) mu = Re - Re_c comes out POSITIVE with mu/eps^2 roughly CONSTANT across eps -- the supercritical
      Hopf branch being tracked. THIS IS THE OPEN QUESTION: under TSVD at K=1, Re moved only in the 8th
      decimal because the truncated direction carries the Re component. So this run computes mu TWO
      WAYS and compares: (a) from the TSVD solve directly, (b) by RESTORING the truncated direction
      through the amplitude condition -- solve the 1-D problem for the coefficient of the truncated
      right singular vector that best satisfies the full residual. If (b) gives mu > 0 ~ eps^2 while
      (a) gives ~0, the truncation is correct for the FIELDS and mu must be recovered separately, which
      is the standard pseudo-arclength situation and is a solved problem.
If mu still will not track, the next move is PSEUDO-ARCLENGTH: add the arclength row
      <dX/ds, X - X_prev> - ds = 0
which pins exactly the steady-branch tangent the truncation removes, and makes the bordered system
nonsingular without truncation at all. That row is three lines and is sketched at the bottom.
"""
import os, numpy as np, steadyom, hopfom, orbit

PK  = int(os.environ.get('PK', '2'))
PNR = int(os.environ.get('PNR', '32')); PNT = int(os.environ.get('PNT', '28'))
PRN = float(os.environ.get('PRN', '12.0')); PAM = float(os.environ.get('PAM', '0.60'))
CUT = float(os.environ.get('PCUT', '1e-6'))
EPS = [float(x) for x in os.environ.get('PEPS', '1e-2,2e-2,4e-2,8e-2').split(',')]

orbit.K = PK; orbit.Nr = PNR; orbit.Nt = PNT; orbit.Rn = PRN; orbit.AM = PAM
K, Nr, Nt, Rn, AM = orbit.K, orbit.Nr, orbit.Nt, orbit.Rn, orbit.AM


def mode_at(Re, prev=None, itmax=12, relax=0.6, tol=1e-10):
    """eigenvector continuation ONLY -- never St proximity (that was §64's branch jumping)."""
    a, psi, om, D0, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=AM)
    le, vec, _ = hopfom.modes(a, psi, om, 0.0, 8, 0.02+0.45j, prev=prev)
    for _ in range(itmax):
        new, vec, _ = hopfom.modes(a, psi, om, le, 8, 0.02+0.45j, prev=vec)
        step = abs(new-le); le = le + relax*(new-le)
        if step < tol: break
    return a, psi, om, D0, le, vec


print("=== GAP 1c PRODUCTION: K=%d Nr=%d Nt=%d R_n=%.0f  cut=%.0e ===" % (K, Nr, Nt, Rn, CUT), flush=True)

print("\nSTEP 1: Re_c on THIS grid, by eigenvector continuation then secant", flush=True)
prev = None; tab = []
for Re in np.arange(20.0, 56.1, 3.0):
    a, psi, om, D0, le, prev = mode_at(Re, prev)
    tab.append((Re, le.real, le.imag))
    print("   Re = %5.1f  sigma = %+.6f  Om = %.6f  St = %.4f" % (Re, le.real, le.imag, le.imag/np.pi), flush=True)
s = np.array([t[1] for t in tab])
if not np.all(np.diff(s) > 0):
    print("   sigma NOT monotone -- tracking is wrong, STOPPING (this is §64's failure mode)"); raise SystemExit
i = int(np.argmax(s > 0))
if i == 0: print("   no sign change in the sweep -- widen it"); raise SystemExit
x0, y0 = tab[i-1][0], s[i-1]; x1, y1 = tab[i][0], s[i]
for it in range(10):
    xm = x1 - y1*(x1-x0)/(y1-y0)
    a, psi0, om0, D0, le, prev = mode_at(xm, prev); ym = le.real
    print("   secant %d  Re = %.8f  sigma = %+.4e  Om = %.8f" % (it, xm, ym, le.imag), flush=True)
    x0, y0, x1, y1 = x1, y1, xm, ym
    if abs(ym) < 1e-11: break
REC, Om_c = x1, le.imag
SP = (tab[i][1]-tab[i-1][1])/(tab[i][0]-tab[i-1][0])
print("   *** Re_c = %.8f  |sigma| = %.3e  Om_c = %.8f  St = %.6f  sigma' = %.4e ***"
      % (REC, abs(y1), Om_c, Om_c/np.pi, SP), flush=True)
if abs(y1) > 1e-6:
    print("   sigma(Re_c) not below 1e-6 -- STOPPING"); raise SystemExit

n = a.n; N = 2*n*(K+1) + 3
om1 = vec = None
_, _, _, _, le, vec = mode_at(REC, prev)
om1 = vec[n:2*n]/np.linalg.norm(vec[n:2*n]); phi = om1.copy()
ps1 = vec[:n]/np.linalg.norm(vec[n:2*n])
print("   N = %d" % N, flush=True)


def jac(X, eps):
    F = orbit.resid(a, X, eps, phi)
    J = np.empty((N, N), complex); t = 1e-5
    for j in range(N):
        e = np.zeros(N, complex); e[j] = 1.0
        J[:, j] = (orbit.resid(a, X + t*e, eps, phi) - F)/t
    return F, J


X = np.zeros(N, complex)
X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel()
X[-3] = D0; X[-2] = Om_c; X[-1] = REC
X[2*n:3*n] = EPS[0]*ps1; X[3*n:4*n] = EPS[0]*om1
prev_eps = EPS[0]
rows = []

print("\nSTEP 2: TRUNCATED-SVD NEWTON, continued in eps", flush=True)
for eps in EPS:
    if eps != prev_eps:
        X[2*n:2*n*(K+1)] *= eps/prev_eps          # tangent predictor on ALL k>=1 blocks
        prev_eps = eps
    F0 = np.abs(orbit.resid(a, X, eps, phi)).max()
    print("  --- eps = %.4e   |F_seed| = %.4e   (predicted cond %.2e) ---"
          % (eps, F0, 5.46e6/eps), flush=True)
    for it in range(10):
        F, J = jac(X, eps)
        nr = np.abs(F).max()
        U, S, Vh = np.linalg.svd(J)
        k = int((S > CUT*S[0]).sum())
        print("     it %d  |F| = %.4e  cond %.3e  rank %d/%d  Om = %.9f  Re = %.8f  C_D = %.7f"
              % (it, nr, S[0]/S[-1], k, N, X[-2].real, X[-1].real, X[-3].real), flush=True)
        if nr < 1e-12: print("     CONVERGED", flush=True); break
        dX = -(Vh[:k].conj().T @ ((U[:, :k].conj().T @ F)/S[:k]))
        lam = 1.0
        for _ in range(16):
            if np.abs(orbit.resid(a, X + lam*dX, eps, phi)).max() < nr: break
            lam *= 0.5
        else:
            print("     no descent; |dX| = %.3e" % np.linalg.norm(dX), flush=True); break
        X = X + lam*dX
    # mu recovered TWO WAYS
    F, J = jac(X, eps)
    U, S, Vh = np.linalg.svd(J); k = int((S > CUT*S[0]).sum())
    mu_a = X[-1].real - REC
    v_t = Vh[k:].conj().T                       # the truncated right singular directions
    if v_t.shape[1] > 0:                        # (b) restore them by least squares on the full residual
        c, *_ = np.linalg.lstsq(J @ v_t, -F, rcond=None)
        mu_b = mu_a + float(np.real(v_t @ c)[-1])
    else:
        mu_b = mu_a
    nr = np.abs(orbit.resid(a, X, eps, phi)).max()
    print("     RESULT |F| %.4e -> %.4e (drop %.2e x)" % (F0, nr, F0/max(nr, 1e-300)), flush=True)
    print("     mu(a, TSVD) = %+.6e  mu/eps^2 = %+.6e" % (mu_a, mu_a/eps**2), flush=True)
    print("     mu(b, restored) = %+.6e  mu/eps^2 = %+.6e" % (mu_b, mu_b/eps**2), flush=True)
    print("     Om = %.9f  St = %.7f  C_D = %.7f  |<phi,om_1>| = %.6e\n"
          % (X[-2].real, X[-2].real/np.pi, X[-3].real, abs(np.vdot(phi, X[3*n:4*n]))), flush=True)
    rows.append((eps, nr, mu_a, mu_b, X[-2].real, X[-3].real))

print("=== SUMMARY ===", flush=True)
print("   eps        |F|         mu(TSVD)      mu(restored)   mu_b/eps^2     Om           C_D", flush=True)
for e, f, ma, mb, o, cd in rows:
    print("   %.3e  %.3e  %+.5e  %+.5e  %+.5e  %.7f  %.6f" % (e, f, ma, mb, mb/e**2, o, cd), flush=True)
print("\n   mu_b > 0 and mu_b/eps^2 ROUGHLY CONSTANT => supercritical Hopf branch TRACKED => GAP 1c OPEN", flush=True)
print("   FOR BUSINESS. If mu will not track, add PSEUDO-ARCLENGTH instead of truncating:", flush=True)
print("     keep a tangent vector tau (the right singular vector below the gap, normalised),", flush=True)
print("     append the row   <tau, X - X_prev> - ds = 0   and the unknown ds,", flush=True)
print("     and solve the (N+1)x(N+1) system with a plain LU. That row pins EXACTLY the", flush=True)
print("     steady-branch tangent the truncation discards, so no truncation is needed at all.", flush=True)
