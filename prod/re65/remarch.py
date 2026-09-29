"""MARCH Re UPWARD WITH Re AS THE CONTINUATION PARAMETER, AND EXTRACT THE LANDAU COEFFICIENT.

WHY Re IS NOW THE RIGHT PARAMETER. The branch is supercritical for K >= 2 (K=2: mu = +3.670e-04 at
amp 7.427e-02; K=3: mu = +4.111e-04 at amp 4.849e-02, 62x clear of noise; K=1's mu < 0 is a truncation
artefact -- it drops the k=2 component that sets the Landau coefficient's sign). A supercritical branch
runs UP in Re, so Re is a monotone coordinate along it and parametrising by Re marches straight at the
target interval [50, 1000] instead of crawling in amplitude.

THE SYSTEM (minimal change to orbit.resid, eps = 0 so entry -2 is Re<phi,om_1> and -1 is Im<phi,om_1>):
    rows:     field eqs (2n(K+1)) | rd | PHASE Im<phi,om_1> = 0 | Re - Re_target = 0
    unknowns: fields              | D  | Om                     | Re
square at N, AMPLITUDE FREE. The trivial branch (om_1 = 0) also satisfies these, so the seed must come
from the previous converged point and the amplitude is watched every step -- amp collapsing toward 0
means Newton fell onto the steady branch and the run is stopped rather than reported.

THE LANDAU COEFFICIENT, DONE HONESTLY. mu = c2 amp^2 + c4 amp^4 + ... is ASYMPTOTIC as amp -> 0, so
    mu/amp^2 = c2 + c4 amp^2,
and c2 is the INTERCEPT of a straight-line fit of mu/amp^2 against amp^2 -- not the value of mu/amp^2
at whatever amplitude the run happened to reach. §71 reported mu/amp^2 rising 4.106e-02 -> 6.654e-02
over a 5% change in amp; extrapolating THAT pair alone gives a large negative intercept, which is why
the coefficient was NOT claimed. This run fits over the whole resolved range and reports the intercept
WITH ITS STANDARD ERROR, plus the lever arm (spread in amp^2) so the extrapolation can be judged.
*** IF THE INTERCEPT IS NOT MANY SIGMA FROM ZERO, c2 IS UNMEASURED AND IS REPORTED AS SUCH -- the
POSITIVE mu AT FINITE AMPLITUDE AND THE SIGN OF c2 ARE DIFFERENT CLAIMS. ***

GRID. CRN selects the domain radius, which is what sets Re_c: R_n = 8 gives Re_c = 26.9, far from the
physical 46.7, so the production runs use larger R_n with resolution to match.
"""
import os, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import steadyom, hopfom, orbit, ladjac

K = int(os.environ.get('RK', '2'))
Nr = int(os.environ.get('RNR', '24')); Nt = int(os.environ.get('RNT', '20'))
Rn = float(os.environ.get('RRN', '8.0')); AM = float(os.environ.get('RAM', '0.60'))
NS = int(os.environ.get('RNS', '40'))
orbit.K = K; orbit.Nr = Nr; orbit.Nt = Nt; orbit.Rn = Rn; orbit.AM = AM
rng = np.random.default_rng(0)


def mode_at(Re, prev=None, itmax=12, relax=0.6, tol=1e-10):
    a, psi, om, D0, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=AM)
    le, vec, _ = hopfom.modes(a, psi, om, 0.0, 8, 0.02+0.45j, prev=prev)
    for _ in range(itmax):
        new, vec, _ = hopfom.modes(a, psi, om, le, 8, 0.02+0.45j, prev=vec)
        step = abs(new-le); le = le + relax*(new-le)
        if step < tol: break
    return a, psi, om, D0, le, vec


print("=== Re-MARCH  K=%d  Nr=%d Nt=%d R_n=%.0f ===" % (K, Nr, Nt, Rn), flush=True)
prev = None; tab = []
for Re in np.arange(20.0, 80.1, 4.0):
    a, psi, om, D0, le, prev = mode_at(Re, prev)
    tab.append((Re, le.real, le.imag))
s = np.array([t[1] for t in tab])
if not np.any(s > 0):
    print("   no sign change in [20,80] -- widen"); raise SystemExit
i = int(np.argmax(s > 0))
x0, y0 = tab[i-1][0], s[i-1]; x1, y1 = tab[i][0], s[i]
for it in range(12):
    xm = x1 - y1*(x1-x0)/(y1-y0)
    a, psi0, om0, D0, le, prev = mode_at(xm, prev); ym = le.real
    x0, y0, x1, y1 = x1, y1, xm, ym
    if abs(ym) < 1e-11: break
REC, Om_c = x1, le.imag
a, psi0, om0, D0, le, vec = mode_at(REC, prev)
n = a.n; N = 2*n*(K+1) + 3
om1 = vec[n:2*n]/np.linalg.norm(vec[n:2*n]); phi = om1.copy()
ps1 = vec[:n]/np.linalg.norm(vec[n:2*n])
print("Re_c = %.8f   |sigma| = %.2e   Om_c = %.8f   St = %.6f   N = %d\n"
      % (REC, abs(y1), Om_c, Om_c/np.pi, N), flush=True)


def realify(X):
    X[0:2*n] = X[0:2*n].real.astype(complex); return X


def resid_Re(X, Ret):
    r = orbit.resid(a, X, 0.0, phi)
    r[-2] = r[-1]                      # phase
    r[-1] = X[-1].real - Ret           # pin Re
    return r


def jac_Re(X):
    J = ladjac.analytic_J(a, X, 0.0, phi, K).tolil()
    J[N-2, :] = 0.0; J[N-1, :] = 0.0
    base = 2*n + n
    for i2 in range(n):
        c = np.conj(phi[i2])
        if c.imag != 0: J[N-2, base+i2] = c.imag
    J[N-1, N-1] = 1.0
    return J.tocsc()


def solve_ref(J, rhs, sweeps=4):
    lu = spla.splu(J); dX = lu.solve(rhs)
    nb = max(np.linalg.norm(rhs), 1e-300)
    for _ in range(sweeps):
        r = rhs - J @ dX
        if np.linalg.norm(r)/nb < 1e-14: break
        dX = dX + lu.solve(r)
    v = rng.standard_normal(N) + 1j*rng.standard_normal(N); v /= np.linalg.norm(v); nv = 1.0
    for _ in range(4):
        w = lu.solve(v); nv = np.linalg.norm(w); v = w/nv
    return dX, np.linalg.norm(rhs - J@dX)/nb, nv


# seed just above Re_c with the amplitude the normal form suggests
X = np.zeros(N, complex)
X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel()
X[-3] = D0; X[-2] = Om_c; X[-1] = REC
a0 = 3e-2
X[2*n:3*n] = a0*ps1; X[3*n:4*n] = a0*om1

print(" Re          |F|        lin.res    amp         mu          mu/amp^2    noise      Om         C_D", flush=True)
dRe = 2e-3; Ret = REC + dRe; rows = []
for stp in range(NS):
    Xn = realify(X.copy()); Xn[-1] = Ret
    ok = False
    for it in range(20):
        F = resid_Re(Xn, Ret); nr = np.abs(F).max()
        if nr < 1e-12: ok = True; break
        J = jac_Re(Xn)
        try: dX, lin, nJi = solve_ref(J, -F)
        except Exception: break
        if not np.all(np.isfinite(dX)): break
        lam = 1.0
        for _ in range(16):
            if np.abs(resid_Re(realify(Xn + lam*dX), Ret)).max() < nr: break
            lam *= 0.5
        else: break
        Xn = realify(Xn + lam*dX)
    F = resid_Re(Xn, Ret); nr = np.abs(F).max()
    amp = abs(np.vdot(phi, Xn[3*n:4*n]))
    if nr > 1e-7 or amp < 1e-4:
        if amp < 1e-4:
            print("   amp collapsed to %.2e at Re = %.6f -- FELL ONTO THE STEADY BRANCH, stopping"
                  % (amp, Ret), flush=True); break
        dRe *= 0.5; Ret = X[-1].real + dRe
        if dRe < 1e-7: print("   dRe underflow at Re = %.6f, amp %.4e" % (X[-1].real, amp), flush=True); break
        continue
    mu = Ret - REC; noise = nJi*np.linalg.norm(F)
    print(" %.6f  %.3e  %.2e  %.6e  %+.4e  %+.4e  %.2e  %.7f  %.6f"
          % (Ret, nr, lin, amp, mu, mu/max(amp**2, 1e-300), noise, Xn[-2].real, Xn[-3].real), flush=True)
    rows.append((Ret, amp, mu, Xn[-2].real, Xn[-3].real))
    X = Xn.copy(); dRe = min(dRe*1.4, 2.0); Ret = X[-1].real + dRe

print("\n=== SUMMARY (K=%d, R_n=%.0f) ===" % (K, Rn), flush=True)
if len(rows) >= 3:
    amps = np.array([r[1] for r in rows]); mus = np.array([r[2] for r in rows])
    print("   Re reached %.6f (Re_c = %.6f);  amp %.4e -> %.4e"
          % (rows[-1][0], REC, amps[0], amps[-1]), flush=True)
    x = amps**2; y = mus/amps**2
    A = np.vstack([np.ones_like(x), x]).T
    coef, res, *_ = np.linalg.lstsq(A, y, rcond=None)
    c2, c4 = coef
    yhat = A@coef; dof = max(len(x)-2, 1)
    s2 = float(np.sum((y-yhat)**2)/dof)
    cov = s2*np.linalg.inv(A.T@A)
    se2 = float(np.sqrt(cov[0, 0]))
    print("   LANDAU FIT  mu/amp^2 = c2 + c4 amp^2  over %d points" % len(x), flush=True)
    print("     c2 = %+.6e  +/- %.3e   (%.1f sigma from 0)" % (c2, se2, abs(c2)/max(se2, 1e-300)), flush=True)
    print("     c4 = %+.6e ;  lever arm amp^2 in [%.3e, %.3e], ratio %.2f"
          % (c4, x.min(), x.max(), x.max()/max(x.min(), 1e-300)), flush=True)
    if abs(c2) > 3*se2 and x.max()/max(x.min(), 1e-300) > 3:
        print("     *** c2 MEASURED: %s ***"
              % ("SUPERCRITICAL (c2 > 0)" if c2 > 0 else "SUBCRITICAL (c2 < 0)"), flush=True)
    else:
        print("     *** c2 NOT MEASURED -- intercept within noise or lever arm too short.", flush=True)
        print("         mu > 0 at finite amplitude is still a fact; the SIGN OF c2 is not.", flush=True)
