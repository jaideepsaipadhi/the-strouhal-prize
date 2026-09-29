"""GAP 1c: PSEUDO-ARCLENGTH CONTINUATION OF THE PERIODIC BRANCH, ON THE ANALYTIC SPARSE JACOBIAN.

WHY THE eps-PARAMETRISATION CANNOT TRACK mu, AND WHY MY OWN STATEMENT OF THE FIX WAS HALF WRONG.
§68 left mu = Re - Re_c frozen at -1.28e-07 under BOTH the dense TSVD and the Keller bordered solve,
and diagnosed the border row tau^H dX = 0 as forbidding motion along the steady-branch tangent -- the
very direction that changes Re. That diagnosis is right. The proposed repair, "use the inhomogeneous
row tau^H (X + dX - X_prev) = ds", is NOT, as stated, because the eps-parametrised system is ALREADY
SQUARE: N unknowns (fields, D, Om, Re) against N equations (fields, rd, ampR, ampI). ADDING a row
over-determines it. *** THE ARCLENGTH ROW MUST REPLACE THE AMPLITUDE CONDITION, NOT SUPPLEMENT IT. ***

AND ONCE THE AMPLITUDE ROW IS GONE, THE PHASE ROW ALONE ADMITS THE STEADY BRANCH. om_1 = 0 satisfies
every field equation and the phase condition identically, so Newton converges to the steady state --
the classic trivial-branch trap. The arclength row is exactly what excludes it, by forcing a step of
PRESCRIBED SIZE ds along the branch tangent. So the two changes are one change:

    rows:      field equations (2n(K+1)) | rd | phase  Im<phi,om_1> = 0 | arclength Re<t, X-X_prev> = ds
    unknowns:  fields (2n(K+1))          | D  | Om                      | Re
    -> square at N = 2n(K+1)+3, with the AMPLITUDE now an OUTPUT rather than the parameter.

THE FIRST TANGENT IS PURELY THE k=1 MODE. The Hopf normal form gives Re - Re_c ~ c eps^2, so
dRe/ds = 0 at s = 0: the branch leaves the steady state in the pure amplitude direction. Hence
t_0 = (0, 0, psi_1-mode, om_1-mode, 0, 0, 0), normalised. Later tangents are secants of consecutive
converged points, which is what lets Re move and is the whole point.

EVERYTHING RUNS ON §68's ANALYTIC SPARSE JACOBIAN (verified to 1.5e-10, built in 0.26 s at N=1923 and
0.59 s at N=5379), with rows N-2 and N-1 overwritten by the phase and arclength rows. Solve by sparse
LU. No dense matrix, no SVD, no bordering.

SUCCESS CRITERION, STATED IN ADVANCE: mu must come out POSITIVE and grow like the SQUARE of the
amplitude, i.e. mu/|<phi,om_1>|^2 roughly CONSTANT across the continuation -- the supercritical Hopf
branch. A negative or wildly varying ratio means the branch is not being tracked.
"""
import os, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import steadyom, hopfom, orbit, ladjac

K = int(os.environ.get('AK', '1'))
Nr = int(os.environ.get('ANR', '24')); Nt = int(os.environ.get('ANT', '20'))
Rn = float(os.environ.get('ARN', '8.0')); AM = float(os.environ.get('AAM', '0.60'))
DS0 = float(os.environ.get('ADS', '2e-2')); NSTEP = int(os.environ.get('ANS', '14'))
orbit.K = K; orbit.Nr = Nr; orbit.Nt = Nt; orbit.Rn = Rn; orbit.AM = AM


def mode_at(Re, prev=None, itmax=12, relax=0.6, tol=1e-10):
    a, psi, om, D0, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=AM)
    le, vec, _ = hopfom.modes(a, psi, om, 0.0, 8, 0.02+0.45j, prev=prev)
    for _ in range(itmax):
        new, vec, _ = hopfom.modes(a, psi, om, le, 8, 0.02+0.45j, prev=vec)
        step = abs(new-le); le = le + relax*(new-le)
        if step < tol: break
    return a, psi, om, D0, le, vec


print("=== PSEUDO-ARCLENGTH, K=%d Nr=%d Nt=%d R_n=%.0f ===" % (K, Nr, Nt, Rn), flush=True)
print("STEP 1: Re_c on THIS grid by eigenvector continuation + secant", flush=True)
prev = None; tab = []
for Re in np.arange(20.0, 56.1, 3.0):
    a, psi, om, D0, le, prev = mode_at(Re, prev)
    tab.append((Re, le.real, le.imag))
    print("   Re = %5.1f  sigma = %+.6f  Om = %.6f" % (Re, le.real, le.imag), flush=True)
s = np.array([t[1] for t in tab])
if not np.all(np.diff(s) > 0):
    print("   sigma NOT monotone -- tracking wrong, STOP"); raise SystemExit
i = int(np.argmax(s > 0))
x0, y0 = tab[i-1][0], s[i-1]; x1, y1 = tab[i][0], s[i]
for it in range(10):
    xm = x1 - y1*(x1-x0)/(y1-y0)
    a, psi0, om0, D0, le, prev = mode_at(xm, prev); ym = le.real
    x0, y0, x1, y1 = x1, y1, xm, ym
    if abs(ym) < 1e-11: break
REC, Om_c = x1, le.imag
SP = (tab[i][1]-tab[i-1][1])/(tab[i][0]-tab[i-1][0])
print("   *** Re_c = %.8f  |sigma| = %.3e  Om_c = %.8f  sigma' = %.4e ***"
      % (REC, abs(y1), Om_c, SP), flush=True)

a, psi0, om0, D0, le, vec = mode_at(REC, prev)
n = a.n; N = 2*n*(K+1) + 3
om1 = vec[n:2*n]/np.linalg.norm(vec[n:2*n]); phi = om1.copy()
ps1 = vec[:n]/np.linalg.norm(vec[n:2*n])
print("   N = %d" % N, flush=True)


def resid_arc(X, t, Xp, ds):
    """field rows | rd | PHASE Im<phi,om_1> | ARCLENGTH Re<t, X-Xp> - ds"""
    r = orbit.resid(a, X, 0.0, phi)          # eps=0 => entry -2 is Re<phi,om1>, entry -1 is Im<phi,om1>
    r[-2] = r[-1]                            # phase
    r[-1] = np.real(np.vdot(t, X - Xp)) - ds  # arclength
    return r


def jac_arc(X, t):
    J = ladjac.analytic_J(a, X, 0.0, phi, K).tolil()
    J[N-2, :] = 0.0; J[N-1, :] = 0.0
    base = 2*n + n                            # om_1 columns
    for i2 in range(n):
        c = np.conj(phi[i2])
        if c.imag != 0: J[N-2, base+i2] = c.imag      # d(Im amp)/d(om_1), real direction
    tr = np.real(t)
    nz = np.nonzero(np.abs(tr) > 1e-300)[0]
    for i2 in nz: J[N-1, i2] = tr[i2]
    return J.tocsc()


# ---- seed: the steady state at Re_c, tangent purely in the k=1 block ----
X = np.zeros(N, complex)
X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel()
X[-3] = D0; X[-2] = Om_c; X[-1] = REC
t = np.zeros(N, complex)
t[2*n:3*n] = ps1; t[3*n:4*n] = om1
t /= np.linalg.norm(t)

print("\nSTEP 2: continuation.  criterion: mu > 0 and mu/amp^2 roughly CONSTANT\n", flush=True)
print("  step      ds        |F|         amp        mu = Re-Re_c    mu/amp^2      Om          C_D", flush=True)
Xp = X.copy(); ds = DS0; rows = []
for stp in range(NSTEP):
    Xn = Xp + ds*t                                     # predictor
    ok = False
    for it in range(12):
        F = resid_arc(Xn, t, Xp, ds)
        nr = np.abs(F).max()
        if nr < 1e-11: ok = True; break
        J = jac_arc(Xn, t)
        try:
            dX = spla.spsolve(J, -F)
        except Exception as e:
            print("   solve failed: %s" % e, flush=True); break
        if not np.all(np.isfinite(dX)): break
        lam = 1.0
        for _ in range(14):
            if np.abs(resid_arc(Xn + lam*dX, t, Xp, ds)).max() < nr: break
            lam *= 0.5
        else:
            break
        Xn = Xn + lam*dX
    F = resid_arc(Xn, t, Xp, ds); nr = np.abs(F).max()
    if not ok and nr > 1e-8:
        ds *= 0.5
        print("   step %2d  FAILED (|F| = %.3e), halving ds to %.3e" % (stp, nr, ds), flush=True)
        if ds < 1e-5: print("   ds underflow -- stopping", flush=True); break
        continue
    amp = abs(np.vdot(phi, Xn[3*n:4*n])); mu = Xn[-1].real - REC
    print("  %4d  %.3e  %.3e  %.6e  %+.6e  %+.6e  %.7f  %.6f"
          % (stp, ds, nr, amp, mu, mu/max(amp**2, 1e-300), Xn[-2].real, Xn[-3].real), flush=True)
    rows.append((ds, nr, amp, mu, Xn[-2].real, Xn[-3].real))
    tn = Xn - Xp
    nt = np.linalg.norm(tn)
    if nt > 0: t = tn/nt
    Xp = Xn.copy()
    ds = min(ds*1.3, 0.5)

print("\n=== SUMMARY ===", flush=True)
if len(rows) >= 2:
    mus = np.array([r[3] for r in rows]); amps = np.array([r[2] for r in rows])
    good = amps > 0
    if good.sum() >= 2:
        cs = mus[good]/amps[good]**2
        print("   mu/amp^2 over the branch: min %+.4e  max %+.4e  mean %+.4e"
              % (cs.min(), cs.max(), cs.mean()), flush=True)
        p = np.polyfit(np.log(amps[good]), np.log(np.abs(mus[good])), 1)[0]
        print("   fitted exponent in mu ~ amp^p :  p = %.4f   (Hopf normal form says 2)" % p, flush=True)
    print("   Re reached: %.6f   (Re_c = %.6f)" % (REC + mus.max(), REC), flush=True)
print("\n   mu > 0 with p ~ 2 => SUPERCRITICAL HOPF BRANCH TRACKED, GAP 1c MECHANISM CLOSED.", flush=True)
print("   mu < 0            => SUBCRITICAL on this grid; the branch runs the WRONG WAY and cannot", flush=True)
print("                        reach Re in [50,1000] by continuation from Re_c.", flush=True)
