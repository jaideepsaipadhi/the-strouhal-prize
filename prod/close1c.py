"""GAP 1c CLOSE-OUT: K = 1, 2, 3 ARCLENGTH CONTINUATION WITH AN ACCURATE SOLVE, PUSHING amp TO ~0.1
AND READING mu AGAINST ITS OWN NOISE FLOOR AT EVERY STEP.

WHAT §70 ESTABLISHED, ALL MEASURED:
  * At the stall the system is STILL CONSISTENT: lstsq min ||J dX + F||/||F|| = 2.5541e-11 while the
    bare sparse LU floors at |F| ~ 1e-08. THE FLOOR IS THE SOLVE, NOT THE MATHEMATICS.
  * mu = c amp^2 with c = 2.71e-02 ; sigma_min = s amp with s = 4.14e-05. Hence mu is resolvable iff
        |F|_2 < |mu| sigma_min = c s amp^3 = 1.12e-06 * amp^3
    amp 1.6e-02 -> need 4.6e-12 (had 7.7e-08, hopeless);  amp 0.1 -> need 1.1e-09;  amp 0.3 -> 3.0e-08.
    *** THE amp^3 SCALING IS THE WHOLE GAME: RAISE THE AMPLITUDE, DO NOT POLISH THE RESIDUAL. ***
  * §70 then concluded the K=1 branch FOLDS at amp ~ 1.567e-02 (amp frozen while ds -> 0).

*** THAT LAST CONCLUSION IS ITSELF SUSPECT AND THIS RUN TESTS IT. *** Pseudo-arclength is built to pass
THROUGH folds -- at a genuine fold the tangent rotates, amp stalls and Re moves. In §69/§70 amp froze
AND Re froze, which is a NEWTON FAILURE, not a fold. Since the same run showed the system consistent
and the LU floor arithmetic, the "fold" may be the solver floor wearing a fold's clothes -- which would
make it the FOURTH wrong explanation of this floor. So the experiment is deliberately separating them:
RUN K = 1, 2, 3 WITH THE SAME IMPROVED SOLVE.
    K=1 now marches past 1.567e-02  => the fold was a solver artefact and §70's reading was wrong.
    K=1 still stalls, K>=2 marches  => the fold is real and harmonic truncation was the cause.

THREE CHANGES FROM §70's RUN, each justified:
 (1) ITERATIVE REFINEMENT on the sparse LU (solve, recompute the residual, correct). At cond ~1e9 the
     LU is still an excellent preconditioner; refinement recovers most of what the conditioning eats,
     and it costs one extra triangular solve per sweep instead of an O(N^3) dense lstsq.
 (2) k=0 REALITY ENFORCED. psi_0 and om_0 MUST be real and nothing in orbit.resid imposes it; §70
     measured the drift at ||Im om_0||/||om_0|| = 2.84e-09. Their imaginary parts satisfy the
     homogeneous linearised steady equation, which is nonsingular, so Im = 0 is the unique solution and
     projecting it out after each update is exact, not a fudge. It also removes 2n spurious real
     unknowns.
 (3) THE NOISE FLOOR IS REPORTED NEXT TO mu AT EVERY STEP, via ||J^-1|| estimated by inverse power
     iteration on the existing LU (cheap -- no SVD). §69 nearly retired this whole approach by reading
     a sign off a number five orders under its own noise. *** mu IS ONLY REPORTED AS MEANINGFUL WHERE
     |mu| > 10 * noise, and the column RESOLVED says so explicitly. ***
"""
import os, sys, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import steadyom, hopfom, orbit, ladjac

K = int(os.environ.get('CK', '1'))
Nr = int(os.environ.get('CNR', '24')); Nt = int(os.environ.get('CNT', '20'))
Rn = float(os.environ.get('CRN', '8.0')); AM = float(os.environ.get('CAM', '0.60'))
NSTEP = int(os.environ.get('CNS', '60')); DS0 = float(os.environ.get('CDS', '5e-2'))
AMPMAX = float(os.environ.get('CAMP', '0.30'))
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


print("=== GAP 1c CLOSE-OUT: K=%d  Nr=%d Nt=%d R_n=%.0f ===" % (K, Nr, Nt, Rn), flush=True)
prev = None; tab = []
for Re in np.arange(20.0, 56.1, 3.0):
    a, psi, om, D0, le, prev = mode_at(Re, prev)
    tab.append((Re, le.real, le.imag))
s = np.array([t[1] for t in tab])
i = int(np.argmax(s > 0))
x0, y0 = tab[i-1][0], s[i-1]; x1, y1 = tab[i][0], s[i]
for it in range(10):
    xm = x1 - y1*(x1-x0)/(y1-y0)
    a, psi0, om0, D0, le, prev = mode_at(xm, prev); ym = le.real
    x0, y0, x1, y1 = x1, y1, xm, ym
    if abs(ym) < 1e-11: break
REC, Om_c = x1, le.imag
a, psi0, om0, D0, le, vec = mode_at(REC, prev)
n = a.n; N = 2*n*(K+1) + 3
om1 = vec[n:2*n]/np.linalg.norm(vec[n:2*n]); phi = om1.copy()
ps1 = vec[:n]/np.linalg.norm(vec[n:2*n])
print("Re_c = %.8f  |sigma| = %.2e  Om_c = %.8f  N = %d\n" % (REC, abs(y1), Om_c, N), flush=True)


def realify(X):
    """psi_0, om_0 are REAL by construction; Im = 0 is the unique solution of the homogeneous
    linearised steady equation, so projecting is exact."""
    X[0:2*n] = X[0:2*n].real.astype(complex)
    return X


def resid_arc(X, t, Xp, ds):
    r = orbit.resid(a, X, 0.0, phi)
    r[-2] = r[-1]
    r[-1] = np.real(np.vdot(t, X - Xp)) - ds
    return r


def jac_arc(X, t):
    J = ladjac.analytic_J(a, X, 0.0, phi, K).tolil()
    J[N-2, :] = 0.0; J[N-1, :] = 0.0
    base = 2*n + n
    for i2 in range(n):
        c = np.conj(phi[i2])
        if c.imag != 0: J[N-2, base+i2] = c.imag
    tr = np.real(t)
    for i2 in np.nonzero(np.abs(tr) > 1e-300)[0]: J[N-1, i2] = tr[i2]
    return J.tocsc()


def solve_ref(J, rhs, sweeps=4):
    """sparse LU + iterative refinement; returns (dX, achieved relative residual, ||J^-1|| estimate)."""
    lu = spla.splu(J)
    dX = lu.solve(rhs)
    nb = max(np.linalg.norm(rhs), 1e-300)
    for _ in range(sweeps):
        r = rhs - J @ dX
        if np.linalg.norm(r)/nb < 1e-14: break
        dX = dX + lu.solve(r)
    rel = np.linalg.norm(rhs - J @ dX)/nb
    v = rng.standard_normal(N) + 1j*rng.standard_normal(N); v /= np.linalg.norm(v)
    nv = 1.0
    for _ in range(4):
        w = lu.solve(v); nv = np.linalg.norm(w); v = w/nv
    return dX, rel, nv


X = np.zeros(N, complex)
X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel()
X[-3] = D0; X[-2] = Om_c; X[-1] = REC
t = np.zeros(N, complex); t[2*n:3*n] = ps1; t[3*n:4*n] = om1; t /= np.linalg.norm(t)

print(" step   ds        |F|        lin.res     amp         mu           mu/amp^2     noise       RESOLVED", flush=True)
Xp = X.copy(); ds = DS0; rows = []; nfail = 0
for stp in range(NSTEP):
    Xn = realify(Xp + ds*t)
    lin = np.nan; nJi = np.nan
    for it in range(15):
        F = resid_arc(Xn, t, Xp, ds); nr = np.abs(F).max()
        if nr < 1e-13: break
        J = jac_arc(Xn, t)
        try:
            dX, lin, nJi = solve_ref(J, -F)
        except Exception as e:
            print("   solve failed: %s" % e, flush=True); dX = None; break
        if dX is None or not np.all(np.isfinite(dX)): break
        lam = 1.0
        for _ in range(16):
            if np.abs(resid_arc(realify(Xn + lam*dX), t, Xp, ds)).max() < nr: break
            lam *= 0.5
        else:
            break
        Xn = realify(Xn + lam*dX)
    F = resid_arc(Xn, t, Xp, ds); nr = np.abs(F).max()
    if nr > 1e-8:
        ds *= 0.5; nfail += 1
        if ds < 1e-6:
            print("   ds underflow after %d failures -- STOPPING at amp %.6e"
                  % (nfail, abs(np.vdot(phi, Xp[3*n:4*n]))), flush=True)
            break
        continue
    amp = abs(np.vdot(phi, Xn[3*n:4*n])); mu = Xn[-1].real - REC
    noise = nJi*np.linalg.norm(F)
    res = "YES" if abs(mu) > 10*noise else "no"
    print(" %4d  %.2e  %.3e  %.2e  %.6e  %+.6e  %+.6e  %.3e  %s"
          % (stp, ds, nr, lin, amp, mu, mu/max(amp**2, 1e-300), noise, res), flush=True)
    rows.append((amp, mu, noise, Xn[-2].real, Xn[-3].real, nr))
    tn = Xn - Xp; t = tn/np.linalg.norm(tn); Xp = Xn.copy()
    ds = min(ds*1.3, 0.5)
    if amp > AMPMAX:
        print("   reached amp > %.2f -- stopping" % AMPMAX, flush=True); break

print("\n=== SUMMARY (K = %d) ===" % K, flush=True)
if rows:
    amps = np.array([r[0] for r in rows]); mus = np.array([r[1] for r in rows])
    nos = np.array([r[2] for r in rows])
    ok = np.abs(mus) > 10*nos
    print("   max amplitude reached: %.6e" % amps.max(), flush=True)
    print("   steps with mu RESOLVED (|mu| > 10*noise): %d of %d" % (ok.sum(), len(rows)), flush=True)
    if ok.sum() >= 2:
        c = mus[ok]/amps[ok]**2
        p = np.polyfit(np.log(amps[ok]), np.log(np.abs(mus[ok])), 1)[0]
        print("   *** ON RESOLVED STEPS ONLY: mu/amp^2 in [%+.4e, %+.4e], mean %+.4e ; exponent p = %.4f"
              % (c.min(), c.max(), c.mean(), p), flush=True)
        print("   *** SIGN OF THE BIFURCATION: %s ***"
              % ("SUPERCRITICAL (mu > 0), branch goes UP in Re" if c.mean() > 0 else
                 "SUBCRITICAL (mu < 0), branch goes DOWN in Re"), flush=True)
        print("   Re reached: %.6f  (Re_c = %.6f)" % (REC + mus[ok].max(), REC), flush=True)
    else:
        print("   *** mu NEVER RESOLVED -- do not read its sign. Max |mu|/noise = %.3e ***"
              % np.max(np.abs(mus)/np.maximum(nos, 1e-300)), flush=True)
