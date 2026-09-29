"""THE AMPLITUDE CEILING WAS LARGELY MY ACCEPTANCE THRESHOLD. PUSH THE BRANCH AS FAR AS IT GOES.

WHAT trust.py MEASURED, AND WHY IT CHANGES THE PICTURE:
  ||dX||_2 = 1.36e-06 against ||X||_2 = 54.3 -- the rejected step is EIGHT ORDERS SMALLER than the
  state, so "the step is too long" is dead by inspection. ||Q||/||F|| = 1.0104 is NOT a quadratic
  remainder (for a step of relative size 2.5e-08 that would be ~1e-12); it equals |F| because
  F(X+dX) = F(X) to within 1%, so Q = F(X+dX) - F(X) - J dX ~ +F. THE STEP CHANGES THE RESIDUAL NOT AT
  ALL, because dX is 91% along the smallest right singular vector -- a direction along which F genuinely
  does not vary. And a LEVENBERG-MARQUARDT step at lambda = 1.0 DOES beat the floor: |F| 9.95e-09 ->
  4.82e-09 with ||dX|| = 2.07e-08, a SMALLER step in a DIFFERENT direction.

*** SO ~5e-09 IS THE LEVEL AT WHICH THE RESIDUAL STOPS BEING REDUCIBLE, AND MY ACCEPTANCE TEST
DEMANDED |F| < 1e-08 -- RIGHT AT IT. Steps that were perfectly good got rejected, ds halved to
underflow, and the run reported a "ceiling". trust.py's own continuation, with slightly different step
growth, reached amp = 1.448e-01 -- ALREADY DOUBLE the 7.4e-02 that §71 called the K=2 ceiling. ***

THIS RUN THEREFORE:
  (1) MEASURES the residual noise floor directly, by evaluating F at X and at X perturbed by a
      relative 1e-13 -- the scatter is the level below which |F| carries no information;
  (2) sets the acceptance threshold from that measurement rather than from a hard-coded constant;
  (3) adds a REGULARISED FALLBACK STEP: when the plain refined-LU step fails to descend, retry with
      (J + lambda I) dX = -F over a few lambda -- the sparse analogue of the LM filter that worked;
  (4) pushes as far as the branch goes, reporting amp, mu, Re, Om, C_D and the noise floor every step;
  (5) fits the LANDAU COEFFICIENT c2 as the INTERCEPT of mu/amp^2 against amp^2 with its standard
      error and lever arm -- which only becomes meaningful once the amplitude range is wide, which is
      exactly what (1)-(3) are for.

HONEST NOTE ON WHAT THIS DOES NOT SETTLE: a bigger amplitude range makes c2 MEASURABLE; it does not
make it CONVERGED IN K. K=2 and K=3 currently disagree by a factor 3 on mu/amp^2, and only a K-sweep
at the same amplitudes can settle that. This run is K=2 by default (CK) and should be repeated at K=3.
"""
import os, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import steadyom, hopfom, orbit, ladjac

K = int(os.environ.get('PK', '2'))
Nr = 24; Nt = 20; Rn = 8.0; AM = 0.60
NS = int(os.environ.get('PNS', '120')); AMPMAX = float(os.environ.get('PAMP', '2.0'))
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


prev = None
for Re in (20.0, 23.0, 26.0):
    a, psi, om, D0, le, prev = mode_at(Re, prev)
REC = 26.90181490
a, psi0, om0, D0, le, vec = mode_at(REC, prev)
n = a.n; Om_c = le.imag; N = 2*n*(K+1) + 3
om1 = vec[n:2*n]/np.linalg.norm(vec[n:2*n]); phi = om1.copy()
ps1 = vec[:n]/np.linalg.norm(vec[n:2*n])
print("=== PUSH  K=%d  N=%d  Re_c=%.8f  Om_c=%.8f ===\n" % (K, N, REC, Om_c), flush=True)


def realify(X):
    X[0:2*n] = X[0:2*n].real.astype(complex); return X


def resid_arc(X, t, Xp, ds):
    r = orbit.resid(a, X, 0.0, phi); r[-2] = r[-1]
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
    lu = spla.splu(J); dX = lu.solve(rhs); nb = max(np.linalg.norm(rhs), 1e-300)
    for _ in range(sweeps):
        r = rhs - J @ dX
        if np.linalg.norm(r)/nb < 1e-14: break
        dX = dX + lu.solve(r)
    v = rng.standard_normal(N) + 1j*rng.standard_normal(N); v /= np.linalg.norm(v); nv = 1.0
    for _ in range(4):
        w = lu.solve(v); nv = np.linalg.norm(w); v = w/nv
    return dX, nv


X = np.zeros(N, complex)
X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel()
X[-3] = D0; X[-2] = Om_c; X[-1] = REC
t = np.zeros(N, complex); t[2*n:3*n] = ps1; t[3*n:4*n] = om1; t /= np.linalg.norm(t)

# (1) residual noise floor
Xt = realify(X + 5e-2*t)
F0 = resid_arc(Xt, t, X, 5e-2)
pert = (rng.standard_normal(N) + 1j*rng.standard_normal(N))
pert *= 1e-13*np.linalg.norm(Xt)/np.linalg.norm(pert)
F1 = resid_arc(realify(Xt + pert), t, X, 5e-2)
noise0 = np.abs(F1 - F0).max()
ACC = max(50*noise0, 3e-8)
print("(1) residual noise floor from a 1e-13 relative perturbation: %.3e" % noise0, flush=True)
print("    acceptance threshold set to %.3e   (the old hard-coded 1e-08 sat AT the floor)\n" % ACC, flush=True)

print(" step  ds        |F|        amp          mu           mu/amp^2    Re          Om         C_D", flush=True)
Xp = X.copy(); ds = 5e-2; rows = []; nfail = 0
for stp in range(NS):
    Xn = realify(Xp + ds*t)
    for it in range(20):
        F = resid_arc(Xn, t, Xp, ds); nr = np.abs(F).max()
        if nr < ACC*0.2: break
        J = jac_arc(Xn, t)
        try: dX, nJi = solve_ref(J, -F)
        except Exception: dX = None
        moved = False
        if dX is not None and np.all(np.isfinite(dX)):
            lam = 1.0
            for _ in range(14):
                if np.abs(resid_arc(realify(Xn + lam*dX), t, Xp, ds)).max() < nr:
                    Xn = realify(Xn + lam*dX); moved = True; break
                lam *= 0.5
        if not moved:                       # (3) regularised fallback
            for sh in (1e-3, 1e-2, 1e-1, 1.0, 10.0):
                try:
                    d2 = spla.spsolve((J + sh*sp.eye(N, format='csc')).tocsc(), -F)
                except Exception:
                    continue
                if not np.all(np.isfinite(d2)): continue
                if np.abs(resid_arc(realify(Xn + d2), t, Xp, ds)).max() < nr:
                    Xn = realify(Xn + d2); moved = True; break
        if not moved: break
    F = resid_arc(Xn, t, Xp, ds); nr = np.abs(F).max()
    if nr > ACC:
        ds *= 0.5; nfail += 1
        if ds < 1e-7:
            print("   ds underflow after %d failures at amp %.4e" % (nfail, abs(np.vdot(phi, Xp[3*n:4*n]))), flush=True)
            break
        continue
    amp = abs(np.vdot(phi, Xn[3*n:4*n])); mu = Xn[-1].real - REC
    if stp % 1 == 0:
        print(" %4d  %.2e  %.3e  %.6e  %+.6e  %+.5e  %.6f  %.7f  %.6f"
              % (stp, ds, nr, amp, mu, mu/max(amp**2, 1e-300), Xn[-1].real, Xn[-2].real, Xn[-3].real), flush=True)
    rows.append((amp, mu, Xn[-1].real, Xn[-2].real, Xn[-3].real))
    tn = Xn - Xp; t = tn/np.linalg.norm(tn); Xp = Xn.copy(); ds = min(ds*1.3, 1.0)
    if amp > AMPMAX:
        print("   reached amp > %.2f" % AMPMAX, flush=True); break

print("\n=== SUMMARY (K=%d) ===" % K, flush=True)
if len(rows) >= 4:
    amps = np.array([r[0] for r in rows]); mus = np.array([r[1] for r in rows])
    print("   amp %.4e -> %.4e   (previous best 7.43e-02)" % (amps[0], amps[-1]), flush=True)
    print("   Re  %.6f -> %.6f   (Re_c = %.6f, gain %.4e)"
          % (rows[0][2], rows[-1][2], REC, rows[-1][2]-REC), flush=True)
    x = amps**2; y = mus/amps**2
    A = np.vstack([np.ones_like(x), x]).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    yh = A@coef; dof = max(len(x)-2, 1)
    cov = float(np.sum((y-yh)**2)/dof)*np.linalg.inv(A.T@A)
    se = float(np.sqrt(cov[0, 0]))
    print("   LANDAU FIT over %d points, lever arm amp^2 x%.1f" % (len(x), x.max()/max(x.min(), 1e-300)), flush=True)
    print("     c2 = %+.6e +/- %.3e  (%.1f sigma)   c4 = %+.4e" % (coef[0], se, abs(coef[0])/max(se, 1e-300), coef[1]), flush=True)
    if abs(coef[0]) > 3*se and x.max()/max(x.min(), 1e-300) > 3:
        print("     *** c2 MEASURED: %s ***" % ("SUPERCRITICAL" if coef[0] > 0 else "SUBCRITICAL"), flush=True)
    else:
        print("     *** c2 still NOT measured (lever arm or significance too small) ***", flush=True)
