"""WHY IS THE NEWTON STEP REJECTED? MEASURE THE STEP, THE QUADRATIC REMAINDER, AND WHETHER ANY
REGULARISED STEP BREAKS THE FLOOR. NO SIXTH MECHANISM IS NAMED BEFORE THIS RUNS.

THE STANDING CONTRADICTION (§73): J is verified correct ON THE BRANCH (per-block 1e-11..1e-14), the
solve reaches lin.res 1e-14 by refinement, F lies in range(J) to 2.42e-12 so a residual-killing step
EXISTS -- and Newton still floors at 1e-08 because the line search rejects that step.

TWO READINGS, AND THEY NEED OPPOSITE FIXES:
  (A) THE STEP IS LONG. ||dX|| is large, the linear model is only valid over a shorter distance, and
      the quadratic remainder Q = F(X+dX) - F(X) - J dX exceeds |F|. Cure: trust region / shorter step.
      *** BUT THE LINE SEARCH ALREADY HALVES DOWN TO lambda = 6e-5 AND FAILS, SO (A) ALONE CANNOT BE
      THE WHOLE STORY -- shortening along the SAME direction should then work. ***
  (B) THE DIRECTION IS WRONG. dX is dominated by the near-null direction, amplified by 1/sigma_min
      ~ 1e9, so it is a huge excursion along a direction that barely changes F. Shortening it gives a
      tiny step in a useless direction: |F| essentially unchanged for every lambda -- which is EXACTLY
      the observed "tiny steps, no reduction". Cure: REGULARISE THE DIRECTION (TSVD / Levenberg-
      Marquardt), not the length.
F IS EXACTLY QUADRATIC IN THE FIELDS, so Q is computable EXACTLY from one residual evaluation:
        Q(dX,dX) = F(X+dX) - F(X) - J dX.
No truncation, no step-size choice. That is what makes this decisive rather than suggestive.

WHAT IS MEASURED AT THE STALL:
  1. ||dX|| and the near-null content of dX (overlap with the smallest right singular vector).
  2. ||Q|| against |F| -- if ||Q|| << |F| the step is NOT too long and (A) is dead.
  3. The full lambda-sweep of a LEVENBERG-MARQUARDT step from ONE dense SVD:
        dX(lambda) = -V diag(s/(s^2+lambda)) U^H F
     reporting the ACTUAL |F(X+dX(lambda))| for each lambda. lambda -> 0 is the min-norm/Newton step,
     lambda -> inf is steepest descent. *** IF NO lambda BEATS 1e-08, THE FLOOR IS NOT A STEP-CHOICE
     PROBLEM AT ALL AND EVERY TRUST-REGION-FLAVOURED FIX IS DEAD TOO -- that is a genuinely
     informative negative and should be reported as one. ***
  4. For contrast, the pure line search along the Newton direction at the same lambdas.
"""
import os, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import steadyom, hopfom, orbit, ladjac

K = 2; Nr = 24; Nt = 20; Rn = 8.0; AM = 0.60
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
print("K=%d N=%d Re_c=%.8f\n" % (K, N, REC), flush=True)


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
    return dX


X = np.zeros(N, complex)
X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel()
X[-3] = D0; X[-2] = Om_c; X[-1] = REC
t = np.zeros(N, complex); t[2*n:3*n] = ps1; t[3*n:4*n] = om1; t /= np.linalg.norm(t)

print("continuing to the stall ...", flush=True)
Xp = X.copy(); ds = 5e-2; best = None
for stp in range(40):
    Xn = realify(Xp + ds*t)
    for it in range(15):
        F = resid_arc(Xn, t, Xp, ds); nr = np.abs(F).max()
        if nr < 1e-13: break
        dX = solve_ref(jac_arc(Xn, t), -F)
        if not np.all(np.isfinite(dX)): break
        lam = 1.0
        for _ in range(16):
            if np.abs(resid_arc(realify(Xn + lam*dX), t, Xp, ds)).max() < nr: break
            lam *= 0.5
        else: break
        Xn = realify(Xn + lam*dX)
    nr = np.abs(resid_arc(Xn, t, Xp, ds)).max()
    if nr > 1e-8:
        ds *= 0.5
        if ds < 1e-6: break
        continue
    amp = abs(np.vdot(phi, Xn[3*n:4*n]))
    best = (Xn.copy(), t.copy(), Xp.copy(), ds, amp, nr)
    tn = Xn - Xp; t = tn/np.linalg.norm(tn); Xp = Xn.copy(); ds = min(ds*1.3, 0.5)

Xn, t, Xp, ds, amp, nr = best
F = resid_arc(Xn, t, Xp, ds); nF2 = np.linalg.norm(F)
print("   stalled at amp = %.6e, |F|_inf = %.4e, |F|_2 = %.4e\n" % (amp, nr, nF2), flush=True)

J = jac_arc(Xn, t)
dXn = solve_ref(J, -F)
print("1. THE NEWTON STEP", flush=True)
print("   ||dX||_2 = %.4e   ||X||_2 = %.4e   ratio = %.4e"
      % (np.linalg.norm(dXn), np.linalg.norm(Xn), np.linalg.norm(dXn)/np.linalg.norm(Xn)), flush=True)
print("   linear residual ||J dX + F||/||F|| = %.4e" % (np.linalg.norm(J@dXn + F)/nF2), flush=True)

print("\n2. THE QUADRATIC REMAINDER, EXACT (F is quadratic in the fields)", flush=True)
Fp = resid_arc(realify(Xn + dXn), t, Xp, ds)
Q = Fp - F - (J @ dXn)
print("   ||Q(dX,dX)||_2 = %.4e   against |F|_2 = %.4e   ratio ||Q||/||F|| = %.4e"
      % (np.linalg.norm(Q), nF2, np.linalg.norm(Q)/nF2), flush=True)
print("   |F(X+dX)|_inf = %.4e   (vs |F(X)|_inf = %.4e)" % (np.abs(Fp).max(), nr), flush=True)
print("   ratio >> 1 => the step IS too long (reading A). ratio << 1 => (A) IS DEAD.", flush=True)

print("\n3. DENSE SVD: near-null content of dX, and the full LM lambda sweep", flush=True)
Jd = J.toarray()
U, S, Vh = np.linalg.svd(Jd)
print("   sigma_max = %.4e  sigma_min = %.4e  cond = %.4e" % (S[0], S[-1], S[0]/S[-1]), flush=True)
v_null = Vh[-1].conj()
print("   |<dX, smallest right singular vector>| / ||dX|| = %.6f"
      % (abs(np.vdot(v_null, dXn))/np.linalg.norm(dXn)), flush=True)
UhF = U.conj().T @ F
print("\n   lambda        ||dX(l)||    |F(X+dX)|_inf     vs floor 1e-08", flush=True)
bestlm = (np.inf, None)
for lam in (0.0, 1e-16, 1e-14, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1.0, 1e2):
    filt = S/(S**2 + lam) if lam > 0 else np.where(S > 0, 1.0/np.maximum(S, 1e-300), 0.0)
    d = -(Vh.conj().T @ (filt*UhF))
    fn = np.abs(resid_arc(realify(Xn + d), t, Xp, ds)).max()
    if fn < bestlm[0]: bestlm = (fn, lam)
    print("   %.1e   %.4e   %.4e      %s" % (lam, np.linalg.norm(d), fn,
          "BEATS" if fn < nr else "no"), flush=True)
print("   *** best LM |F| = %.4e at lambda = %s (floor was %.4e) ***" % (bestlm[0], bestlm[1], nr), flush=True)

print("\n4. FOR CONTRAST: pure line search along the Newton direction", flush=True)
for lam in (1.0, 0.5, 0.25, 0.1, 1e-2, 1e-3, 1e-4):
    fn = np.abs(resid_arc(realify(Xn + lam*dXn), t, Xp, ds)).max()
    print("   lambda = %.0e   |F| = %.4e   %s" % (lam, fn, "BEATS" if fn < nr else "no"), flush=True)

print("\n   NO lambda BEATS THE FLOOR IN BOTH 3 AND 4 => the floor is NOT a step-choice problem,", flush=True)
print("   every trust-region-flavoured fix is dead, and X IS ESSENTIALLY A CONVERGED SOLUTION", flush=True)
print("   of the arclength system to within 1e-08 -- i.e. the FLOOR IS THE RESIDUAL OF A GENUINE", flush=True)
print("   SOLUTION, not a failure to find one. That would make the amplitude ceiling a property of", flush=True)
print("   the BRANCH, not of the solver.", flush=True)
