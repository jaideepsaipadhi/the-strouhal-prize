"""IS THE ANALYTIC JACOBIAN CORRECT *ON THE BRANCH*? THE VERIFICATION NEVER TESTED THE HIGHER HARMONICS.

THE GAP IN THE EVIDENCE. §68 verified ladjac's analytic J against central differences to 1.5e-10 -- but
ONLY AT THE SEED, which is the steady state plus the linear Hopf mode. At that point
        om_2 = 0,  psi_2 = 0,
so EVERY block term involving U[k+j] or O[k+j] with k+j = 2 is multiplied by zero. The higher-harmonic
couplings in the block formula
        block (k,j>=1):  U_eff = U[k-j] + U[k+j],   W_eff = O[k-j] + O[k+j]
have therefore NEVER BEEN EXERCISED BY A TEST. On the branch, where om_2 is O(amp^2) and nonzero, they
are active. A wrong sign, a missing conjugate or a mis-truncated index there would be invisible at the
seed and would show up exactly as observed: Newton converging beautifully at small amplitude and then
FLOORING at ~5e-09 once the second harmonic becomes significant, with a LINEAR residual of 1e-14
because the linear system is being solved perfectly -- just not the right linear system.

THIS ALSO EXPLAINS WHAT NOTHING ELSE HAS. The floor is ds-independent (not step size), survives
iterative refinement (not the solve), is unchanged by 20x better conditioning (not conditioning),
sits where lstsq says the system is consistent (F IS in range of the J WE BUILD -- but that J may not
be the derivative), and the antiholomorphic ratio is flat in amplitude (not non-holomorphy). A
Jacobian that is exact at the seed and wrong on the branch fits every one of those observations.

THE TEST: run the K=2 arclength continuation to its stall, then at THAT point compare analytic columns
against central-difference columns, SAMPLED PER BLOCK -- psi_0, om_0, psi_1, om_1, psi_2, om_2 and the
three scalars -- and report the worst relative error IN EACH BLOCK separately. At the seed every block
came in at 1e-10.
   all blocks ~1e-10 on the branch  -> the Jacobian is exonerated a second time and the floor is
                                      somewhere I have not looked; report that plainly.
   one block O(1e-3) or worse       -> THAT BLOCK'S FORMULA IS WRONG, and the block name localises the
                                      bug to a handful of lines of ladjac.analytic_J.
Also reported: ||om_2||/||om_1|| at the stall, to confirm the second harmonic is actually populated
(if it is not, this test is as vacuous as the seed one and says so).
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
print("K=%d N=%d Re_c=%.8f Om_c=%.8f\n" % (K, N, REC, Om_c), flush=True)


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
print("   stalled at amp = %.6e, |F| = %.3e\n" % (amp, nr), flush=True)
o1 = Xn[3*n:4*n]; o2 = Xn[5*n:6*n]
print("SECOND HARMONIC POPULATED?  ||om_2||/||om_1|| = %.4e   (if ~0 this test is as vacuous"
      % (np.linalg.norm(o2)/max(np.linalg.norm(o1), 1e-300)), flush=True)
print("                                                as the seed one)\n", flush=True)

J = jac_arc(Xn, t)
F0 = resid_arc(Xn, t, Xp, ds)
BL = [("psi_0", 0, n), ("om_0", n, 2*n), ("psi_1", 2*n, 3*n), ("om_1", 3*n, 4*n),
      ("psi_2", 4*n, 5*n), ("om_2", 5*n, 6*n), ("D", N-3, N-2), ("Om", N-2, N-1), ("Re", N-1, N)]
tt = 1e-6
print("PER-BLOCK VERIFICATION of analytic columns against central differences ON THE BRANCH:", flush=True)
print("   block     ncols   worst rel.err    (at the SEED every block was ~1e-10)", flush=True)
worst_all = 0.0; badblk = None
for nm, lo, hi in BL:
    idx = list(rng.choice(np.arange(lo, hi), size=min(8, hi-lo), replace=False))
    w = 0.0
    for c in idx:
        e = np.zeros(N, complex); e[c] = 1.0
        fd = (resid_arc(Xn + tt*e, t, Xp, ds) - resid_arc(Xn - tt*e, t, Xp, ds))/(2*tt)
        an = np.asarray(J[:, c].todense()).ravel()
        den = max(np.linalg.norm(fd), 1e-30)
        w = max(w, np.linalg.norm(an - fd)/den)
    print("   %-8s  %4d    %.4e" % (nm, len(idx), w), flush=True)
    if w > worst_all: worst_all, badblk = w, nm
print("\n   WORST BLOCK: %s at %.4e" % (badblk, worst_all), flush=True)
if worst_all > 1e-5:
    print("   *** THE JACOBIAN IS WRONG ON THE BRANCH, AND THE BLOCK NAMES THE BUG. ***", flush=True)
else:
    print("   *** JACOBIAN EXONERATED ON THE BRANCH TOO. The floor is elsewhere; say so plainly", flush=True)
    print("       and do not name a fifth mechanism without a measurement. ***", flush=True)

nF = np.linalg.norm(F0)
print("\n   WHERE F LIVES: " + " | ".join("%s %.4f" % (nm, np.linalg.norm(F0[lo:hi])/nF)
                                          for nm, lo, hi in BL), flush=True)
Jd = J.toarray()
dX, *_ = np.linalg.lstsq(Jd, -F0, rcond=None)
print("   lstsq min ||J dX + F||/||F|| = %.4e" % (np.linalg.norm(Jd@dX + F0)/nF), flush=True)
print("   (consistent w.r.t. the J WE BUILD -- which is only meaningful if that J is the derivative)",
      flush=True)
