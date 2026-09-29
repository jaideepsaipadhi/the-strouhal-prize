"""WHERE DOES THE 1e-08 FLOOR ACTUALLY LIVE? MEASURE IT, DO NOT GUESS IT AGAIN.

§69 BLAMED THE 3 FD SCALAR COLUMNS AND PROPOSED MAKING THEM ANALYTIC "IN CLOSED FORM FROM
omann.symbol". TWO THINGS ARE WRONG WITH THAT AND BOTH ARE MINE:
  (1) omann.symbol IS NOT CLOSED-FORM DIFFERENTIABLE. q2 applies tanh to np.real(q2) (non-holomorphic);
      chi uses min(frac/abs(z), ucap) and np.clip(...,0,700) (non-smooth switches, abs(z)
      non-holomorphic); s_src differentiates quad() of Bessel kve/ive. What IS exact is everything the
      symbol does not touch -- and that is the bulk, because the symbol touches only the OUTER ROW.
      ladjac.py now does exactly that hybrid: interior om rows exact (dnu/dRe * Lap/R^2, and -i k om_k),
      psi and wall rows identically zero, FD only on the outer row where entries are O(1) not O(1/h^2).
  (2) §68's "verification" of those three columns compared analytic-J's central differences against
      central differences WITH THE SAME FORMULA AND STEP -- A SELF-COMPARISON THAT PROVES NOTHING.
      Their true error was never measured, and their column norms (8.5e-03, 2.3e-01, 3.5) are small
      enough that they are probably NOT the 1e-08 floor at all.

SO THIS RUN MEASURES THE FLOOR INSTEAD OF THEORISING ABOUT IT, using the technique that actually
cracked Gap 1 (consist.py): run the arclength continuation to the stall, then at the stalled point
report
   (a) WHERE F LIVES, block by block -- the single most informative number in this whole arc;
   (b) ||Im(om_0)||/||om_0|| and ||Im(psi_0)||/||psi_0||. THE k=0 FIELDS MUST BE REAL and NOTHING IN
       orbit.resid ENFORCES IT. Im(psi_0), Im(om_0) are genuine unknowns that feed the Reynolds stress;
       if Newton has put anything there, the residual cannot be driven down and this is the floor;
   (c) the SOLVER-FREE consistency test lstsq min ||J dX + F||/||F||: if F is still in range(J) the
       system is consistent and the floor is arithmetic, if not it is structural;
   (d) |F| with the hybrid scalar columns against |F| with the all-FD ones, which settles (1) directly.
"""
import os, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import steadyom, hopfom, orbit, ladjac

K = 1; Nr = 24; Nt = 20; Rn = 8.0; AM = 0.60
orbit.K = K; orbit.Nr = Nr; orbit.Nt = Nt; orbit.Rn = Rn; orbit.AM = AM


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
print("Re_c = %.8f  Om_c = %.8f  N = %d\n" % (REC, Om_c, N), flush=True)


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


X = np.zeros(N, complex)
X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel()
X[-3] = D0; X[-2] = Om_c; X[-1] = REC
t = np.zeros(N, complex); t[2*n:3*n] = ps1; t[3*n:4*n] = om1; t /= np.linalg.norm(t)

print("continuing to the stall (hybrid analytic scalar columns):", flush=True)
Xp = X.copy(); ds = 5e-2; best = None
for stp in range(40):
    Xn = Xp + ds*t
    for it in range(12):
        F = resid_arc(Xn, t, Xp, ds); nr = np.abs(F).max()
        if nr < 1e-13: break
        J = jac_arc(Xn, t)
        dX = spla.spsolve(J, -F)
        if not np.all(np.isfinite(dX)): break
        lam = 1.0
        for _ in range(14):
            if np.abs(resid_arc(Xn + lam*dX, t, Xp, ds)).max() < nr: break
            lam *= 0.5
        else: break
        Xn = Xn + lam*dX
    F = resid_arc(Xn, t, Xp, ds); nr = np.abs(F).max()
    if nr > 1e-8:
        ds *= 0.5
        if ds < 1e-5: break
        continue
    amp = abs(np.vdot(phi, Xn[3*n:4*n]))
    print("   step %2d  ds %.2e  |F| %.3e  amp %.6e  mu %+.4e" % (stp, ds, nr, amp, Xn[-1].real-REC), flush=True)
    best = (Xn.copy(), t.copy(), Xp.copy(), ds)
    tn = Xn - Xp; t = tn/np.linalg.norm(tn); Xp = Xn.copy(); ds = min(ds*1.3, 0.5)

Xn, t, Xp, ds = best
F = resid_arc(Xn, t, Xp, ds)
nF = np.linalg.norm(F)
print("\n=== AT THE STALL:  |F|_inf = %.4e   |F|_2 = %.4e ===" % (np.abs(F).max(), nF), flush=True)

BL = [("psi_0", slice(0, n)), ("om_0", slice(n, 2*n)), ("psi_1", slice(2*n, 3*n)), ("om_1", slice(3*n, 4*n))]
print("(a) WHERE F LIVES: " + " | ".join("%s %.4f" % (b, np.linalg.norm(F[s])/nF) for b, s in BL)
      + " | rd %.4f | phase %.4f | arc %.4f"
      % (abs(F[-3])/nF, abs(F[-2])/nF, abs(F[-1])/nF), flush=True)

p0 = Xn[0:n]; o0 = Xn[n:2*n]
print("\n(b) k=0 REALITY (nothing in orbit.resid enforces it):", flush=True)
print("    ||Im psi_0||/||psi_0|| = %.4e     ||Im om_0||/||om_0|| = %.4e"
      % (np.linalg.norm(p0.imag)/np.linalg.norm(p0), np.linalg.norm(o0.imag)/np.linalg.norm(o0)), flush=True)

J = jac_arc(Xn, t).toarray()
dX, *_ = np.linalg.lstsq(J, -F, rcond=None)
print("\n(c) CONSISTENCY: lstsq min ||J dX + F||/||F|| = %.4e   |dX| = %.4e"
      % (np.linalg.norm(J@dX + F)/nF, np.linalg.norm(dX)), flush=True)
S = np.linalg.svd(J, compute_uv=False)
print("    cond(J) = %.4e   sigma_min = %.4e" % (S[0]/S[-1], S[-1]), flush=True)
print("    => noise projected onto Re ~ ||J^-1||*|F| = %.4e   against |mu| = %.4e"
      % (nF/S[-1], abs(Xn[-1].real-REC)), flush=True)

print("\n(d) HYBRID vs ALL-FD scalar columns -- does §69's proposed fix matter at all?", flush=True)
Ja = J.copy()
a.lam_e = 0.0; a.symbol(); a.border()
tt = 1e-6
Jf = ladjac.analytic_J(a, Xn, 0.0, phi, K).tolil()
for c in (N-3, N-2, N-1):
    e = np.zeros(N, complex); e[c] = 1.0
    col = (orbit.resid(a, Xn + tt*e, 0.0, phi) - orbit.resid(a, Xn - tt*e, 0.0, phi))/(2*tt)
    Jf[:, c] = 0.0
    for i2 in np.nonzero(np.abs(col) > 1e-16)[0]: Jf[i2, c] = col[i2]
Jf = Jf.toarray()
d = np.linalg.norm(Ja[:, -3:] - Jf[:, -3:])/max(np.linalg.norm(Ja[:, -3:]), 1e-300)
print("    ||hybrid - allFD|| / ||hybrid||  over the 3 scalar columns = %.4e" % d, flush=True)
print("    (tiny => the scalar columns were NEVER the floor and §69's next step was aimed at a", flush=True)
print("     non-problem; large => it mattered)", flush=True)
