"""GAP 1c: REPLACE THE DENSE TSVD WITH SPARSE MINIMUM-NORM LEAST SQUARES. NO p, NO SVD.

WHERE THIS STANDS AFTER border2.py AND leftnull.py:
  * tau (the RIGHT border vector) is ANALYTIC and CONFIRMED: psi_0 0.1060 | om_0 0.2871 | D 0.0259 |
    Re 0.9517, every component matching nullvec.py to four decimals, from TWO STEADY SOLVES.
  * p (the LEFT border vector) is NOT cheaply available. Both the Hopf-pencil adjoint and the left null
    vector of a.assemble's L_1 give psi_1 0.3293 | om_1 0.9442 against the measured 0.7687 | 0.6385.
    THE CAUSE, and it was my error twice: orbit.resid and a.assemble use DIFFERENT ROW SCALINGS (the
    psi row carries R^2, the om row carries 1/R^2, and a.assemble also carries the drag row -- 961 rows
    against the ladder's 960). Right null vectors are invariant under row scaling; LEFT ones are not.
    That asymmetry is exactly what was observed: tau matched, p did not.

SO DROP p. Keller's bordering needs a border column b with p^H b != 0, and tau^H p = 0 because tau lives
in the k=0 block and the scalars while p lives in the k=1 rows -- so bordering with tau on both sides
PROVABLY fails. But consist.py already established the fact that makes p unnecessary:

    *** F LIES IN range(J) TO 2.7e-12. THE MINIMUM-NORM LEAST-SQUARES SOLUTION OF J dX = -F THEREFORE
        HAS ESSENTIALLY ZERO RESIDUAL AND IS EXACTLY THE TSVD STEP. ***

and the minimum-norm LS solution needs only matvecs with J and J^H -- LSMR. No SVD, no p, no dense
matrix, no O(N^3).

THIS RUN BUILDS J ONCE (the only dense object, and only so the comparison is exact) AND COMPARES:
    (1) TSVD step, cut 1e-6                       -- the §66 fix, the reference
    (2) LSMR min-norm step                        -- the proposed replacement
    (3) tau-DEFLATED step: LSMR then remove the tau component (tau is the near-kernel, so the
        min-norm solution should already be nearly tau-free; this measures how much)
and reports the step-to-step overlaps plus the resulting |F| after each. Predictions, stated in advance:
    |<TSVD, LSMR>| ~ 1 to several digits, and |F| after the LSMR step ~ 4.4e-11, matching orbfix.py's
    one-step drop from 2.9472e-07. If so, the production solver is sparse end to end.
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import steadyom, hopfom, orbit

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
eps = 1e-2

X = np.zeros(N, complex)
X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel()
X[-3] = D0; X[-2] = Om_c; X[-1] = REC
X[2*n:3*n] = eps*ps1; X[3*n:4*n] = eps*om1

F = orbit.resid(a, X, eps, phi)
nr0 = np.abs(F).max()
print("seed |F| = %.4e   N = %d   eps = %.1e" % (nr0, N, eps), flush=True)
J = np.empty((N, N), complex); t = 1e-5
for j in range(N):
    e = np.zeros(N, complex); e[j] = 1.0
    J[:, j] = (orbit.resid(a, X + t*e, eps, phi) - F)/t
print("J formed (dense, ONLY for this comparison)", flush=True)

# (1) TSVD -- the reference
U, S, Vh = np.linalg.svd(J)
k = int((S > 1e-6*S[0]).sum())
d1 = -(Vh[:k].conj().T @ ((U[:, :k].conj().T @ F)/S[:k]))
print("\n(1) TSVD   rank %d/%d   |dX| = %.4e" % (k, N, np.linalg.norm(d1)), flush=True)

# (2) LSMR min-norm, matvec only
Jop = spla.LinearOperator((N, N), matvec=lambda v: J@v, rmatvec=lambda v: J.conj().T@v, dtype=complex)
out = spla.lsmr(Jop, -F, atol=1e-14, btol=1e-14, maxiter=4000)
d2 = out[0]
print("(2) LSMR   istop %d  itn %d   |dX| = %.4e   ||J dX + F||/||F|| = %.4e"
      % (out[1], out[2], np.linalg.norm(d2), np.linalg.norm(J@d2 + F)/np.linalg.norm(F)), flush=True)

# (3) tau-deflated
try:
    tau = np.load('tau.npy')
    d3 = d2 - tau*(np.vdot(tau, d2)/np.vdot(tau, tau))
    print("(3) LSMR then tau-deflate   |dX| = %.4e   tau content of LSMR step = %.4e"
          % (np.linalg.norm(d3), abs(np.vdot(tau, d2))/np.linalg.norm(d2)), flush=True)
except Exception as e:
    d3 = None; print("(3) skipped (%s)" % e, flush=True)

def ov(x, y): return abs(np.vdot(x, y))/(np.linalg.norm(x)*np.linalg.norm(y))
print("\noverlaps:  |<TSVD,LSMR>| = %.6f" % ov(d1, d2), flush=True)
if d3 is not None: print("           |<TSVD,deflated>| = %.6f" % ov(d1, d3), flush=True)

print("\nresulting |F| after one step (line search off, full step):", flush=True)
for nm, d in (("TSVD", d1), ("LSMR", d2), ("deflated", d3)):
    if d is None: continue
    print("   %-9s |F| = %.4e   (seed %.4e, orbfix TSVD reached 4.4417e-11)"
          % (nm, np.abs(orbit.resid(a, X + d, eps, phi)).max(), nr0), flush=True)

print("\nLSMR matching TSVD => the production solver is SPARSE END TO END:", flush=True)
print("  analytic block Jacobian (a.assemble per harmonic pair) + 3 FD scalar columns,", flush=True)
print("  LSMR min-norm step, tau available analytically for the continuation predictor.", flush=True)
