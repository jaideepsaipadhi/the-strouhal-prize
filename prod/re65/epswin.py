"""GAP 1: THE eps WINDOW. SMALL eps IS THE WORST PLACE TO WORK, NOT THE SAFEST.

TWO EXACT SCALINGS, both measured (border.py), neither assumed:
    sigma_min/sigma_max = 1.83e-7 * eps      (fitted exponent p = 1.0000)   => cond(J) = 5.46e6 / eps
    |F(seed)|           = 2.95   * eps^2     (fitted exponent 2)
The first is the Hopf normal form -- Re - Re_c ~ eps^2 makes d(Re)/d(state) genuinely O(eps), so the
eps-parametrised Jacobian is CORRECTLY singular as eps -> 0. nullvec.py confirmed the right null vector
IS the steady-branch tangent (Re 0.95, om_0 0.29, psi_0 0.11, k=1 block exactly 0.000).

CONSEQUENCE NOBODY IN THIS LEDGER DREW: CONDITIONING IMPROVES LINEARLY WITH eps. The FD Jacobian at
t = 1e-5 carries relative error ~1e-11, so a Newton step retains about 11 - log10(cond) digits:
      eps = 5e-4  -> cond 1.1e10 -> ~1 digit   <- where EVERY attempt has been run
      eps = 1e-2  -> cond 5.5e8  -> ~2 digits
      eps = 1e-1  -> cond 5.5e7  -> ~3 digits
orbnewt3.py at eps = 5e-4 behaved exactly as ~1 digit predicts: step 4.47e-8 (right size, O(eps^2)),
|F| down only 15% (7.37e-10 -> 6.25e-10), line search collapsing to lambda = 0.0625. Newton was never
failing; it was being run where the arithmetic has nothing left.

THIS RUN SWEEPS eps UPWARD and asks, at each, whether Newton ACTUALLY CONVERGES. Success criterion
stated in advance: |F| must fall by at least three orders from its seed value, and Re - Re_c must come
out positive and ~ eps^2 (the Hopf normal form's supercritical branch).

K = 1 HERE ON PURPOSE. K=1 cannot represent the second harmonic that the quadratic interaction of the
k=1 mode generates, so the residual CANNOT go below the K=1 truncation error, which grows like eps^2 as
eps rises. That is a competing effect and this run measures where the two cross -- the eps window. The
K = 2 production run (orbprod.py) is what actually closes it; this decides where to point it.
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
print("Re_c = %.6f  Om_c = %.6f  N = %d" % (REC, Om_c, N), flush=True)
print("predicted: cond = 5.46e6/eps ; |F_seed| = 2.95 eps^2 ; digits ~ 11 - log10(cond)\n", flush=True)


def jac(X, eps):
    F = orbit.resid(a, X, eps, phi)
    J = np.empty((N, N), complex); t = 1e-5
    for j in range(N):
        e = np.zeros(N, complex); e[j] = 1.0
        J[:, j] = (orbit.resid(a, X + t*e, eps, phi) - F)/t
    return F, J


for eps in (1e-2, 3e-2, 1e-1):
    X = np.zeros(N, complex)
    X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel()
    X[-3] = D0; X[-2] = Om_c; X[-1] = REC
    X[2*n:3*n] = eps*ps1; X[3*n:4*n] = eps*om1
    print("=== eps = %.3e   (predicted cond %.2e, ~%.1f digits) ==="
          % (eps, 5.46e6/eps, 11 - np.log10(5.46e6/eps)), flush=True)
    F0 = np.abs(orbit.resid(a, X, eps, phi)).max()
    for it in range(7):
        F, J = jac(X, eps)
        nr = np.abs(F).max()
        s = np.linalg.svd(J, compute_uv=False)
        print("   it %d  |F| = %.4e  cond = %.3e  Om = %.7f  Re = %.6f  C_D = %.6f"
              % (it, nr, s[0]/s[-1], X[-2].real, X[-1].real, X[-3].real), flush=True)
        if nr < 1e-11: print("   CONVERGED", flush=True); break
        dX = np.linalg.solve(J, -F)
        lam = 1.0
        for _ in range(14):
            if np.abs(orbit.resid(a, X + lam*dX, eps, phi)).max() < nr: break
            lam *= 0.5
        else:
            print("   no descent; |dX| = %.3e" % np.linalg.norm(dX), flush=True); break
        X = X + lam*dX
    nr = np.abs(orbit.resid(a, X, eps, phi)).max()
    mu = X[-1].real - REC
    print("   RESULT  |F|: %.4e -> %.4e  (drop %.1e x)" % (F0, nr, F0/max(nr, 1e-300)), flush=True)
    print("   mu = Re-Re_c = %+.6e   mu/eps^2 = %+.6e   Om = %.7f   St = %.6f\n"
          % (mu, mu/eps**2, X[-2].real, X[-2].real/np.pi), flush=True)

print("THE WINDOW: the eps where |F| drops most is where the K=2 production run should start.", flush=True)
print("mu/eps^2 roughly CONSTANT and POSITIVE across eps => supercritical Hopf branch, tracked.", flush=True)
