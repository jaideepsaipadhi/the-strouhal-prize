"""A2 + A3 IN SECONDS: THE HOPF POINT AS A ROOT OF AN ANALYTIC SCALAR, PLUS RICHARDSON.

REDUCTION 1 (why eigen-solves are unnecessary). The self-consistent eigen-equation of hopfom is
(J(lam_e) + lam_e B) q = lam B q at lam = lam_e, i.e. simply  J(Re; lam) q = 0 . With the corrected
symbol (t, j2, the 1/(1-q2) rescaling) every entry of J is HOLOMORPHIC in lam. So with fixed border
vectors b = B q0, c = q0,
        [[J(Re; lam), b], [c^H, 0]] [v; g] = [0; 1]
defines a scalar g(Re, lam) analytic in lam, vanishing exactly at self-consistent eigenvalues (simple
ones: <p, B q0> != 0 is precisely B2's simplicity). A complex SECANT on g costs one sparse LU per step --
no Arnoldi, no mode tracking (the root is continued in lam, which is the eigenvalue itself). The outer
problem sigma(Re) = Re lam(Re) = 0 is a real secant over exactly-solved, warm-started steady states.
The only selection is the initial lam: argmax Re among oscillatory eigenvalues of ONE shift-invert solve.

REDUCTION 2 (why coarse grids suffice). D2 measured clean 2nd order in xi and phi, so
Re_c(h) = Re_c + C h^2 + O(h^3); three grids refined by 1.5 give the observed order p and a Richardson
limit Re_c + (Re2 - Re1)/(1.5^p - 1), with the order CHECKED rather than assumed.
REDUCTION 3 (why A2 is now a flatness check). D17 certified the outer-row error at <= 7.8e-4 (R_n=48)
and 8.6e-5 (R_n=100) per mode, so the truncation distance should no longer move Re_c beyond that level.
"""
import math, time, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import steadyom, hopfom
AM = 0.75

def fields(a, psi, om):
    R = a.r[:, None]
    U1 = (steadyom.dth(psi, a)/R)*np.cos(a.T) - (-steadyom.dxi(psi, a.dxi)/R)*np.sin(a.T)
    U2 = (steadyom.dth(psi, a)/R)*np.sin(a.T) + (-steadyom.dxi(psi, a.dxi)/R)*np.cos(a.T)
    return U1, U2, steadyom.dxi(om, a.dxi)/R, steadyom.dth(om, a)

def Jl(a, F, lam):
    a.lam_e = lam; a.symbol(); return a.assemble(*F).tocsc()

def gval(a, F, lam, b, c):
    J = Jl(a, F, lam)
    M = sp.bmat([[J, sp.csc_matrix(b[:, None])], [sp.csc_matrix(c.conj()[None, :]), None]]).tocsc()
    rhs = np.zeros(M.shape[0], complex); rhs[-1] = 1.0
    return spla.spsolve(M, rhs)[-1]

def root_lam(a, F, lam0, b, c, tol=1e-12):
    l0, l1 = lam0, lam0 + 1e-3
    g0, g1 = gval(a, F, l0, b, c), gval(a, F, l1, b, c)
    for _ in range(30):
        l2 = l1 - g1*(l1 - l0)/(g1 - g0)
        l0, g0, l1 = l1, g1, l2; g1 = gval(a, F, l1, b, c)
        if abs(l1 - l0) < tol: break
    return l1

def hopf_point(Nr, Nt, Rn, Re0=46.5, Re1=47.5):
    t0 = time.time()
    a, psi, om, D, _ = steadyom.solve(Nr, Nt, Rn, Re0, verbose=False, amap=AM)
    F = fields(a, psi, om)
    J0 = Jl(a, F, 0.0); B = hopfom.Bmat(a)
    vals, vecs = spla.eigs(J0, k=10, M=B, sigma=0.02+0.40j, which='LM')
    idx = [q for q in np.argsort(-vals.real) if vals[q].imag > 0.05][0]
    q0 = vecs[:, idx]; b = B @ q0; c = q0
    lam = root_lam(a, F, vals[idx], b, c)
    hist = [(Re0, lam)]; init = (psi, om, D)
    Re_next = Re1
    for _ in range(12):
        a, psi, om, D, _ = steadyom.solve(Nr, Nt, Rn, Re_next, verbose=False, amap=AM, init=init)
        init = (psi, om, D); F = fields(a, psi, om)
        lam_guess = hist[-1][1] if len(hist) < 2 else hist[-1][1] + (hist[-1][1]-hist[-2][1])*(Re_next-hist[-1][0])/(hist[-1][0]-hist[-2][0])
        lam = root_lam(a, F, lam_guess, b, c)
        hist.append((Re_next, lam))
        (x0, l0), (x1, l1) = hist[-2], hist[-1]
        if abs(l1.real) < 1e-10: break
        Re_next = x1 - l1.real*(x1 - x0)/(l1.real - l0.real)
    Rec, lam = hist[-1]
    return Rec, lam.imag, abs(lam.real), time.time() - t0

if __name__ == '__main__':
    import sys
    H = math.log(100.0)/95.0
    runs = {"refine": [(64, 32, 100.0), (95, 48, 100.0), (142, 72, 100.0)],
            "domain": [(int(round(math.log(48.0)/H)), 48, 48.0), (95, 48, 100.0), (int(round(math.log(200.0)/H)), 48, 200.0)]}
    which = sys.argv[1] if len(sys.argv) > 1 else "refine"
    out = []
    for (nr, nt, rn) in runs[which]:
        rc, om_, sres, dt = hopf_point(nr, nt, rn)
        out.append((nr, nt, rn, rc, om_))
        print("  %3dx%3d R_n=%5.0f   Re_c = %.6f   Om_c = %.6f   St = %.6f   |sigma| = %.1e   (%.0f s)"
              % (nr, nt, rn, rc, om_, om_/math.pi, sres, dt), flush=True)
    if which == "refine" and len(out) == 3:
        r1, r2, r3 = [o[3] for o in out]
        p = math.log(abs((r2 - r1)/(r3 - r2)))/math.log(1.5) if r3 != r2 else float('nan')
        lim = r3 + (r3 - r2)/(1.5**p - 1)
        s1, s2, s3 = [o[4] for o in out]
        ps = math.log(abs((s2 - s1)/(s3 - s2)))/math.log(1.5)
        slim = s3 + (s3 - s2)/(1.5**ps - 1)
        print("  observed order p = %.2f (expect 2)   Richardson Re_c = %.4f   (literature ~46.7)" % (p, lim))
        print("  Om: order %.2f   Richardson Om_c = %.5f   St = %.5f   (literature ~0.117-0.12)" % (ps, slim, slim/math.pi))
    if which == "domain":
        v = [o[3] for o in out]
        print("  domain spread = %.2e   (D17 predicts <~1e-3; old symbol: 20+)" % (max(v) - min(v)))
