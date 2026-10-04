"""Manufactured-solution convergence study for the FULL nonlinear time-periodic operator
    F(psi) = Omega d_tau Lap psi + J(psi, Lap psi) - nu Lap^2 psi   (nu = 2/65, r in [1,100]).

psi* = A g(r) u(theta) w(tau) (gal_mms.manufactured): analytic, psi=psi_r=0 at r=1, negligible at
r=100, Fourier coefficients decaying like rho^|m| and rho^|k| (rho = 0.15).  Forcing f = F(psi*)
exactly (separable closed form, cross-checked against a full sympy expression).  The Galerkin
solution (gal_mms.MMSProblem, Newton-GMRES to |R|/|f| < 1e-11) is compared with psi* (max rel
error on a 48x48 x 400-point grid, r in [1,20]).

Studies (others held fixed at the reference size):  p in P_LIST  |  M in M_LIST  |  K in K_LIST.
PASS if in each study: the error falls by >= 100x, is monotone (up to 1.5x wiggle) until within
10x of the floor, and (M, K) the fitted geometric rate lies within [0.5, 2]x of rho = 0.15.
Also: the Galerkin residual of the exact solution's projection (consistency) and the Jacobian (FD).
Run:  python3 scripts/gal/tests/test_manufactured.py [--quick]      (~3-6 min full; 2 cores)
"""
import os, sys, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import gal_mms as G

RHO = 0.15
QUICK = '--quick' in sys.argv
PREF, KREF, MREF = (12, 6, 6) if QUICK else (14, 9, 9)
P_LIST = [6, 8, 10, 12] if QUICK else [6, 8, 10, 12, 14, 16]
M_LIST = [1, 2, 3, 4, 5] if QUICK else [1, 2, 3, 4, 5, 6, 7, 8]
K_LIST = [0, 1, 2, 3, 4] if QUICK else [0, 1, 2, 3, 4, 5, 6, 7, 8]
fails = []


def check(name, ok, msg):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")
    if not ok:
        fails.append(name)


def cross_check_forcing(psi, f):
    import sympy as s
    t, th, r = s.symbols('tau theta r', real=True)
    A, at, ath = 0.3, (1 + RHO**2) / (2 * RHO), (1 + RHO**2) / (2 * RHO)
    g = (r - 1)**2 * s.exp(-(r - 1)**2 / 2) * (1 + (r - 1) / 3)
    u = (s.sin(th) + s.Rational(3, 10)) / (ath - s.cos(th - s.Rational(2, 5)))
    w = (1 + s.cos(t) / 2) / (at - s.cos(t + s.Rational(1, 3)))
    P = A * g * u * w
    lap = lambda e: s.diff(e, r, 2) + s.diff(e, r) / r + s.diff(e, th, 2) / r**2
    q = lap(P)
    F = G.OMEGA * s.diff(q, t) + (s.diff(P, r) * s.diff(q, th) - s.diff(P, th) * s.diff(q, r)) / r - G.NU * lap(q)
    Fn = s.lambdify((t, th, r), F, 'numpy')
    rng = np.random.default_rng(1)
    err = 0.0
    for _ in range(4):
        a, b, c = rng.uniform(0, 2 * np.pi), rng.uniform(0, 2 * np.pi), rng.uniform(1.2, 6)
        v = f(np.array([a]), np.array([b]), np.array([c]))[0, 0, 0]
        err = max(err, abs(v - Fn(a, b, c)) / (1 + abs(v)))
    check("forcing closed form vs sympy", err < 1e-12, f"max rel diff {err:.1e}")


def solve(psi, f, p, K, M):
    P = G.MMSProblem(G.default_elems(), p, K, M)
    G.set_forcing(P, f)
    c, hist = P.solve(G.project_exact(P, psi))
    return P, c, hist[-1] / np.linalg.norm(P.f), G.mms_error(P, c, psi)


def study(name, vals, fn, rate=None):
    errs = []
    for v in vals:
        t0 = time.time()
        P, c, res, e = fn(v)
        errs.append(e)
        print(f"    {name}={v:3d}  n_r={P.n:3d}  |R|/|f|={res:.1e}  err={e:.3e}  ({time.time()-t0:.1f}s)")
        if res > 1e-9:
            check(f"{name}={v} Newton converged", False, f"|R|/|f| = {res:.1e}")
    errs = np.array(errs)
    floor = errs.min()
    active = errs > 10 * floor
    mono = all(errs[i + 1] <= 1.5 * errs[i] for i in range(len(errs) - 1) if active[i])
    check(f"{name}-study reduction", errs[0] / floor >= 100, f"{errs[0]:.1e} -> {floor:.1e} ({errs[0]/floor:.0f}x)")
    check(f"{name}-study monotone", mono, "until within 10x of floor")
    idx = np.where(errs > 30 * floor)[0]
    if rate is not None and len(idx) >= 2:
        sl = np.polyfit(np.array(vals)[idx], np.log(errs[idx]), 1)[0]
        check(f"{name}-study geometric rate", 0.5 * rate <= np.exp(sl) <= 2 * rate,
              f"fitted rho = {np.exp(sl):.3f} (psi* spectrum rho = {rate})")
    elif rate is None and len(idx) >= 2:
        sl = np.polyfit(np.array(vals)[idx], np.log(errs[idx]), 1)[0]
        print(f"    fitted per-degree factor {np.exp(2*sl):.3f} per +2 in p (spectral)")
    return errs


def main():
    T0 = time.time()
    psi, f = G.manufactured(rho_t=RHO, rho_th=RHO)
    print("== consistency / Jacobian ==")
    cross_check_forcing(psi, f)
    P = G.MMSProblem(G.default_elems(), 8, 2, 3)
    rng = np.random.default_rng(0)
    sh = (5, 7, P.n)
    c = 0.05 * (rng.standard_normal(sh) + 1j * rng.standard_normal(sh)); v = rng.standard_normal(sh) + 0j
    fd = (P.residual(c + 1e-5 * v) - P.residual(c - 1e-5 * v)) / 2e-5
    je = np.linalg.norm(fd - P.jac(c, v)) / np.linalg.norm(fd)
    check("Jacobian vs central FD", je < 1e-8, f"rel {je:.1e}")
    print(f"== p-study (K={KREF}, M={MREF}) ==")
    study("p", P_LIST, lambda p: solve(psi, f, p, KREF, MREF))
    print(f"== M-study (p={PREF}, K={KREF}) ==")
    study("M", M_LIST, lambda M: solve(psi, f, PREF, KREF, M), RHO)
    print(f"== K-study (p={PREF}, M={MREF}) ==")
    study("K", K_LIST, lambda K: solve(psi, f, PREF, K, MREF), RHO)
    print(f"== {'ALL PASS' if not fails else 'FAILED: ' + ', '.join(fails)}  ({time.time()-T0:.0f}s)")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
