"""gal_oscquad (ENRICH_SPEC v90, piece P2): Gauss-Legendre rules for poly * e^{i w xi} on enriched elements.

Rule: for element e = [a, b] of degree p and effective max |kappa|, the xi-frequency is
  w = 1.5 * kmax_eff * h  (cubic product, 3 kappa_max / 2 * h),  integrand class  g = P_D(xi) e^{i w xi}, D = 2p + 6.
Choose the smallest n >= (D+1)/2 such that the Bernstein-ellipse remainder bound
  |I - I_n| <= ||P_D||_inf[-1,1] * B(n, D, w),
  B = min_rho (64/15) rho^{D-2n} exp(w (rho - 1/rho)/2) / (rho^2 - 1)        (Trefethen 2008, Thm 4.5)
is <= TOL (relative to ||P_D||_inf on [-1,1]; |P_D| <= ||P_D|| rho^D on E_rho by Bernstein's inequality,
|e^{i w z}| <= e^{w Im z} <= e^{w (rho - 1/rho)/2} on E_rho).  The xi-integral; scale by h/2 for r.
qerr_bound(e) returns B for the rule last built for e (or for explicit n, D, w), evaluated in arb (upper bound)
when python-flint is present, else in float with a 1e-10 relative safety factor.
"""
import math
import numpy as np

TOL = 2.0 ** -56
_REC = {}          # e -> (n, D, w)
_CACHE = {}


def _logB(n, D, w, rho):
    return math.log(64 / 15) + (D - 2 * n) * math.log(rho) + w * (rho - 1 / rho) / 2 - math.log(rho * rho - 1)


def _B_float(n, D, w, rho):
    lb = _logB(n, D, w, rho)
    return math.inf if lb > 700 else math.exp(lb)


def _rho_opt(n, D, w):
    """minimise log B over rho > 1 (golden section on log rho; log B is convex enough in practice; any rho is valid)."""
    lo, hi = math.log(1.0 + 1e-6), math.log(64.0)
    f = lambda t: _logB(n, D, w, math.exp(t))
    g = (math.sqrt(5) - 1) / 2
    x1, x2 = hi - g * (hi - lo), lo + g * (hi - lo)
    f1, f2 = f(x1), f(x2)
    for _ in range(120):
        if f1 < f2:
            hi, x2, f2 = x2, x1, f1; x1 = hi - g * (hi - lo); f1 = f(x1)
        else:
            lo, x1, f1 = x1, x2, f2; x2 = lo + g * (hi - lo); f2 = f(x2)
    # round rho to a dyadic so the arb evaluation uses an exact point
    return round(math.exp((lo + hi) / 2) * 2 ** 20) / 2 ** 20


def bound(n, D, w, rho=None):
    """rigorous upper bound B(n, D, w) at rho (default: near-optimal dyadic rho)."""
    rho = rho if rho is not None else _rho_opt(n, D, w)
    try:
        from flint import arb
        r, W = arb(rho), arb(w)  # rho dyadic -> exact; w float -> exact
        v = arb(64) / 15 * r ** (D - 2 * n) * (W * (r - 1 / r) / 2).exp() / (r * r - 1)
        return float(v.upper()) * (1 + 2 ** -50)
    except ImportError:
        return _B_float(n, D, w, rho) * (1 + 1e-10)


def npts(D, w, tol=TOL):
    n = max((D + 2) // 2, 1)
    while bound(n, D, w) > tol:
        n += 1
    return n


def nodes(e, a, b, p, kmax_eff, D=None, nmin=0):
    """(xi, w) Gauss-Legendre on [-1,1] for element e=[a,b]: integrates P_{2p+6}(xi) e^{i omega xi} with relative
    remainder <= qerr_bound(e) <= TOL, omega = 1.5 kmax_eff (b - a).  nmin: caller's minimum point count."""
    D = int(2 * p + 6 if D is None else D)
    om = 1.5 * float(kmax_eff) * (float(b) - float(a))
    n = max(npts(D, om), int(nmin))
    _REC[e] = (n, D, om)
    return gl(n)


def gl(n):
    """Gauss-Legendre (x, w), Newton-refined in 40-digit mpmath from numpy's start, rounded once to float
    (numpy's leggauss weights carry ~1e-14 relative error at n ~ 25-250; these are correctly rounded to ~1 ulp)."""
    if n in _CACHE:
        return _CACHE[n]
    import mpmath as mp
    x0, _ = np.polynomial.legendre.leggauss(n)
    xs, ws = [], []
    with mp.workdps(40):
        for t in x0[: (n + 1) // 2]:
            x = mp.mpf(t)
            for _ in range(4):
                p0, p1 = mp.mpf(1), x
                for k in range(2, n + 1):
                    p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
                dp = n * (x * p1 - p0) / (x * x - 1)
                x -= p1 / dp
            p0, p1 = mp.mpf(1), x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            xs.append(x); ws.append(2 / ((1 - x * x) * dp * dp))
    m = n // 2
    X = np.array([float(v) for v in xs] + [-float(v) for v in xs[:m][::-1]])
    Wt = np.array([float(v) for v in ws] + [float(v) for v in ws[:m][::-1]])
    if n % 2:
        X[(n - 1) // 2] = 0.0
    _CACHE[n] = (X, Wt)
    return _CACHE[n]


def qerr_bound(e=None, n=None, D=None, w=None):
    """rigorous bound on |int_{-1}^1 g - GL_n(g)| / ||P_D||_inf[-1,1] for g = P_D e^{i w xi} (|w| <= w).
    For the r-integral multiply by h_e/2.  P10 consumes this."""
    if e is not None:
        n0, D0, w0 = _REC[e]
        n, D, w = n if n is not None else n0, D if D is not None else D0, w if w is not None else w0
    if 2 * n - 1 >= D and w == 0:
        return 0.0
    return bound(n, D, abs(w))
