"""D17 -- CERTIFIED ENCLOSURE OF THE OUTER-ROW TRUNCATION, PER MODE (python-flint / arb).

THE REDUCTION (by hand, before any computation). On an exact exterior mode om = e^{x/2nu}K_m(mu r)e^{im th},
with beta = t z, every theta-dependent term of the corrected row cancels identically (beta c against z t c;
the three sin^2 terms; the i m sin terms; the cos terms). What is left is THETA-INDEPENDENT:
    res_m(z) = z K_m'(z)/K_m(z) + z + 1/2 + (4m^2 - 1)(1 - 1/z)/(8z)
i.e. the exact Bessel log-derivative minus its two-term Hankel expansion. So the corrected row's ENTIRE
error is one scalar per mode, and the interface/closure term D17 is sup_m |res_m| over the parameter set.

WHAT IS CERTIFIED. z = R sqrt(lam^2 + 2 lam lam_e), lam = Re/4, for
    Re in [46, 51]   (brackets the literature Re_c ~ 46.7 and the target Re = 50)
    lam_e = i k Om,  Om in [0.34, 0.42],  k = 0..4   (every harmonic the orbit certificate uses)
    |m| <= 32        (Nt = 64 resolves |m| <= 32; |m| > Nt/2 is angular truncation, which belongs to D4)
    R_n in {48, 100}
Parameter intervals are covered by arb BALLS; K'_m/K_m = -K_{|m-1|}/K_m - m/z uses SCALED Bessels
(e^z K), so the ratio is exact and nothing overflows at |z| ~ 1300. Every printed bound is a rigorous upper
bound on |res_m| over its whole cell.
"""
import time, itertools
from flint import arb, acb, ctx
ctx.prec = 120

def ball(lo, hi):
    return arb((lo + hi)/2, (hi - lo)/2)

def res_bound(Reb, Omb, k, R, m):
    lam = Reb/4
    le = acb(0, 1)*k*Omb
    mu = (lam*lam + 2*lam*le).sqrt()
    z = acb(R)*mu
    Km = z.bessel_k(m, scaled=True)
    Km1 = z.bessel_k(abs(m - 1), scaled=True)
    KpK = -Km1/Km - acb(m)/z
    r = z*KpK + z + acb(0.5) + acb(4*m*m - 1)*(1 - 1/z)/(8*z)
    return r.abs_upper()

def cover(lo, hi, n):
    w = (hi - lo)/n
    return [ball(lo + i*w, lo + (i + 1)*w) for i in range(n)]

t0 = time.time()
print("certified sup |res_m| (Robin-coefficient error of the corrected outer row), per cell\n")
print("  R_n  k   m-range      sup|res|  (certified)")
summary = {}
for R in (48, 100):
    for k in range(0, 5):
        Res = cover(46.0, 51.0, 10)
        Oms = cover(0.34, 0.42, 8 if k else 1)
        worst = {}
        for m in range(0, 33):
            b = arb(0)
            for Reb, Omb in itertools.product(Res, Oms):
                u = res_bound(Reb, Omb, k, R, m)
                if u > b: b = u
            worst[m] = b
        grp = [(0, 4), (5, 8), (9, 16), (17, 24), (25, 32)]
        for g0, g1 in grp:
            s = max((worst[m] for m in range(g0, g1 + 1)), key=lambda x: float(x.upper()))
            print("  %4d %2d   %2d..%2d    %s" % (R, k, g0, g1, s.upper().str(4, radius=False)), flush=True)
        summary[(R, k)] = max(worst.values(), key=lambda x: float(x.upper()))
print("\nPER (R_n, k): certified sup over all |m| <= 32, Re in [46,51], Om in [0.34,0.42]")
for key, v in summary.items():
    print("  R_n=%3d k=%d :  %s" % (key[0], key[1], v.upper().str(4, radius=False)))
print("\n(%.1f s)" % (time.time() - t0))
