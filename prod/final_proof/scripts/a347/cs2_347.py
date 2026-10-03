"""cs2_347.py -- arb constants for c_S2 (doc 347 sec.1).  python-flint, < 1 s, only orbit input U = sup_S2 |Ubar|.
 (1) sharp radial Poincare constant P*(a,b): inf over phi (phi = 0 at r = 1, phi in Hdot^1(r > 1)) of
     ||grad phi||_{L2(r>1)} / ||phi||_{L2(a<r<b)}  = k1, P* = 1/k1, k1 = least root of
     f(k) = a k (c1 J1(ka) + c2 Y1(ka)) + (c1 J0(ka) + c2 Y0(ka))/log a,  c1 = Y1(kb), c2 = -J1(kb)
     (harmonic A log r on [1,a]; Bessel on [a,b]; free (constant) beyond b).  Enclosed by an arb sign change.
     Holds for vector fields componentwise (Cartesian).  306's P2^2 = int_a^b r log r dr is the Cauchy-Schwarz majorant.
 (2) c_S2 under the 326 booking (one Poincare factor) and under the consistent booking (N_A measures ||grad u|| only, so
     the zero-order u-terms need ||u||_{L2(S2)} <= P ||grad u|| as well as ||phi||_{L2(S2)} <= P ||grad phi||):
       326 :  2 nu g + P (nu h + U g) + P g                       (quintic cut: g = 15/(8l), h = 10/(sqrt3 l^2) + g/a)
       347 :  nu g (P + P) + U g P^2 + P g                         (viscous term integrated by parts; any Lipschitz cut, g = 1/l)
"""
from flint import arb, ctx
ctx.prec = 128
nu = 2 / arb(65)
def P2(a, b):
    F = lambda r: r * r * (2 * r.log() - 1) / 4
    return (F(arb(b)) - F(arb(a))).sqrt()
def f(k, a, b):
    a, b = arb(a), arb(b)
    J = lambda n, z: z.bessel_j(arb(n)); Y = lambda n, z: z.bessel_y(arb(n))   # flint: z.bessel_j(n) = J_n(z)
    c1, c2 = Y(1, k * b), -J(1, k * b)
    return a * k * (c1 * J(1, k * a) + c2 * Y(1, k * a)) + (c1 * J(0, k * a) + c2 * Y(0, k * a)) / a.log()
def Pstar(a, b):
    # float scan (scipy) for the least positive root, then certified arb bracket of relative width 1e-12
    import numpy as np
    from scipy.special import j0, j1, y0, y1
    from scipy.optimize import brentq
    ff = lambda k: a*k*(y1(k*b)*j1(k*a) - j1(k*b)*y1(k*a)) + (y1(k*b)*j0(k*a) - j1(k*b)*y0(k*a))/np.log(a)
    ks = np.linspace(1e-4, 1.0, 20001); v = ff(ks)
    i = int(np.argmax(np.sign(v[1:]) != np.sign(v[:-1])))
    k0 = brentq(ff, ks[i], ks[i+1], xtol=1e-15)
    lo, hi = arb(k0) * (1 - arb("1e-12")), arb(k0) * (1 + arb("1e-12"))
    flo, fhi = f(lo, a, b), f(hi, a, b)
    assert (flo > 0 and fhi < 0) or (flo < 0 and fhi > 0), "no certified sign change"
    assert all(np.sign(v[:i+1]) == np.sign(v[0])), "float scan: earlier root"
    return 1 / hi, 1 / lo          # P* in [1/hi, 1/lo]
U = arb("1.2")
print("nu =", nu, "  U = sup_S2|Ubar| =", U, "(326 value, orbit input)")
for a, b in [(20, 25), (20, 30), (20, 40)]:
    l = arb(b - a); p2 = P2(a, b); pl, ph = Pstar(a, b)
    print("\nS2=[%d,%d]: P2 (306, C-S) = %s   P* (sharp) in [%s, %s]" % (a, b, p2.str(8), pl.str(10), ph.str(10)))
    gq = arb(15) / (8 * l); hq = 10 / (arb(3).sqrt() * l * l) + gq / a; gl = 1 / l
    for name, P in (("P2", p2), ("P*", ph)):
        c326 = 2 * nu * gq + P * (nu * hq + U * gq) + P * gq
        c347q = 2 * nu * gq * P + U * gq * P * P + P * gq
        c347l = 2 * nu * gl * P + U * gl * P * P + P * gl
        print("  [%s] c_S2: 326-booking quintic %s | consistent quintic %s | consistent Lipschitz %s"
              % (name, c326.str(5), c347q.str(5), c347l.str(5)))
