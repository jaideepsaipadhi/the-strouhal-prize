# 19_TAIL_GP2 -- rigorous (arb) UPPER bounds, uniform over a c-interval, of the GP kernel quantities.
#   F(zeta) = e^{c zeta_1} K0(kap|zeta|),  c = sqrt(gamma)/2 in [c_lo, c_hi],  kap = sqrt(i + c^2)
#   P0 = int_0^inf r I0(cr)|K0(kap r)| w(r) dr                           = M0^w  (theta-integral exact)
#   P1 = int_0^inf r sqrt(I0(cr)(A I0(cr) - B I1(cr))) w(r) dr           >= M1^w  (Cauchy-Schwarz in theta)
#   P2 = int_0^inf r^2 sqrt(...) w(r) dr                                  >= M2^w
#   A = c^2|K0|^2 + |kap K1|^2,  B = 2c Re(K0 conj(kap K1)),  w(r) = 1 + 1.5 l r  (>= W(l zeta), 19 Sec.1)
# Method (no monotonicity in gamma assumed; every step an upper bound):
#   [0,eps]  : |K_n(kap r)| <= K_n(a r) (a = Re kap; integral repr.), K1(x) <= 1/x, int_0^e rK0(ar) = (1-aeK1(ae))/a^2
#   [eps,R]  : rectangles (r-panel) x (c-interval). Each factor bounded by value at the rectangle centre
#              (high-precision point evaluation) + half-widths x derivative majorants built from REAL Bessel
#              values K_n(a_lo p), which dominate |K_n(kap r)| on the rectangle (r>=p, Re kap>=a_lo).
#              I_n(cr) increasing in c and r -> corner values. B bounded below by centre value - Lipschitz.
#              Upper Riemann sum.
#   [R,inf)  : I_n(cr) <= e^{cr},  K_n(x) <= C_R e^{-x}/sqrt(x) for x >= a_lo R
#              (x^{1/2}e^x K_1(x) decreasing; K_0(x) <= sqrt(pi/2x) e^{-x}).
# Usage:  python3 tail_gp2_arb.py C_LO C_HI L [HABS]        (one c-interval; prints upper P0 P1 P2)
#         python3 tail_gp2_arb.py --table CMAX DC L [HABS]  (all c-intervals of [0,CMAX]; POD)
import sys, time
from flint import arb, acb, ctx
ctx.prec = 128
DEBUG = False

def _max(x, y):
    return x if x > y else (y if y > x else arb(max(x.upper(), y.upper())))
def _min_up(x, y):          # an upper bound valid for both: take the one with the smaller upper end
    return x if x.upper() < y.upper() else y

def _min_up_neg(x, y):      # a LOWER bound valid for both
    return x if x.lower() < y.lower() else y

def _bes(x, kind, n, scaled=False):
    """robust Bessel evaluation: python-flint/arb sporadically returns a useless ball at a given precision
    (observed: real K_0 scaled at x~53.6, prec 128). Retry at several precisions; every returned ball is a valid
    enclosure, so taking the first tight one is rigorous."""
    best = None
    for pr in (96, 160, 256, 512, 1024):
        old = ctx.prec; ctx.prec = pr
        try:
            v = x.bessel_k(n, scaled=scaled) if kind == "k" else x.bessel_i(n, scaled=scaled)
        finally:
            ctx.prec = old
        m = abs(v)
        if v.is_finite() and m.rad() < 1e-6*m.mid():
            return v
        if v.is_finite() and (best is None or abs(v).rad() < abs(best).rad()): best = v
    return best if best is not None else x.bessel_k(n) * acb("nan")

def _kt(z):
    """scaled K_0, K_1 at a (near-)point z; retries at higher precision if flint returns a useless ball"""
    k0 = _bes(z, "k", 0, True); k1 = _bes(z, "k", 1, True)
    return k0, k1          # if useless, _min_up below falls back to the real majorant

def enclose(c_lo, c_hi, l, habs="0.02", hrel="0.05", eps="1e-6", Rfac=30):
    c_lo = arb(c_lo); c_hi = arb(c_hi); l = arb(l)
    cm = (c_lo + c_hi)/2; dc = (c_hi - c_lo)/2
    I = acb(0, 1)
    kap_of = lambda cc: (I + cc*cc).sqrt()
    a_lo = kap_of(c_lo).real; kab_hi = abs(kap_of(c_hi)); kab_lo = abs(kap_of(c_lo))
    d_lo = kap_of(c_hi).real - c_hi          # Re kap - c is decreasing in c (d/dc < 0 since Re kap' = c Re(1/kap) < 1)
    R = arb(Rfac)/d_lo            # any R works; the tail below is bounded for the R actually used
    habs = arb(habs); hrel = arb(hrel); eps = arb(eps)
    kapm = kap_of(cm)
    res = [arb(0), arb(0), arb(0)]
    # panel endpoints are EXACT binary floats (no ball growth along the sweep)
    Rf = float(R.upper()); pf = float(eps.lower()); hr = float(hrel.mid()); ha = float(habs.mid())
    while pf < Rf:
        qf = min(pf + min(pf*hr, ha), Rf)
        p = arb(pf); q = arb(qf)
        rm = (p + q)/2; dr = (q - p)/2
        # SCALED Bessel functions throughout: Kt_n(z) = K_n(z)e^{z}, It_n(x) = I_n(x)e^{-x}.
        # |K_n(kap r)| = |Kt_n(kap r)| e^{-a r};  I_n(cr) = It_n(cr) e^{cr}; common factor e^{-(a-c)r} <= e^{-d_lo p}.
        k0r = _bes(a_lo*p, 'k', 0, True); k1r = _bes(a_lo*p, 'k', 1, True)   # >= |Kt_n(kap r)| on rectangle
        K0, K1 = _kt(kapm*rm)
        # |d/dr Kt_0(kap r)| = |kap||Kt_0 - Kt_1| ; |d/dr Kt_1(kap r)| = |kap||Kt_1 - Kt_0 - Kt_1/(kap r)|
        dK0 = kab_hi*(k0r + k1r)
        dK1 = kab_hi*(k0r + k1r + k1r/(kab_lo*p))
        cfac = q*c_hi/kab_lo                              # |d(kap r)/dc| = r c/|kap|
        K0s = _min_up(abs(K0) + dr*dK0 + dc*cfac*(k0r + k1r), k0r)
        K1s = _min_up(abs(K1) + dr*dK1 + dc*cfac*(k0r + k1r + k1r/(kab_lo*p)), k1r)
        I0u = _bes(c_lo*p, 'i', 0, True)            # It_0 decreasing
        I1u = I0u                                          # It_1 <= It_0
        # lower bound for It_1 on x in [c_lo p, c_hi q]: centre value - half-width * Lip,
        # |It_1'| = |It_0 - It_1 - It_1/x| <= It_0 + It_0/2 (I_1/I_0 <= x/2, It_1 <= It_0), It_0 <= It_0(c_lo p)
        xm = (c_lo*p + c_hi*q)/2; hx = (c_hi*q - c_lo*p)/2
        I1l = _bes(xm, 'i', 1, True) - hx*arb("1.5")*I0u
        E = (-d_lo*p).exp()
        wu = 1 + arb("1.5")*l*q
        Bm = 2*cm*(K0*(kapm*K1).conjugate()).real
        dB_r = 2*c_hi*kab_hi*(dK0*K1s + K0s*dK1)
        dB_c = 2*K0s*kab_hi*K1s + 2*c_hi*(cfac*(k0r + k1r)*kab_hi*K1s + K0s*(c_hi/kab_lo)*K1s
                                          + K0s*kab_hi*cfac*(k0r + k1r + k1r/(kab_lo*p)))
        Blo = Bm - dr*dB_r - dc*dB_c
        # s = I0(A I0 - B I1) = I0[ |D|^2 I0 + B (I0 - I1) ],  D := c K0 - kap K1  (A - B = |D|^2 exactly).
        # This avoids the cancellation A - B at large cr (I1/I0 -> 1).
        Dm = cm*K0 - kapm*K1
        dD_r = c_hi*dK0 + kab_hi*dK1
        dD_c = K0s + c_hi*cfac*(k0r + k1r) + (c_hi/kab_lo)*K1s + kab_hi*cfac*(k0r + k1r + k1r/(kab_lo*p))
        Ds = _min_up(abs(Dm) + dr*dD_r + dc*dD_c, c_hi*K0s + kab_hi*K1s)
        Bup = _min_up(Bm + dr*dB_r + dc*dB_c, 2*c_hi*kab_hi*K0s*K1s)
        dI = I0u - I1l                                     # >= It_0 - It_1 on the rectangle
        s = I0u*(Ds*Ds*I0u + (Bup*dI if not (Bup < 0) else Bup*arb(0)))
        su = arb(s.upper()) if s.upper() > 0 else arb(0)
        f0 = q*I0u*K0s*wu*E
        f1 = q*su.sqrt()*wu*E
        L = 2*dr
        res[0] += L*arb(f0.upper()); res[1] += L*arb(f1.upper()); res[2] += L*arb((f1*q).upper())
        pf = qf
    R = arb(Rf)
    ae = a_lo*eps; ece = (c_hi*eps).exp(); Wm = 1 + arb("1.5")*l*eps
    J0 = (1 - ae*_bes(ae, 'k', 1))/(a_lo*a_lo)
    h1 = ece*(c_hi*J0 + kab_hi*eps/a_lo)*Wm
    heads = [ece*J0*Wm, h1, h1*eps]
    aR = a_lo*R
    CR = _max(arb("1.2533141373155003"), _bes(aR, 'k', 1)*aR.sqrt()*aR.exp())
    tails = []
    for which, m in ((0, 1), (1, 1), (2, 2)):
        Kfac = arb(1) if which == 0 else (c_hi + kab_hi)
        tl = arb(0)
        for pw, co in ((arb(m) - arb("0.5"), arb(1)), (arb(m) + arb("0.5"), arb("1.5")*l)):
            tl += co*R**pw*(-d_lo*R).exp()/(d_lo - pw/R)
        tails.append(Kfac*CR*tl/a_lo.sqrt())
    if DEBUG: print([x.str(5) for x in heads], [x.str(5) for x in res], [x.str(5) for x in tails])
    return [(heads[i] + res[i] + tails[i]).upper() for i in range(3)]

if __name__ == "__main__":
    t = time.time()
    if sys.argv[1] == "--table":
        cmax, dcs, l = float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
        hab = sys.argv[5] if len(sys.argv) > 5 else "0.02"
        print("# c-interval  gamma-interval | UPPER P0^w P1^w P2^w  (w = 1+1.5*%s*r, habs=%s)" % (l, hab))
        c = 0.0
        while c < cmax - 1e-12:
            cb = min(c + dcs, cmax)
            P = enclose(repr(c), repr(cb), l, habs=hab)
            print("[%.4f,%.4f] [%.4f,%.4f] | %s %s %s  (%.0fs)" % (c, cb, 4*c*c, 4*cb*cb,
                  P[0].str(7), P[1].str(7), P[2].str(7), time.time() - t), flush=True)
            c = cb
    else:
        hab = sys.argv[4] if len(sys.argv) > 4 else "0.02"
        P = enclose(sys.argv[1], sys.argv[2], sys.argv[3], habs=hab)
        print("c in [%s,%s], l=%s : UPPER P0 %s  P1 %s  P2 %s   (%.1fs)" % (sys.argv[1], sys.argv[2], sys.argv[3],
              P[0].str(7), P[1].str(7), P[2].str(7), time.time() - t))
