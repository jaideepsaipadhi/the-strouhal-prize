# 17_CERTS_RECHECKS item 8: arb certificates for
#   N0 = int_0^inf |K0(e^{i pi/4} s)| s ds,  N1 = int_0^inf |K1(e^{i pi/4} s)| s ds    (13_B4_LINF §K)
#   mubar_k (12_NORM_A1 §5.1), sup over |k|>=1, Omega in [0.45, 0.52], nu = 2/65.
# Rigorous: acb.integral (Petras/Johansson) on [eps, S] with analytic-flag checks; [0,eps] and [S,inf)
# bounded by the proved majorants |K_n(w)| <= K_n(Re w) and elementary tails.  Usage: python3 N01_mu_cert.py [N|mu] [K]
import sys, time
from flint import arb, acb, ctx
ctx.prec = 64
PI = arb.pi()
W = acb(arb(2).sqrt()/2, arb(2).sqrt()/2)     # e^{i pi/4}
Wc = W.conjugate()

def absK(n):
    # s*|K_n(w s)| = s*sqrt(K_n(ws) K_n(conj(w) s)); product is real-positive on s>0 (K_n has no zeros in Re>0)
    def f(z, an):
        if an and not (z.real.lower() > 0): return acb('nan')
        p = (W*z).bessel_k(n, scaled=True)*(Wc*z).bessel_k(n, scaled=True)   # = K K~ e^{sqrt2 z}
        return z*p.sqrt(analytic=an)*(-z/arb(2).sqrt()).exp()
    return f

def absK_pt(z, n):
    """|K_n(e^{i pi/4} z)| for a point z, retrying at higher precision until the ball is tight
    (arb's complex K_n can lose many bits for 20 < |z| < 60 at a given precision)."""
    for p in (64, 128, 192, 256, 384, 512):
        old = ctx.prec; ctx.prec = p
        h2 = arb(2).sqrt()/2; v = abs((acb(h2, h2)*z).bessel_k(n)); ctx.prec = old
        if v.is_finite() and v.rad() <= 1e-9*abs(v.mid()): return v
    raise RuntimeError("K_n enclosure failed at z=%s" % z)
def N_cert(n, eps=arb('1e-6'), S=arb(60), h=arb('1e-3')):
    """Midpoint rule with a rigorous Lipschitz remainder (acb.integral is unusable: arb's complex K_n
    blows up on non-point balls).  On [s0,s0+h]:  int f in h f(mid) +/- h^2/4 * L,
      L >= |d/ds (s K_n(ws))|:  n=0: K0(s0/rt2) + s1 K1(s0/rt2);  n=1: s1 K0(s0/rt2)
    (identities (zK1)' = -zK0, K0' = -K1, and |K_n(w)| <= K_n(Re w) with K_n decreasing on (0,inf))."""
    rt2 = arb(2).sqrt(); mid = arb(0); err = arb(0)
    s0 = arb(float(eps.mid()))
    while s0 < S:                                   # step min(h, s0/100): keeps h^2 L small near the log/1/s end
        hf = float(h.mid()) if float(s0.mid()) > 100*float(h.mid()) else float(s0.mid())/100
        s1 = arb(float(s0.mid()) + hf)             # exact dyadic end points: panels stay contiguous, balls stay points
        hh = s1 - s0; m = (s0 + s1)/2
        z = acb(m)
        val = m*absK_pt(z, n)
        x0 = s0/rt2
        L = (x0.bessel_k(0) + s1*x0.bessel_k(1)) if n == 0 else s1*x0.bessel_k(0)
        mid += hh*val; err += hh*hh/4*L; s0 = s1
    mid = mid + arb(0, 1)*err
    # head [0,eps]: |K_n(ws)| <= K_n(s/sqrt2);  n=0: int_0^c xK0(x)dx = 1 - cK1(c) <= c*... bound by 2*(1-cK1(c)) with c=eps/sqrt2
    c = eps/arb(2).sqrt()
    if n == 0: head = 2*(1 - c*c.bessel_k(1))
    else:      head = arb(2).sqrt()*eps            # s K1(s/sqrt2) = sqrt2 (x K1(x)) <= sqrt2
    # tail [S,inf): x = s/rt2 >= x0.  sqrt(x)e^x K_0(x) increases to sqrt(pi/2); sqrt(x)e^x K_1(x) decreases (Baricz 2010),
    # so K_n(x) <= C_n x^{-1/2} e^{-x}, C_0 = sqrt(pi/2), C_1 = sqrt(x0) e^{x0} K_1(x0).
    x0 = S/rt2
    C = (PI/2).sqrt() if n == 0 else x0.sqrt()*x0.exp()*x0.bessel_k(1)
    tail = 2*C*(-x0).exp()*(x0.sqrt() + 1)
    lo, hi = mid, mid + arb(0, 1)*0 + head.upper() + tail.upper()
    return mid.lower(), (mid + head + tail).upper()

NU = arb(2)/65; A = 1/(2*NU)
def alpha_kappa(k, Om):
    q = (acb(A*A, k*Om/NU)).sqrt(); al = q.real; return al, al - A

def mubar_upper(k, Om, verbose=False):
    """Upper bound U_k >= mubar_k, using sqrt(1+ru) <= 1+ru/2 so that the theta-integral is closed form:
       int_0^{2pi} e^{-ar(1-cos)} (1+ r(1-cos)/2) dth = 2pi e^{-ar}[I0(ar)(1+r/2) - (r/2) I1(ar)]."""
    al, ka = alpha_kappa(k, Om); aa = acb(A)
    pref = arb(k)/(2*PI*NU)*(PI/(2*al)).sqrt()*2*PI
    def f(z, an):
        if an and not (z.real.lower() > 0): return acb('nan')
        x = aa*z
        i0 = x.bessel_i(0, scaled=True); i1 = x.bessel_i(1, scaled=True)
        return z.sqrt(analytic=an)*(1+z).sqrt(analytic=an)*(-ka*z).exp()*(i0*(1+z/2) - z/2*i1)
    eps = arb('1e-6'); S = arb(60)/ka + 200
    mid = acb.integral(f, eps, S, rel_tol=arb(2)**-30).real
    # [0,eps]: scaled I0 <=1, (1+r/2)I0 - r/2 I1 <= 1+r/2 : int_0^eps sqrt(r(1+r))(1+r/2) <= eps^{3/2}
    head = eps**arb(1.5)*2
    # [S,inf): bracket <= 1+r/2, sqrt(r(1+r)) <= 1+r:  int (1+r)(1+r/2) e^{-ka r} <= e^{-ka S} * poly
    t = S; tail = (-ka*t).exp()*((1+t)*(1+t/2)/ka + (arb(1.5)+t)/ka**2 + 1/ka**3)
    return (pref*(mid + head + tail)).upper(), float(ka.mid())

def B_crude_tail(K, Om):
    """For all integers k >= K: mubar_k <= 2 sqrt(pi/2)/Om*[G(3/2) y^{3/2}(y-a)^{-3/2} + 1.5 G(5/2) y^{3/2}(y-a)^{-5/2}],
       (theta-integral <= 2pi(1+1.5r) since e^{-as}<=1, W<=sqrt((1+r)(1+2r))<=1+1.5r); y = sqrt(k Om/(2 nu)) (lower bound for alpha; y - a lower bound for kappa); decreasing in y>a, so evaluate at k=K."""
    y = (arb(K)*Om/(2*NU)).sqrt(); assert (y - A).lower() > 0
    g32 = PI.sqrt()/2; g52 = 3*PI.sqrt()/4
    return (2*(PI/2).sqrt()/Om*(g32*y**arb(1.5)*(y-A)**arb(-1.5) + arb(1.5)*g52*y**arb(1.5)*(y-A)**arb(-2.5))).upper()

if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else 'all'
    t0 = time.time()
    if part in ('N', 'N0', 'N1', 'all'):
        for n in ((0, 1) if part in ('N', 'all') else (int(part[1]),)):
            lo, hi = N_cert(n, h=arb('1e-3') if n == 0 else arb('2.5e-4')); print("N%d in [%s, %s]" % (n, lo.str(8), hi.str(8)), flush=True)
    if part in ('mu', 'all'):
        K = int(sys.argv[2]) if len(sys.argv) > 2 else 400
        import os; Om = arb(os.environ.get('PPL_OM','0.42'))   # U_k decreasing in Omega (alpha, kappa increasing in Omega) -> worst endpoint
        best = arb(0); rows = []
        k0 = int(sys.argv[3]) if len(sys.argv) > 3 else 1
        for k in range(k0, K):
            u, ka = mubar_upper(k, Om)
            rows.append((k, u)); best = max(best, u, key=lambda v: float(v))
            if True: print("  k=%3d  mubar_k <= %s  (kappa=%.4g)" % (k, u.str(6), ka), flush=True)
        # gap-free: for k not sampled (11..K) use crude bound only if it is below best; else report
        yK = (arb(K)*Om/(2*NU)).sqrt()
        if (yK - A).lower() > 0:
            Bt = B_crude_tail(K, Om); print("  crude uniform bound for all k>=%d: %s" % (K, Bt.str(6)))
        else:
            Bt = arb(0); print("  crude tail bound not applicable at K=%d (needs sqrt(K Om/2nu) > 1/(2nu)); chunk only" % K)
        print("max over k=%d..%d%s (Omega in [%s,0.52]) <= %s" % (k0, K-1, (" and crude tail k>=%d" % K) if Bt > 0 else "", os.environ.get("PPL_OM","0.42"), max([r[1] for r in rows] + [Bt], key=float).str(6)))
    print("time %.1fs" % (time.time() - t0))
