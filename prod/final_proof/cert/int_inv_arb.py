# arb versions of 20 §7 interior constants (02 v6 List I #8). Rigorous upper bounds (upper Riemann sums of interval
# enclosures + analytic tails).  nu = 2/65.  Worst endpoint Omega = 0.42 (see 29 §2).
#   python3 int_inv_arb.py N  [Om]                       radial kernel integrals N(j,ell,p), k in {1,2,4,26,100}
#   python3 int_inv_arb.py OS [Om] k rho_lo rho_hi       Oseen masses, partial sum over rho in [rho_lo,rho_hi]
#                                                        (rho_lo=0 adds the small-rho analytic piece; rho_hi=inf adds the tail)
#   python3 int_inv_arb.py D  i0 i1                      D-integrals (Omega-free), x0-boxes i0..i1-1
# Bessel facts used (Re z > 0): K_n(z) = int_0^inf e^{-z cosh t} cosh(nt) dt  =>  |K_n(z)| <= K_n(Re z);
#   sqrt(x)e^x K_0(x) increasing, sqrt(x)e^x K_1(x) decreasing (x>0) => K_0(x) <= sqrt(pi/2x)e^{-x},
#   K_1(x) <= K_1(x0) sqrt(x0/x) e^{x0-x} (x>=x0);  int_0^X x K_0 = 1 - X K_1(X);  int_0^X x K_1 <= X.
# Box enclosure of K_n(z), z in ball(zm, R): |K_n(zm)| + R sup_ball|K_n'|,  K_0' = -K_1, K_1' = -K_0 - K_1/z.
import sys, time, os, math
from flint import arb, acb, ctx
ctx.prec = 80
PI = arb.pi(); nu = arb(2)/65
def I(a, b): return arb(a).union(arb(b))
def up(x): return arb(x.upper())
def BK(n, z):
    """K_n(z) at raised precision (acb bessel_k loses all digits at prec 80 for |z|~30-60)"""
    old = ctx.prec; ctx.prec = 256
    try:
        rad = float(max(z.real.rad(), z.imag.rad()))*2
        zm = type(z)(z.mid()) if isinstance(z, acb) else arb(z.mid())
        v = zm.bessel_k(n, scaled=True)*(-zm).exp()
        if rad > 0:   # |K_n'| <= K_0(x)+K_1(x)/|z| <= 2K_1(x)(1+1/x), x = Re z - rad, and K_1(x)<=... use value bound
            xl = arb((z.real - rad).lower()); dk = 2*xl.bessel_k(1, scaled=True)*(-xl).exp()*(1 + 1/xl)
            v = v + (acb(arb(0, float(up(dk*rad*2))), arb(0, float(up(dk*rad*2)))) if isinstance(z, acb) else arb(0, float(up(dk*rad*2))))
    finally: ctx.prec = old
    assert v.is_finite(); return v
def Kbox(n, zc, R):
    """upper bound for sup |K_n| on the disc |z-zc|<=R (zc acb exact-ish), R arb"""
    # sup_disc |K_m| <= K_m(xmin), xmin = Re zc - R > 0 (|K_m(z)| <= K_m(Re z), K_m decreasing on (0,inf))
    xmin = arb((zc.real - R).lower()); zmin = arb((abs(zc) - R).lower())
    assert xmin > 0
    d = BK(1, xmin) if n == 0 else BK(0, xmin) + BK(1, xmin)/zmin
    return up(abs(BK(n, zc)) + R*up(d))
def Kball(n, zc, R):
    """complex ball containing K_n(z) for all |z-zc|<=R"""
    rad = Kbox(n, zc, R) - abs(BK(n, zc))
    m = BK(n, zc); e = float(up(rad))
    return m + acb(arb(0, e), arb(0, e))
def Wb(t): return ((1+t)*(1+2*t)).sqrt()

def run_N(Om):
    w = acb(1, 1)/arb(2).sqrt()  # e^{i pi/4}
    s0, S = 1e-3, 80.0
    grid = [s0]
    while grid[-1] < S: grid.append(min(S, grid[-1] + min(0.005, 0.01*grid[-1])))
    KC = {j: [Kbox(j, w*arb((a+b)/2), arb((b-a)/2)) for a, b in zip(grid[:-1], grid[1:])] for j in (0, 1)}
    def N(j, ell, p):
        tot = arb(0)
        # small s: |K_j(e^{i pi/4}s)| <= K_j(s/sqrt2); int_0^{s0} s K_j(s/sqrt2) ds = 2 int_0^{x0} x K_j
        x0 = arb(s0)/arb(2).sqrt()
        small = 2*(1 - x0*x0.bessel_k(1)) if j == 0 else 2*x0
        tot += small*Wb(ell*arb(s0))**p
        for K, a, b in zip(KC[j], grid[:-1], grid[1:]):
            tot += K*arb(b)*Wb(ell*arb(b))**p*(b-a)
        # tail s>S: K_j(s/sqrt2) <= C_j (S/s)^{1/2} e^{-(s-S)/sqrt2}, C_j = K_j bound at S; W_b(ell s)^p <= (1+2 ell s)^p
        xS = arb(S)/arb(2).sqrt(); C = xS.bessel_k(j) if j == 1 else (PI/(2*xS)).sqrt()*(-xS).exp()
        # int_S^inf s(1+2ell s)^p e^{-(s-S)/sqrt2} ds <= (S(1+2ell S)^p) * int e^{-(s-S)/(2sqrt2)} = S(1+2ellS)^p*2sqrt2
        # (valid: s(1+2ell s)^p e^{-(s-S)/(2sqrt2)} decreasing for s>=S since 1/S + 2p ell/(1+2ell S) < 1/(2sqrt2))
        tot += C*arb(S)*(1+2*ell*S)**p*2*arb(2).sqrt()
        return up(tot)
    print("unweighted N0,N1 <=", N(0, arb(1), 0), N(1, arb(1), 0))
    for k in [1, 2, 4, 26, 100]:
        ell = (nu/(k*arb(Om))).sqrt()
        print(f"k={k} ell={float(ell):.4f}", " ".join(f"{nm}<={N(j,ell,p).str(6, radius=False)}" for nm, j, p in
              [("N0W", 0, 1), ("N1W", 1, 1), ("N0W2", 0, 2), ("N1W2", 1, 2)]), flush=True)

def W2(X, Y):
    r = (X*X+Y*Y).sqrt(); return (1+r)*(1+r-X)

def run_OS(Om, k, rlo, rhi):
    lam = k*arb(Om)
    kap = acb(1/(4*nu*nu), lam/nu).sqrt(); rk = kap.real; g = rk - 1/(2*nu)
    ell = (nu/lam).sqrt()
    out = {nm: [arb(0), arb(0)] for nm in ("1", "W", "W2")}
    rho0 = float((ell*1e-3).upper())
    if rlo == 0:
        # small rho: g <= K_0(rk rho) e^{rho/2nu}/(2pi nu); |grad g| <= (K_0/(2nu) + |kap| K_1) e^{rho/2nu}/(2pi nu)
        # int over disc rho<rho0: 2pi int rho K(rk rho) drho = 2pi/rk^2 * int_0^{X} x K(x) dx, X = rk rho0
        X = rk*rho0; e0 = (arb(rho0)/(2*nu)).exp()/(2*PI*nu)
        m0 = 2*PI/rk**2*(1 - X*X.bessel_k(1)); m1 = 2*PI/rk**2*X
        wmax = W2(arb(-rho0), arb(0))
        for nm, wt in (("1", 1), ("W", wmax.sqrt()), ("W2", wmax)):
            out[nm][0] += e0*m0*wt*lam
            out[nm][1] += e0*(m0/(2*nu) + abs(kap)*m1)*wt*(nu*lam).sqrt()
        rlo = rho0
    L = float((arb(60)/g + 40*ell).upper())
    if len(sys.argv) > 6: L = float(sys.argv[6])   # optional earlier tail start (tail bound valid if g > (1.5+2)/L)
    assert float((g - arb(3.5)/L).lower()) > 0
    top = min(rhi, L)
    rg = [rlo]
    while rg[-1] < top: rg.append(min(top, rg[-1] + min(float(ell)*0.02, 0.02*rg[-1], 0.002)))
    for a, b in zip(rg[:-1], rg[1:]):
        rm = arb((a+b)/2); R = arb((b-a)/2); rb = I(a, b)
        K0c = Kball(0, kap*rm, abs(kap)*R); K1c = Kball(1, kap*rm, abs(kap)*R); K0 = up(abs(K0c))
        aa = float((arb(b)/(2*nu)).upper())
        th = [0.0]; T = 6/max(1.0, aa**0.5)
        while th[-1] < float(PI):
            st = min(0.05, 0.05/max(1.0, aa**0.5)) if th[-1] < T else 0.05
            th.append(min(float(PI.upper()), th[-1]+st))
        for t1, t2 in zip(th[:-1], th[1:]):
            tb = I(t1, t2); c = tb.cos(); s = tb.sin()
            E = (rb*c/(2*nu)).exp()/(2*PI*nu)
            Xb = rb*c; Yb = rb*s
            w2 = W2(Xb, Yb); w2b = W2(Xb, -Yb)
            w2 = up(w2).union(up(w2b))
            ga = K0c/(2*nu) - kap*K1c*c; gb = kap*K1c*s
            grad = (abs(ga)**2 + abs(gb)**2).sqrt()
            dA = arb(b)*(t2-t1)*(b-a)*2          # both half-planes (W2 enclosure covers +-y)
            for nm, wt in (("1", arb(1)), ("W", w2.sqrt()), ("W2", w2)):
                out[nm][0] += up(K0*E*wt*dA)*lam
                out[nm][1] += up(grad*E*wt*dA)*(nu*lam).sqrt()
    if rhi == float('inf'):
        # tail rho>L: g, |grad g| <= Kt e^{-g rho} rho^{-1/2}/(2pi nu) with Kt = sqrt(pi/(2rk)) * (1/(2nu) + |kap| * K1ratio)
        # theta-integral <= 2pi; W2 <= (1+rho)(1+2rho) <= 3 rho^2 (rho>=2)
        xL = rk*L; K1r = xL.bessel_k(1)*xL.sqrt()*xL.exp()     # sqrt(x)e^x K1(x) <= this for x>=xL
        c0 = (PI/(2*rk)).sqrt(); c1g = c0/(2*nu) + abs(kap)*K1r/rk.sqrt()
        for nm, m in (("1", 0), ("W", 1), ("W2", 2)):
            p = arb(1.5 + m)   # rho * rho^{-1/2} * (3rho^2)^{m/2}
            Lb = arb(L); tail = (arb(3)**(arb(m)/2))*(-g*Lb).exp()*Lb**p/(g - p/Lb)   # int_L^inf rho^p e^{-g rho}
            out[nm][0] += c0*tail/nu*lam
            out[nm][1] += c1g*tail/nu*(nu*lam).sqrt()
    print(f"OS Om={Om} k={k} rho[{rlo:.3g},{rhi}] L={L:.2f}:",
          {nm: (v[0].str(5, radius=False), v[1].str(5, radius=False)) for nm, v in out.items()}, flush=True)

def run_D(i0, i1):
    # sup over x0 in the fluid annulus 1<=|x0|<=R of the six D-integrals of 20 (int_inv_consts.py), z = x - x0.
    R = 100.0
    def Wx(X, Y):
        # 2026-09-28 (53_HOUSEKEEPING §1): the naive r - X loses all cancellation on wide cells (lower end < 0 -> sqrt NaN ->
        # the old max(1.0, nan) silently fell back to W >= 1).  Use r - X = Y^2/(r + X) when X > 0, and r - X >= 0 always.
        r = (X*X+Y*Y).sqrt()
        rmX = Y*Y/(r+X) if float(X.lower()) > 0 else r - X
        lo = max(0.0, float(rmX.lower())); hi = float(rmX.upper())
        rmX = arb(lo).union(arb(hi))
        return ((1+r)*(1+rmX)).sqrt()
    # x0 boxes in polar (r, theta) on upper half (y-symmetry)
    # x0-box grid.  Default (D_H unset) = the original 64 x 24 = 1536 boxes.  With env D_H = h the boxes have side <= ~h for
    # r > 2 (radial step min(0.08r, h), angular count max(24, ceil(pi r_hi / h))): needed far out, where the original boxes are
    # 4 x 13 wide and the enclosure is loose (53_HOUSEKEEPING §1).  Box index order: radial band major, then angle.
    H = float(os.environ.get("D_H", "0"))
    rs = [1.0]
    while rs[-1] < R:
        st = rs[-1]*0.08 if rs[-1] > 2 else 0.08
        if H > 0 and rs[-1] > 2: st = min(st, H)
        rs.append(min(R, rs[-1] + st))
    boxes = []
    for a, b in zip(rs[:-1], rs[1:]):
        nth = 24 if (H <= 0 or a <= 2) else max(24, int(math.ceil(float(PI.mid())*b/H)))
        ths = [i*PI.mid()/nth for i in range(nth+1)]
        boxes += [(a, b, c, d) for c, d in zip(ths[:-1], ths[1:])]
    if os.environ.get("D_COUNT"): print("boxes:", len(boxes)); return
    rho = [1e-3]
    RQ = float(os.environ.get("D_RHO", "1.03")); NPH = int(os.environ.get("D_NPHI", "256"))   # integration cells (defaults = original)
    while rho[-1] < 2*R+2: rho.append(min(2*R+2, rho[-1]*RQ if rho[-1] > 0.3 else rho[-1]+0.01))
    phis = [i*2*float(PI.mid())/NPH for i in range(NPH+1)]
    best = {}
    T = time.time()
    for bi in range(i0, min(i1, len(boxes))):
        ra, rb_, ta, tb = boxes[bi]
        rr = I(ra, rb_); tt = I(float(ta), float(tb))
        x0 = rr*tt.cos(); y0 = rr*tt.sin(); Wx0 = up(Wx(x0, y0))
        J = dict(J1=arb(0), J2=arb(0), J2b=arb(0))
        # rho < 1e-3: J1 piece <= (1e-3) * sup W^-2 <= 1e-3 (W >= 1); J2 pieces vanish (far = rho>1)
        J['J1'] += arb(1e-3)
        for a, b in zip(rho[:-1], rho[1:]):
            P = I(a, b)
            for p1, p2 in zip(phis[:-1], phis[1:]):
                ph = I(p1, p2); X = x0 + P*ph.cos(); Y = y0 + P*ph.sin(); r2 = X*X + Y*Y
                if r2.upper() < 1 or r2.lower() > R*R: continue
                w = Wx(X, Y); wlo = float(w.lower()); wl = arb(wlo if wlo == wlo and wlo > 1.0 else 1.0)   # NaN-safe (W >= 1)
                base = arb((b-a)*(p2-p1))/(2*PI)
                J['J1'] += up(base/wl**2)
                if b > 1:
                    J['J2'] += up(base/(wl*a)) ; J['J2b'] += up(base/(wl**2*a))
        vals = dict(J1=J['J1'], CBS=Wx0*J['J1'], J2=J['J2'], J2b=J['J2b'], IW=Wx0*J['J2b'], IW1=Wx0*J['J2'])
        if os.environ.get("D_VERBOSE"): print("box", bi, (ra, rb_, round(float(ta),4), round(float(tb),4)), " ".join(f"{kk}={float(v.upper()):.5g}" for kk, v in vals.items()), flush=True)
        for kk, v in vals.items():
            if float(v.upper()) > best.get(kk, (0,))[0]: best[kk] = (float(v.upper()), (ra, rb_, float(ta), float(tb)))
    print(f"D boxes {i0}..{min(i1,len(boxes))-1} of {len(boxes)} ({time.time()-T:.0f}s):")
    for kk, v in best.items(): print(" ", kk, "<=", round(v[0], 5), "x0-box", v[1])

if __name__ == "__main__":
    m = sys.argv[1]
    if m == "N": run_N(float(sys.argv[2]) if len(sys.argv) > 2 else 0.42)
    elif m == "OS": run_OS(float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]))
    elif m == "D": run_D(int(sys.argv[2]), int(sys.argv[3]))
