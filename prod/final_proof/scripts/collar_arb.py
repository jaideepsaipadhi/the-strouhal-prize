# 51 -- RIGOROUS (arb) version of 41: the M^1 (e1-Oseen) collar e-Hoelder constant E_H.
#
# KERNEL (51 §2).  G^O(z) = int_0^inf e^{-lam s} E(z - s e1, nu s) ds, lam = i k Om, E = Leray-projected heat kernel
#   (41 §1.1).  For fixed z != 0 the integrand is analytic in s on C \ {0} (E is entire in x, analytic in tau != 0).
#   CONTOUR: [0, s0] on the real axis, then the ray s0 + sigma e^{-i phi}, sigma >= 0 (Cauchy; the arcs vanish
#   because |e^{-lam s}| <= 1 and |grad^n E| = O(|s|^{-2}) in the sector, 51 Lemma 2.1).  On the ray
#   |e^{-lam s}| = e^{-k Om sigma sin phi}: no oscillatory tail, no IBP remainder.
#   Pieces (all rigorous):
#     [0, s_min]      : |grad^n E(x,tau)| <= C_n |x|^{-2-n}  (C_n = sup_y |y|^{2+n} |grad^n E(y,1)|, heat_consts)
#     [s_min, s0]     : Gauss-Legendre on geometric panels [a, 2a]; error <= 64 M rho^{-2n} L/(15(rho^2-1)),
#                       M = |f| on a complex box containing the Bernstein ellipse (arb/acb evaluation)
#     ray [0, sig1]   : same, uniform panels
#     ray [sig1, inf) : Re q >= -|z|(1-cos phi)/(2 nu) on the ray  =>  |F^(m)(q)|, |e^{-q}| <= e^{G}, G = r(1-cos phi)/(2nu);
#                       monomial majorant of every component (codegen MONO) x e^{-k Om sigma sin phi}, integrated exactly.
#   Output nu_n(z) = |k| ||grad^n G^O(z)||_Frobenius (full ordered tensor) as an arb UPPER bound; z may be a BALL
#   (cell enclosure: the value set over the whole cell).
# CELLS (51 §2.3).  On a polar cell [r0,r1]x[th0,th1]:  sup nu_j <= max_corners nu_j + (dr^2/8) S_{j+2}
#   + (dth^2/8)(r1^2 S_{j+2} + r1 S_{j+1}),  S_m = cell-ball enclosure of nu_m (bilinear interpolation, Peano form).
# SMALL r (51 §2.4).  r <= r_min: nu_j <= a_j r^{-j} (j = 1, 2), nu_0 <= A0 + B0 ln(1/r) (non-oscillatory bound from
#   min(C_n|x|^{-2-n}, D_n tau^{-1-n/2})).
# FUNCTIONAL / PATH LEMMA / AUX: see functional(), path_lemma(), aux() below.
#
# Usage (see 51 §6):
#   python3 collar_arb.py consts
#   python3 collar_arb.py kernel --k 26 --nr 120 --nth 36 --workers 120 --out K26.npz
#   python3 collar_arb.py functional --table K26.npz --workers 120
#   python3 collar_arb.py check --k 26              (single-point enclosure vs the float table of 41)
import sys, os, math, time, argparse, json
import numpy as np
from flint import arb, acb, ctx
PREC = 80
ctx.prec = PREC
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import collar_arb_gen as GEN
GEN._init()
NU = arb(2)/65
NUf = 2/65
OM = arb("0.42")
AL = arb(3)/4
PI = arb.pi()
NMAXT = len(GEN.TENS) - 1
TAYLOR_P = int(os.environ.get('TAYLOR_P', 3))
GMAX = 5.0          # cap on the ray growth exponent G = r(1-cos phi)/(2 nu)

def upf(x):
    f = float(arb(x).upper()); return math.nextafter(f, math.inf) if math.isfinite(f) else math.inf
def lof(x):
    f = float(arb(x).lower()); return math.nextafter(f, -math.inf) if math.isfinite(f) else -math.inf
def aball(lo, hi):
    """arb ball containing the float interval [lo, hi]"""
    lo = arb(lo); hi = arb(hi)
    return lo.union(hi)

# ------------------------------------------------------------------ F^(m)(q) = int_0^1 (-t)^m e^{-qt} dt
def Fm(q, M):
    """ball-robust wrapper: evaluate at the exact midpoint q0, then F^(m)(q) in F^(m)(q0) + (q - q0) * B_{m+1},
    B_p >= sup_{w in ball} |F^(p)(w)| = sup |int_0^1 t^p e^{-wt} dt| <= min(e^{max(0,-a)}/(p+1), p!/a^{p+1} if a > 0), a = inf Re w.
    (mean-value theorem along the segment [q0, q], contained in the ball.)"""
    isc = isinstance(q, acb)
    rad = (q.real.rad() + q.imag.rad()) if isc else q.rad()
    if rad == 0:
        return _Fm_pt(q, M)
    q0 = acb(q.real.mid(), q.imag.mid()) if isc else arb(q.mid())
    F0, _ = _Fm_pt(q0, M + 1)
    a = arb((q.real if isc else q).lower())
    dq = q - q0
    out = []
    for m in range(M + 1):
        p = m + 1
        b1 = (arb(0) if a >= 0 else -a).exp()/(p + 1)
        B = b1
        if a > 0:
            b2 = arb(p).fac()/a**(p + 1)
            if b2 < b1: B = b2
        Bu = arb(B.upper())
        e = abs(dq).upper()*Bu
        out.append(F0[m] + (acb(arb(0, e.upper()), arb(0, e.upper())) if isc else arb(0, e.upper())))
    EQ = (-q).exp()
    return out, EQ

def _Fm_pt(q, M):
    """[F^(0..M)(q)] and e^{-q} for acb (or arb) q, rigorous.  J_m = int_0^1 t^m e^{-qt} dt, F^(m) = (-1)^m J_m.
    |q| < 1/2: series for J_M (tail bound), then the stable BACKWARD recurrence J_{m-1} = (q J_m + e^{-q})/m.
    else     : forward recurrence J_0 = (1-e^{-q})/q, J_m = (m J_{m-1} - e^{-q})/q (ball arithmetic tracks growth)."""
    EQ = (-q).exp()
    aq = abs(q).upper()
    if aq < 0.5:
        N = 22
        term = q*0 + 1; S = term/(M + 1)
        for n in range(1, N + 1):
            term = term*(-q)/n
            S = S + term/(n + M + 1)
        err = arb(aq)**(N + 1)/arb(N + 1).gamma()*2         # |tail| <= |q|^{N+1}/(N+1)! /(1-|q|/(N+2)) <= 2x
        if isinstance(S, acb): S = S + acb(arb(0, err), arb(0, err))
        else: S = S + arb(0, err)
        J = [None]*(M + 1); J[M] = S
        for m in range(M, 0, -1):
            J[m - 1] = (q*J[m] + EQ)/m
    else:
        J = [(1 - EQ)/q]
        for m in range(1, M + 1):
            J.append((m*J[m - 1] - EQ)/q)
    return [J[m] if m % 2 == 0 else -J[m] for m in range(M + 1)], EQ

# ------------------------------------------------------------------ integrand
class Kernel:
    def __init__(self, k, om=OM):
        self.k = arb(k); self.kf = float(k)
        self.om = om; self.omf = float(om.mid())
        self.lam = acb(0, 1)*self.k*om          # i k Om
        self.kom = self.k*om
        self.kom_lo = arb(lof(self.kom))
        self.GL = {}
        self.consts = None

    def gl(self, n):
        if n not in self.GL:
            self.GL[n] = [arb.legendre_p_root(n, i, weight=True) for i in range(n)]
        return self.GL[n]

    def f(self, zx, zy, s, orders):
        """list over orders of [component values * e^{-lam s}] at complex s (acb), z = (zx, zy) arb (balls allowed).
        For a z-BALL the components are enclosed by the 2nd-order Taylor form in z (51 §2.3):
          c(z0 + D) in c(z0) + c_x(z0) Dx + c_y(z0) Dy + (1/2)[c_xx Dx^2 + 2 c_xy Dx Dy + c_yy Dy^2](ball),
        (Lagrange remainder along the segment, which lies in the ball); c_x, c_y, c_xx, ... are components of the
        order n+1, n+2 tensors (KEYS layout: index = ab*(n+1) + (n - nx)).  This removes the dependency blow-up of
        direct ball evaluation (x20-1000 at 1-15% cell widths)."""
        if zx.rad() > 0 or zy.rad() > 0:
            p = TAYLOR_P
            x0 = arb(zx.mid()); y0 = arb(zy.mid()); dx = zx - x0; dy = zy - y0
            pts = sorted({n + m for n in orders for m in range(p)})
            P = dict(zip(pts, self._f(x0, y0, s, pts)))
            bal = sorted({n + p for n in orders})
            P.update({('b', m): v for m, v in zip(bal, self._f(zx, zy, s, bal))})
            dxp = [arb(1)]; dyp = [arb(1)]
            for m in range(p):
                dxp.append(dxp[-1]*dx); dyp.append(dyp[-1]*dy)
            fac = [arb(math.factorial(m)) for m in range(p + 1)]
            out = []
            for n in orders:
                row = []
                for ab in range(3):
                    for i in range(n + 1):          # i = n - nx
                        v = None
                        for m in range(p + 1):
                            T = P[('b', n + m)] if m == p else P[n + m]
                            for j in range(m + 1):  # j y-derivatives, m - j x-derivatives
                                t = T[ab*(n + m + 1) + i + j]*dxp[m - j]*dyp[j]/(fac[m - j]*fac[j])
                                v = t if v is None else v + t
                        row.append(v)
                out.append(row)
            return out
        return self._f(zx, zy, s, orders)

    def _f(self, zx, zy, s, orders):
        X = zx - s; Yv = acb(zy); Tt = NU*s
        q = (X*X + Yv*Yv)/(4*Tt)
        F, EQ = Fm(q, max(orders) + 1)
        ph = (-self.lam*s).exp()
        return [[c*ph for c in GEN.TENS[n](X, Yv, Tt, F, EQ)] for n in orders]

    # ---- one panel: s = A + B*sigma, sigma in [sa, sb] (exact floats), Bernstein rho
    def panel(self, zx, zy, orders, A, B, sa, sb, rho, tol, depth=0):
        c = (arb(sa) + arb(sb))/2; L = (arb(sb) - arb(sa))/2
        rr = arb(rho); a1 = (rr + 1/rr)/2; b1 = (rr - 1/rr)/2
        sig_box = acb(arb(c.mid(), (L*a1).upper()), arb(0, (L*b1).upper()))
        Mv = self.f(zx, zy, A + B*sig_box, orders)
        Ms = [[abs(v).upper() for v in comps] for comps in Mv]
        fac = arb(64)/15/(rr*rr - 1)*L*abs(B)
        # nodes needed per component
        need = 1
        lr2 = 2*math.log(rho)
        for oi, comps in enumerate(Ms):
            for mval in comps:
                m = float(mval)*float((fac.upper()))
                if not math.isfinite(m): need = 10**9; break
                if m > tol[oi]:
                    need = max(need, int(math.ceil(math.log(m/tol[oi])/lr2)))
        if need > 40:
            if depth > 12:
                raise RuntimeError("panel refinement failed at %r" % ((sa, sb),))
            mid = 0.5*(sa + sb)
            r1 = self.panel(zx, zy, orders, A, B, sa, mid, rho, tol, depth + 1)
            r2 = self.panel(zx, zy, orders, A, B, mid, sb, rho, tol, depth + 1)
            return [[u + v for u, v in zip(p, q_)] for p, q_ in zip(r1, r2)]
        n = max(need, 2)
        acc = None
        for (xi, wi) in self.gl(n):
            vals = self.f(zx, zy, A + B*(c + L*xi), orders)
            if acc is None: acc = [[wi*v for v in comps] for comps in vals]
            else: acc = [[a_ + wi*v for a_, v in zip(ac, comps)] for ac, comps in zip(acc, vals)]
        out = []
        errf = fac/rr**(2*n)
        for oi, comps in enumerate(acc):
            row = []
            for ci, v in enumerate(comps):
                e = errf*Ms[oi][ci]
                row.append(v*L*B + acb(arb(0, e.upper()), arb(0, e.upper())))
            out.append(row)
        return out

    def box_sup(self, zx, zy, orders, A, B, sa, sb):
        """crude panel bound: |int| <= (sb-sa)|B| sup_box |f| (for negligible panels)"""
        c = (arb(sa) + arb(sb))/2; L = (arb(sb) - arb(sa))/2
        v = self.f(zx, zy, A + B*acb(arb(c.mid(), L.upper()), 0), orders)
        return [[acb(arb(0, (2*L*abs(B)*abs(x)).upper()), arb(0, (2*L*abs(B)*abs(x)).upper())) for x in comps] for comps in v]

    def tensor(self, zx, zy, rlo, rhi, orders, eps=1e-7, verbose=False):
        """rigorous enclosures of |k| grad^n G^O at z in (zx, zy) (arb balls), rlo <= |z| <= rhi.
        returns (list of component-lists, list of additive Frobenius slack per order)."""
        if self.consts is None: self.consts = heat_consts()
        C = self.consts['C']
        kom = float(self.kom.mid())
        rlo_f = float(rlo); rhi_f = float(rhi)
        # contour parameters (float choices; any choice is valid)
        s0 = min(1.0/kom, 0.5)
        best = None
        for ph in np.concatenate([np.geomspace(1e-3, 0.08, 30), np.linspace(0.08, 1.2, 57)]):
            if ph < 0.0801 and rhi_f*(1 - math.cos(ph))/(2*NUf) > GMAX: continue
            G = rhi_f*(1 - math.cos(ph))/(2*NUf)
            if G > GMAX and ph > 0.0801: continue      # keep e^{G} (cancellation on the ray) moderate
            sig1 = (G + 60.0)/(kom*math.sin(ph))
            cost = sig1*kom*math.cos(ph)/(2*math.pi) + sig1/2
            if best is None or cost < best[0]: best = (cost, ph, sig1, G)
        _, ph, sig1, G = best
        smin = max(1e-12*rlo_f*rlo_f/NUf, 1e-300)
        # tolerance scale per order: rough magnitude |grad^{n+2} Phi(r)|/|lam| + heat part
        tol = []
        for n in orders:
            mag = min(rhi_f**(-2 - n)/kom, rlo_f**(-n)/NUf*(1 if n else 1.0))
            tol.append(eps*mag*0.05)
        comps = None
        def add(res):
            nonlocal comps
            if comps is None: comps = res
            else: comps = [[u + v for u, v in zip(p, q_)] for p, q_ in zip(comps, res)]
        # real segment, geometric panels [a, 2a] from smin to s0
        a = smin; A0 = acb(0); B1 = acb(1)
        while a < s0:
            b = min(2*a, s0)
            add(self.panel(zx, zy, orders, A0, B1, a, b, 2.0, tol))
            a = b
        # ray
        e = acb(arb(ph).cos(), -arb(ph).sin())       # e^{-i phi}
        As = acb(s0)
        per = 2*math.pi/(kom*math.cos(ph))
        sa = 0.0; L0 = min(s0/2, per/2)
        while sa < sig1:
            L = min(max(L0, sa), per)        # geometric start, then one period per panel
            sb = min(sa + L, sig1)
            add(self.panel(zx, zy, orders, As, e, sa, sb, 2.5 if sa > 0 else 2.0, tol))
            sa = sb
        # tail sigma >= sig1 : monomial majorant
        tails = self.ray_tail(rhi, orders, s0, ph, sig1, G)
        # [0, smin]
        slack = []
        for oi, n in enumerate(orders):
            sm = arb(smin)*C[n]*(arb(rlo) - arb(smin))**(-2 - n)
            slack.append(sm*self.k)
        # scale by |k|, add tail as a per-component ball
        out = []
        for oi, row in enumerate(comps):
            out.append([self.k*(v + acb(arb(0, tails[oi][ci].upper()), arb(0, tails[oi][ci].upper()))) for ci, v in enumerate(row)])
        return out, slack

    def ray_tail(self, rhi, orders, s0, ph, sig1, G):
        """per component: UPPER bound of int_{sig1}^inf |f(s0 + sigma e^{-i phi})| d sigma (51 §2.2)"""
        r = arb(rhi); s0a = arb(s0); sg = arb(sig1)
        a = self.kom_lo*arb(ph).sin()
        eG = arb(G).exp()
        res = []
        for n in orders:
            row = []
            for mono in GEN.MONO[n]:
                tot = arb(0)
                for (cs, dx, dy, dt, w) in mono:
                    p = dx - dt
                    if not (a*sg > max(p, 0) + 1): raise RuntimeError("tail: a*sig1 too small")
                    B = eG if w < 0 else eG/(w + 1)
                    I = (1 + (r + s0a)/sg)**dx*sg**p*(-a*sg).exp()/(a - arb(max(p, 0))/sg)
                    tot += arb(cs.split('/')[0])/arb(cs.split('/')[1] if '/' in cs else 1)*r**dy*NU**(-dt)*B*I
                row.append(tot/PI)
            res.append(row)
        return res

    def nu(self, zx, zy, rlo, rhi, orders, eps=1e-7):
        """UPPER (and LOWER) bounds of nu_n = |k| ||grad^n G^O||_F  over the ball z"""
        comps, slack = self.tensor(zx, zy, rlo, rhi, orders, eps)
        up = []; lo = []
        for oi, n in enumerate(orders):
            s2u = arb(0); s2l = arb(0)
            for ci, v in enumerate(comps[oi]):
                m = GEN.MULT[n][ci]
                av = abs(v)
                s2u += m*arb(av.upper())**2
                l = av.lower()
                s2l += m*(arb(l)**2 if l > 0 else arb(0))
            up.append(upf(s2u.sqrt() + slack[oi]))
            lo.append(max(0.0, lof(s2l.sqrt() - slack[oi])))
        return up, lo

# ------------------------------------------------------------------ heat-kernel scaling constants
_HC = None
def heat_consts(nmax=None, rho_max=30.0, h=0.01, verbose=False):
    """C_n = sup_y |y|^{2+n} ||grad^n E(y,1)||_F,  D_n = sup_y ||grad^n E(y,1)||_F  (full ordered Frobenius), n <= nmax.
    [0, rho_max]: arb cells of width h (the Frobenius norm is rotation invariant: evaluate at (rho, 0)).
    [rho_max, inf): E = Hess(Newton) + Gaussian part; the Newton part gives the exact constant N_n = |y|^{2+n}||grad^{n+2}Phi||,
    the Gaussian part is e^{-rho^2/4} x (Laurent polynomial), each monomial rho^d e^{-rho^2/4} decreasing for rho^2 > 2d."""
    global _HC
    cache = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'collar_arb_consts.json')
    if _HC is not None: return _HC
    if nmax is None and os.path.exists(cache):
        d = json.load(open(cache))
        _HC = {'C': [arb(x) for x in d['C']], 'D': [arb(x) for x in d['D']], 'meta': d}
        return _HC
    nmax = NMAXT if nmax is None else nmax
    t0 = time.time()
    C = [arb(0)]*(nmax + 1); D = [arb(0)]*(nmax + 1)
    one = arb(1)
    nc = int(round(rho_max/h))
    for i in range(nc):
        ball = aball(i*h, (i + 1)*h)
        q = ball*ball/4
        F, EQ = Fm(q, nmax + 1)
        for n in range(nmax + 1):
            comps = GEN.TENS[n](ball, arb(0), one, F, EQ)
            s2 = arb(0)
            for ci, v in enumerate(comps):
                s2 += GEN.MULT[n][ci]*arb(abs(v).upper())**2
            fr = arb(s2.sqrt().upper())
            D[n] = arb(max(D[n].upper(), fr.upper()))
            cn = fr*arb((i + 1)*h)**(2 + n)
            C[n] = arb(max(C[n].upper(), cn.upper()))
    # tail rho >= rho_max via sympy decomposition
    import sympy as sp
    x, y, r = sp.symbols('x y r', positive=True)
    q = (x**2 + y**2)/4
    Newt = [-x/(2*sp.pi*(x**2 + y**2)), -y/(2*sp.pi*(x**2 + y**2))]
    Gau = [x*sp.exp(-q)/(2*sp.pi*(x**2 + y**2)), y*sp.exp(-q)/(2*sp.pi*(x**2 + y**2))]
    g = sp.exp(-q)/(4*sp.pi)
    V = [x, y]
    tails = {}
    for n in range(nmax + 1):
        Nn = 0; Gs = 0
        import itertools
        for a in range(2):
            for b in range(2):
                for idx in itertools.product(range(2), repeat=n):
                    eN = sp.diff(Newt[a], V[b]); eG = sp.diff(Gau[a], V[b]) + (g if a == b else 0)
                    for c_ in idx: eN = sp.diff(eN, V[c_]); eG = sp.diff(eG, V[c_])
                    vN = sp.simplify(eN.subs(y, 0).subs(x, 1))            # homogeneous of degree -(2+n)
                    Nn += vN**2
                    vG = sp.expand(sp.simplify(eG.subs(y, 0).subs(x, r)*sp.exp(r**2/4)*sp.pi))
                    # sum |coef| r^d  (Laurent polynomial in r)
                    P = sp.Poly(sp.expand(vG*r**40), r)
                    Gs += sum(abs(cf)*r**(m[0] - 40) for m, cf in P.terms())
        Nn = arb(str(sp.N(sp.sqrt(Nn), 30)))*arb("1.000000001")
        # Frobenius of the Gaussian part <= sum over ordered entries |entry| (crude), times rho^{2+n} e^{-rho^2/4}/pi
        R = arb(rho_max)
        GsR = arb(str(sp.N(Gs.subs(r, rho_max), 30)))*arb("1.000000001")
        maxdeg = 60
        assert rho_max**2 > 2*(maxdeg + 2 + n)
        gt = GsR*R**(2 + n)*(-R*R/4).exp()/PI
        C[n] = arb(max(C[n].upper(), (Nn + gt).upper()))
        D[n] = arb(max(D[n].upper(), (Nn/R**(2 + n) + gt/R**(2 + n)).upper()))
        tails[n] = (float(Nn.mid()), float(gt.upper()))
    d = {'C': [C[n].str(20, radius=False) if False else repr(upf(C[n])) for n in range(nmax + 1)],
         'D': [repr(upf(D[n])) for n in range(nmax + 1)], 'rho_max': rho_max, 'h': h,
         'newton_consts': {n: tails[n][0] for n in tails}, 'gauss_tail_at_rho_max': {n: tails[n][1] for n in tails},
         'time_s': time.time() - t0}
    json.dump(d, open(cache, 'w'), indent=1)
    _HC = {'C': [arb(x) for x in d['C']], 'D': [arb(x) for x in d['D']], 'meta': d}
    return _HC

# ------------------------------------------------------------------ small-r lemma
def small_r(k, rmin):
    """(51 §2.4) for 0 < r <= rmin:  nu_j <= a_j r^{-j} (j = 1, 2),  nu_0 <= A0 + B0 ln(1/r).  Returns dict of arb."""
    hc = heat_consts(); C, D = hc['C'], hc['D']
    k = arb(k); r = arb(rmin)
    out = {}
    for j in (1, 2):
        best = None
        for lb in np.linspace(-12, 2, 281):
            be = arb(10.0**lb)
            if not (be*r/NU < arb("0.5")): continue
            t1 = C[j]*((1 - be*r/NU)**(-1 - j) - 1)/(1 + j)/(be*r/NU)*be/NU     # (r^{-1-j}[..]) = r^{-j} * this
            t2 = 2*D[j]/j/NU*be**(-arb(j)/2)
            v = k*(t1 + t2)
            if best is None or v.upper() < best.upper(): best = v
        out['a%d' % j] = best
    # j = 0: nu0 <= k[ C0((r-sc)^{-1} - r^{-1}) + (D0/nu) ln(1/sc) + C0/(1-r) ], sc = beta r^2/nu
    best = None
    for lb in np.linspace(-12, 2, 281):
        be = arb(10.0**lb)
        if not (be*r/NU < arb("0.5")): continue
        # C0 [ (r(1-u))^{-1} - r^{-1} ] = C0 u/((1-u) r) with u = be r/nu  -> bounded by C0 be/(nu(1-u))
        A0 = k*(C[0]*be/NU/(1 - be*r/NU) + D[0]/NU*(NU/be).log() + C[0]/(1 - r))
        if best is None or A0.upper() < best.upper(): best = A0
    out['A0'] = best; out['B0'] = 2*k*D[0]/NU        # ln(1/sc) = ln(nu/be) + 2 ln(1/r)
    return out

# ------------------------------------------------------------------ table build: rigorous cell sups (51 §2.3)
def cell_sup(K, r0, r1, t0, t1, orders, eps, eta=0.3, depth=0, maxdepth=8, stats=None):
    """rigorous UPPER bound of sup over the polar cell [r0,r1]x[t0,t1] of nu_n, n in orders.
    Taylor-ball enclosure (Kernel.f, order TAYLOR_P: the remainder uses the (n+P)-th derivative tensor on the ball)
    on the cell; ADAPTIVE bisection (longer absolute side) until the ball bound is within (1+eta) of the cell-centre
    value, or maxdepth.  The max over the leaves is an upper bound whatever the stopping rule, because each leaf value
    is a rigorous enclosure of the sup over its sub-cell and the leaves cover the cell."""
    if stats is not None: stats[0] += 1
    rb = aball(r0, r1); tb = aball(t0, t1)
    try:
        up, _ = K.nu(rb*tb.cos(), rb*tb.sin(), r0, r1, orders, eps)
    except RuntimeError:
        up = [math.inf]*len(orders)
    if depth >= maxdepth: return up
    rc = 0.5*(r0 + r1); tc = 0.5*(t0 + t1)
    if all(math.isfinite(u) for u in up):
        cu, _ = K.nu(arb(rc)*arb(tc).cos(), arb(rc)*arb(tc).sin(), rc, rc, orders, eps)
        if all(u <= (1 + eta)*c for u, c in zip(up, cu)): return up
    if (r1 - r0) >= rc*(t1 - t0):
        a = cell_sup(K, r0, rc, t0, t1, orders, eps, eta, depth + 1, maxdepth, stats)
        b = cell_sup(K, rc, r1, t0, t1, orders, eps, eta, depth + 1, maxdepth, stats)
    else:
        a = cell_sup(K, r0, r1, t0, tc, orders, eps, eta, depth + 1, maxdepth, stats)
        b = cell_sup(K, r0, r1, tc, t1, orders, eps, eta, depth + 1, maxdepth, stats)
    m = [max(x, y) for x, y in zip(a, b)]
    return [min(x, y) for x, y in zip(m, up)]        # both are valid upper bounds

def _cell_job(args):
    k, r0, r1, t0, t1, eps, eta, maxdepth = args
    K = Kernel(k); st = [0]; t = time.time()
    up = cell_sup(K, r0, r1, t0, t1, [0, 1, 2], eps, eta, 0, maxdepth, st)
    return up, st[0], time.time() - t

def grid_edges(nr, nth, rmin, rmax):
    rg = np.geomspace(rmin, rmax, nr + 1); rg[0] = rmin; rg[-1] = rmax
    th = np.linspace(0, math.pi, nth + 1); th[-1] = math.pi
    return rg, th

def build_table(k, nr, nth, rmin, rmax, workers, eps, eta, maxdepth, out, cells=None):
    """U[j, i, l] >= sup_{cell (i,l)} nu_j, j = 0, 1, 2 (float, rounded up), cells = [rg_i, rg_{i+1}] x [th_l, th_{l+1}],
    th in [0, pi] (nu_j(z1, -z2) = nu_j(z1, z2): the e1-Oseen kernel commutes with z2 -> -z2).  cells: optional list of
    (i, l) to compute (sandbox subset); the others are left NaN."""
    rg, th = grid_edges(nr, nth, rmin, rmax)
    idx = [(i, l) for i in range(nr) for l in range(nth)] if cells is None else cells
    jobs = [(k, float(rg[i]), float(rg[i + 1]), float(th[l]), float(th[l + 1]), eps, eta, maxdepth) for (i, l) in idx]
    t0 = time.time()
    if workers > 1:
        from multiprocessing import Pool
        with Pool(workers) as P:
            res = P.map(_cell_job, jobs, chunksize=1)
    else:
        res = [_cell_job(j) for j in jobs]
    U = np.full((3, nr, nth), np.nan); NE = np.zeros((nr, nth), int); TT = np.zeros((nr, nth))
    for (i, l), (up, ne, tt) in zip(idx, res):
        U[:, i, l] = [math.nextafter(u, math.inf) for u in up]; NE[i, l] = ne; TT[i, l] = tt
    sr = small_r(k, rmin)
    np.savez(out, rg=rg, th=th, U=U, NE=NE, TT=TT, k=k, rmin=rmin, rmax=rmax, eps=eps, eta=eta, maxdepth=maxdepth,
             taylor_p=TAYLOR_P, a1=upf(sr['a1']), a2=upf(sr['a2']), A0=upf(sr['A0']), B0=upf(sr['B0']), time=time.time() - t0)
    print("table %s: %d cells, %d ball evaluations, %.0f s wall, %.0f s cpu" % (out, len(jobs), NE.sum(), time.time() - t0, TT.sum()), flush=True)
    return out

# ------------------------------------------------------------------ table queries (all float, rounded outward)
PAD = 1 + 1e-9          # relative pad on every float sum/product (>> n*u for n <= 1e7 summands)
EPSA = 1e-12            # absolute slack on computed angles / radii (numpy transcendental errors <= a few ulp)

class Table:
    def __init__(self, fn):
        d = np.load(fn)
        self.rg, self.th, self.U = d['rg'], d['th'], d['U']
        if np.isnan(self.U).any(): raise SystemExit("table %s incomplete (NaN cells)" % fn)
        self.k = float(d['k']); self.rmin = float(d['rmin']); self.rmax = float(d['rmax'])
        self.a1, self.a2, self.A0, self.B0 = float(d['a1']), float(d['a2']), float(d['A0']), float(d['B0'])
        self.nr, self.nth = self.U.shape[1:]
        # 2-D sparse tables for range max (levels in r and theta)
        self.sp = {}
        for j in range(3):
            lev = {}
            A = self.U[j]
            base = [A]
            kr = 1
            while (1 << kr) <= self.nr:
                p = base[-1]; h = 1 << (kr - 1)
                base.append(np.maximum(p[:-h], p[h:])); kr += 1
            for a, B in enumerate(base):
                row = [B]; kt = 1
                while (1 << kt) <= self.nth:
                    p = row[-1]; h = 1 << (kt - 1)
                    row.append(np.maximum(p[:, :-h], p[:, h:])); kt += 1
                lev[a] = row
            self.sp[j] = lev
        self.gmax = [float(self.U[j].max()) for j in range(3)]
        # suffix (r' >= r) direction-free maxima
        self.suf = [np.maximum.accumulate(self.U[j].max(1)[::-1])[::-1] for j in range(3)]

    def _rmax(self, j, i0, i1, l0, l1):
        """max of U[j] over cells i0..i1, l0..l1 (inclusive, arrays)"""
        ni = i1 - i0 + 1; nl = l1 - l0 + 1
        a = np.floor(np.log2(ni)).astype(int); b = np.floor(np.log2(nl)).astype(int)
        out = np.zeros(np.shape(i0))
        for aa in np.unique(a):
            for bb in np.unique(b):
                m = (a == aa) & (b == bb)
                if not m.any(): continue
                T = self.sp[j][aa][bb]
                I0, I1, L0, L1 = i0[m], i1[m] - (1 << aa) + 1, l0[m], l1[m] - (1 << bb) + 1
                out[m] = np.maximum.reduce([T[I0, L0], T[I0, L1], T[I1, L0], T[I1, L1]])
        return out

    def small(self, j, r):
        """proved small-r bound of nu_j at radius r <= rmin (51 §2.4); increasing as r decreases"""
        r = np.maximum(r, 1e-300)
        if j == 0: return (self.A0 + self.B0*np.log(1/r))*PAD
        return (self.a1/r if j == 1 else self.a2/r**2)*PAD

    def sup(self, j, ra, rb, ta, tb):
        """UPPER bound of sup nu_j over {ra <= |z| <= rb, kernel angle in [ta, tb] subset [0, pi]} (arrays).
        rb > rmax is not allowed (support convention, 51 §2.5).  ra < rmin: small-r lemma at ra (covers [ra, rmin])."""
        ra = np.maximum(np.asarray(ra, float)*(1 - 1e-12) - EPSA, 0); rb = np.asarray(rb, float)*(1 + 1e-12) + EPSA
        if np.any(rb > self.rmax*(1 + 1e-9) + 1e-9): raise ValueError("query beyond rmax")
        rb = np.minimum(rb, self.rmax)
        i0 = np.clip(np.searchsorted(self.rg, ra, side='right') - 1, 0, self.nr - 1)
        i1 = np.clip(np.searchsorted(self.rg, rb, side='left') - 1, 0, self.nr - 1)
        i1 = np.maximum(i1, i0)
        ta = np.clip(np.asarray(ta, float) - EPSA, 0, math.pi); tb = np.clip(np.asarray(tb, float) + EPSA, 0, math.pi)
        dth = self.th[1] - self.th[0]
        l0 = np.clip(np.floor(ta/dth).astype(int), 0, self.nth - 1); l1 = np.clip(np.ceil(tb/dth).astype(int) - 1, 0, self.nth - 1)
        l1 = np.maximum(l1, l0)
        v = self._rmax(j, i0, i1, l0, l1)
        sm = ra < self.rmin
        if np.any(sm): v = np.where(sm, np.maximum(v, self.small(j, np.where(sm, ra, self.rmin))), v)
        return v*PAD

    def sup_free(self, j, ra, rb):
        return self.sup(j, ra, rb, np.zeros_like(np.asarray(ra, float)), np.full(np.shape(ra), math.pi))

def fold(pa, pb):
    """kernel angle set {|wrap(p)| : p in [pa, pb]} subset [0, pi], as a hull [lo, hi] (arrays; pb - pa < 2 pi)"""
    pa = np.asarray(pa, float); pb = np.asarray(pb, float)
    s = np.floor((pa + math.pi)/(2*math.pi)); pa = pa - 2*math.pi*s; pb = pb - 2*math.pi*s      # pa in [-pi, pi)
    wide = (pb - pa) >= 2*math.pi - 1e-9
    has0 = (pa <= 0) & (pb >= 0) | (pb >= 2*math.pi)
    hasp = pb >= math.pi
    a1 = np.abs(pa); b1 = np.where(pb > math.pi, np.abs(pb - 2*math.pi), np.abs(pb))
    lo = np.where(has0, 0.0, np.minimum(a1, b1)); hi = np.where(hasp, math.pi, np.maximum(a1, b1))
    lo = np.where(wide, 0.0, lo); hi = np.where(wide, math.pi, hi)
    return lo, hi

def _cosrange(a, b):
    """[min, max] of cos on [a, b] (arrays, b - a < 2pi), exact up to rounding"""
    ca, cb = np.cos(a), np.cos(b)
    lo = np.minimum(ca, cb); hi = np.maximum(ca, cb)
    # interior critical points: 2 pi m (max 1), pi + 2 pi m (min -1)
    m0 = np.ceil(a/(2*math.pi)); hi = np.where(2*math.pi*m0 <= b, 1.0, hi)
    m1 = np.ceil((a - math.pi)/(2*math.pi)); lo = np.where(math.pi + 2*math.pi*m1 <= b, -1.0, lo)
    return lo - 1e-15, hi + 1e-15

def _sinrange(a, b):
    return _cosrange(a - math.pi/2, b - math.pi/2)

def _imul(a0, a1, b0, b1):
    c = [a0*b0, a0*b1, a1*b0, a1*b1]
    return np.minimum.reduce(c), np.maximum.reduce(c)

def _dist0(a, b):
    """distance of 0 to [a, b]"""
    return np.where(a > 0, a, np.where(b < 0, -b, 0.0))

# ------------------------------------------------------------------ the 31 §2.1 functional, rigorous (51 §3)
WB = lambda r: np.sqrt((1 + r)*(1 + 2*r))
GAIN = 1/math.sqrt(99)

class Functional:
    """Gamma_grad(t; beta) of 31 §2.1 / 41 §1.3 (half-plane model, wall normal at angle beta to the drift),
    restricted to |z| <= zcut, as an UPPER bound uniform over a t-box [ta, tb] and a beta-box [ba, bb]:
      Gamma <= sum_cells area * W_b(rho1) * gain_sup * min( A_sup / min(1, t'_lo),  2 mu2_sup * max(1, t'_hi) ),
      A = nu1(x-y) + nu1(x-y*),  mu2 = sup of nu2 over |z| in [ds_lo, |x-y*|_hi] (direction-free),
    over polar cells (rho, phi) about x, y = x + rho(cos phi, sin phi) (local frame, e_2 = inward normal),
    plus the inner disc rho < rho_s (analytic, 51 §3.2)."""
    def __init__(self, T, zcut=2.0, nphi=720, nrho=None):
        self.T = T; self.zcut = zcut
        rg = T.rg[T.rg < zcut]
        if nrho:     # optional refinement: split every kernel r-cell into nrho sub-cells (geometric)
            rg = np.unique(np.concatenate([np.geomspace(a, b, nrho + 1) for a, b in zip(rg[:-1], rg[1:])] + [rg[-1:]]))
        self.rho = np.concatenate([rg, [zcut]])
        self.phi = np.linspace(-math.pi, math.pi, nphi + 1)
        R0, P0 = np.meshgrid(self.rho[:-1], self.phi[:-1], indexing='ij'); R1, P1 = np.meshgrid(self.rho[1:], self.phi[1:], indexing='ij')
        self.R0, self.R1, self.P0, self.P1 = R0.ravel(), R1.ravel(), P0.ravel(), P1.ravel()
        self.area = (self.R1**2 - self.R0**2)/2*(self.P1 - self.P0)*PAD
        self.W = WB(self.R1)*PAD
        cl, ch = _cosrange(self.P0, self.P1); sl, sh = _sinrange(self.P0, self.P1)
        self.Xl, self.Xh = _imul(self.R0, self.R1, cl, ch)      # tau = rho cos phi
        self.Sl, self.Sh = _imul(self.R0, self.R1, sl, sh)      # rho sin phi
        # ds = dist(0, segment {(-tau, t - s') : |s'| <= t'}) >= hypot(|tau|, max(-rho sin phi, 0))  (t-independent)
        self.dsl = np.hypot(_dist0(self.Xl, self.Xh), np.maximum(-self.Sh, 0))*(1 - 1e-12)

    def gamma(self, ta, tb, ba, bb, inner=True):
        T = self.T
        tpl = ta + self.Sl; tph = tb + self.Sh                   # t' = t + rho sin phi
        ok = tph > 0
        # A: nu1 at x - y = -rho(cos phi, sin phi): kernel angle psi = phi + pi + beta - pi/2
        lo, hi = fold(self.P0 + ba + math.pi/2, self.P1 + bb + math.pi/2)
        A1 = T.sup(1, self.R0, self.R1, lo, hi)
        # reflected: x - y* = (-tau, 2t + rho sin phi) = (X, Y), Y >= t' > 0 on the domain
        Xl, Xh = -self.Xh, -self.Xl
        Yl = np.maximum(2*ta + self.Sl, 0); Yh = 2*tb + self.Sh
        zl = np.hypot(_dist0(Xl, Xh), Yl)*(1 - 1e-12); zh = np.hypot(np.maximum(np.abs(Xl), np.abs(Xh)), np.maximum(Yh, 0))*(1 + 1e-12)
        # angle range of the box in the closed upper half plane: extremes at corners (box not containing 0)
        cA = [np.arctan2(y, x) for x in (Xl, Xh) for y in (Yl, Yh)]
        al_, ah_ = np.minimum.reduce(cA), np.maximum.reduce(cA)
        cont0 = (Xl <= 0) & (Xh >= 0) & (Yl <= 0)
        al_ = np.where(cont0, 0.0, al_); ah_ = np.where(cont0, math.pi, ah_)
        lo2, hi2 = fold(al_ + ba - math.pi/2, ah_ + bb - math.pi/2)
        A2 = T.sup(1, zl, np.minimum(zh, T.rmax), lo2, hi2)
        A = (A1 + A2)*PAD
        # B: 2 t' mu2 / min(1, t') = 2 mu2 max(1, t'),  mu2 over |z| in [ds_lo, zh] (segment [x-y, x-y*])
        mu2 = T.sup_free(2, self.dsl, np.maximum(np.minimum(zh, T.rmax), self.dsl))
        Bv = 2*mu2*np.maximum(1, tph)*PAD
        Av = np.where(tpl > 0, A/np.minimum(1, np.where(tpl > 0, tpl, 1)), np.inf)
        g = np.where(tph <= 2, GAIN, 1.0)
        v = np.minimum(Av, Bv)*self.W*g*self.area
        tot = float(np.sum(np.where(ok, v, 0.0)))*PAD
        return tot + (self.inner(ta, tb) if inner else 0.0)

    def inner(self, ta, tb):
        """rho < rho_s = rg[0] (<= rmin): 51 §3.2.  I1: rho < rho_m = min(rho_s, ta/2); I2: ta/2 <= rho < rho_s."""
        T = self.T; rs = self.rho[0]; a1, a2 = T.a1, T.a2
        U1, U2 = T.gmax[1], T.gmax[2]
        W = WB(rs); g = GAIN if tb + rs <= 2 else 1.0
        tot = 0.0
        if ta > 0:
            rm = min(rs, ta/2)
            N1 = max(a1/ta, U1)                               # sup nu1 over |z| >= ta (|x-y*| >= t + t' >= ta)
            tot += 2*math.pi*(a1*rm + N1*rm*rm/2)*W*g/min(1.0, ta/2)
            if ta/2 < rs:
                L = math.log(2*rs/ta)
                mt = max(1.0, tb + rs)
                low = math.pi*2*(a2*L + U2*rs*rs/2)*mt        # lower half, B-branch, ds = rho
                upA = (math.pi/2)*math.sqrt(2)*(2*a1*L + U1*rs)   # phi in [pi/4, 3pi/4], A-branch, t' >= rho/sqrt2
                upB = (math.pi/2)*2*(2*a2*L + U2*rs*rs/2)*mt  # phi near 0, pi: B-branch, ds >= rho/sqrt2
                tot += (low + upA + upB)*W*g
            return tot*PAD
        raise ValueError("inner(ta = 0): use inner_log")

    def inner_log(self, tm):
        """for 0 < t <= tm <= rho_s: Gamma_in(t) <= c0 + c1 ln(tm/t)  (51 §3.2 with ta = t, tb = tm)"""
        T = self.T; rs = self.rho[0]; a1, a2 = T.a1, T.a2; U1, U2 = T.gmax[1], T.gmax[2]
        W = WB(rs); g = GAIN if tm + rs <= 2 else 1.0; mt = max(1.0, tm + rs)
        c0 = 2*math.pi*a1*(1 + 0.25)*W*g                      # I1 <= 2pi (a1 + N1 t/4), N1 <= a1/t (+U1 t/4 term)
        c0 += 2*math.pi*U1*tm/4*W*g
        Lc = math.log(2*rs/tm)
        B = (math.pi*2*a2*mt + (math.pi/2)*math.sqrt(2)*2*a1 + (math.pi/2)*2*2*a2*mt)*W*g
        c0 += B*Lc + (math.pi*2*U2*rs*rs/2*mt + (math.pi/2)*math.sqrt(2)*U1*rs + (math.pi/2)*2*U2*rs*rs/2*mt)*W*g
        return c0*PAD, B*PAD

def path_lemma(tb_edges, Gbox, A_log, B_log, alpha=0.75):
    """E_H >= sup_{0<delta<=1} (2 int_0^delta Ghat + delta Ghat(delta))/delta^alpha, rigorous (51 §3.3).
    tb_edges: t-box edges t_0 < t_1 < ... (t_0 = tm, last >= 3); Gbox[b] >= Gamma on [t_b, t_{b+1}];
    on (0, tm]: Gamma(t) <= A_log + B_log ln(tm/t).  Ghat = nonincreasing majorant on (0, 3]."""
    e = np.asarray(tb_edges, float); G = np.asarray(Gbox, float)
    Gh = np.maximum.accumulate(G[::-1])[::-1]                 # majorant of Ghat on box b
    tm = e[0]
    Ah = max(A_log, Gh[0])                                    # Ghat(t) <= Ah + B ln(tm/t) on (0, tm]
    Bl = B_log
    # (0, tm]: Q(delta) = delta^{1-a} (3 Ah + 2 B + 3 B ln(tm/delta))
    c = 3*Ah + 2*Bl
    Lstar = (3*Bl/(1 - alpha) - c)/(3*Bl) if Bl > 0 else -1.0   # stationary point of e^{-(1-a)L}(c + 3B L)
    L = max(Lstar, 0.0)
    q0 = (tm*math.exp(-L))**(1 - alpha)*(c + 3*Bl*L)
    best = (q0*PAD, tm*math.exp(-L))
    cum = tm*(Ah + Bl)                                        # int_0^tm (Ah + B ln(tm/t)) dt
    for b in range(len(G)):
        ta, tb = e[b], e[b + 1]
        if ta >= 1.0: break
        cum_b = cum + Gh[b]*(tb - ta)
        q = (2*cum_b + tb*Gh[b])/ta**alpha
        if q > best[0]: best = (q*PAD, ta)
        cum = cum_b
    return best

def tbox_edges(tm, ratio=1.1):
    """geometric t-box edges from tm to 3, with 1 an edge (delta <= 1 in the path lemma)"""
    e = [tm]
    while e[-1]*ratio < 3.0: e.append(e[-1]*ratio)
    return np.array(sorted(set(e + [1.0, 3.0])))

def _beta_job(args):
    fn, b0, b1, ratio, nphi, nrho, zcut = args
    T = Table(fn) if isinstance(fn, str) else fn
    F = Functional(T, zcut=zcut, nphi=nphi, nrho=nrho)
    tm = F.rho[0]; e = tbox_edges(tm, ratio)
    G0 = F.gamma(0.0, tm, b0, b1, inner=False)                # outer part, uniform in t in [0, tm]
    Gb = [F.gamma(ta, tb, b0, b1) for ta, tb in zip(e[:-1], e[1:])]
    return b0, b1, G0, Gb

def run_functional(fn, nbeta=24, ratio=1.1, nphi=720, nrho=None, C_cmp=1.078, workers=1, zcut=2.0, verbose=True):
    """sure-form circle E_H (51 §3.4):  max over beta-boxes of path_lemma(C_cmp * Gamma_{hp,|z|<=zcut} + T2);
    also the half-plane value (C = 1, T2 = 0, zcut as given) for comparison with 41."""
    T = Table(fn)
    F = Functional(T, zcut=zcut, nphi=8, nrho=nrho)
    tm = F.rho[0]; e = tbox_edges(tm, ratio)
    T2 = aux_T2(T); Alog, Blog = F.inner_log(tm)
    betas = np.linspace(0, 2*math.pi, nbeta + 1)
    jobs = [(fn, b0, b1, ratio, nphi, nrho, zcut) for b0, b1 in zip(betas[:-1], betas[1:])]
    t0 = time.time()
    if workers > 1:
        from multiprocessing import Pool
        with Pool(workers) as P: out = P.map(_beta_job, jobs, chunksize=1)
    else:
        out = [_beta_job(j) for j in jobs]
    res = []
    for b0, b1, G0, Gb in out:
        eh, dl = path_lemma(e, [C_cmp*g + T2 for g in Gb], C_cmp*(G0 + Alog) + T2, C_cmp*Blog)
        hp, dh = path_lemma(e, Gb, G0 + Alog, Blog)
        res.append(dict(b0=b0, b1=b1, EH_sure=eh, delta=dl, EH_hp=hp, G0=G0, Gb=Gb))
        if verbose:
            sel = [Gb[min(range(len(Gb)), key=lambda i: abs(math.log(e[i]/x)))] for x in (1e-4, 1e-2, 0.1, 1.0, 2.9)]
            print("beta [%5.1f,%5.1f] deg: E_H sure <= %8.2f (delta %.3g) | hp(|z|<=%g) <= %8.2f | Gamma(1e-4,1e-2,.1,1,3) <= %s" % (
                math.degrees(b0), math.degrees(b1), eh, dl, zcut, hp, ["%.1f" % x for x in sel]), flush=True)
    best = max(res, key=lambda r: r['EH_sure'])
    return dict(best=best, T2=T2, Alog=Alog, Blog=Blog, tm=tm, edges=e.tolist(), res=res, time=time.time() - t0)

def aux_T2(T, rin=2.0):
    """T2 >= int_{2 < |z| < rmax} (nu1_dir_env + mu1) W_b dz  (51 §3.4): ray envelopes (sup over r' >= r) of the cell
    sups, one-theta-cell dilation for the directional one, both halves of the circle."""
    U1 = T.U[1]
    E = np.maximum.accumulate(U1[::-1], axis=0)[::-1]
    D = E.copy(); D[:, 1:] = np.maximum(D[:, 1:], E[:, :-1]); D[:, :-1] = np.maximum(D[:, :-1], E[:, 1:])
    mu = D.max(1)
    r0 = T.rg[:-1]; r1 = T.rg[1:]
    m = r1 > rin
    rl = np.maximum(r0, rin)
    dth = np.diff(T.th)
    area = ((r1**2 - rl**2)/2)[:, None]*dth[None, :]
    v = 2*np.sum(((D + mu[:, None])*WB(r1)[:, None]*area)[m])
    return float(v)*PAD

def aux_esup(T):
    """e_sup >= int_{|z| < rmax} nu0 W_b dz  (cells + small-r disc)"""
    r0 = T.rg[:-1]; r1 = T.rg[1:]; dth = np.diff(T.th)
    area = ((r1**2 - r0**2)/2)[:, None]*dth[None, :]
    v = 2*np.sum(T.U[0]*WB(r1)[:, None]*area)
    rm = T.rmin
    v += 2*math.pi*WB(rm)*(max(T.A0, 0)*rm*rm/2 + T.B0*(rm*rm/2*math.log(1/rm) + rm*rm/4))
    return float(v)*PAD

# ------------------------------------------------------------------ CLI
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd')
    ap.add_argument('--k', type=float, default=26)
    ap.add_argument('--nr', type=int, default=120)
    ap.add_argument('--nth', type=int, default=36)
    ap.add_argument('--rmin', type=float, default=1e-5)
    ap.add_argument('--rmax', type=float, default=200.0)
    ap.add_argument('--eps', type=float, default=1e-6)
    ap.add_argument('--workers', type=int, default=1)
    ap.add_argument('--out', default='K.npz')
    ap.add_argument('--limit', default=None)
    A = ap.parse_args()
    if A.cmd == 'consts':
        global _HC
        t = time.time(); hc = heat_consts(nmax=NMAXT)
        print(json.dumps(hc['meta'], indent=1)); print("%.1fs" % (time.time() - t))
    elif A.cmd == 'kernel':
        lim = tuple(int(x) for x in A.limit.split(',')) if A.limit else None
        build_table(A.k, A.nr, A.nth, A.rmin, A.rmax, A.workers, A.eps, A.out, lim)
    elif A.cmd == 'point':
        K = Kernel(A.k)
        for (r, th) in [(1e-5, 0.0), (5.2e-4, 0.0), (0.027, 0.0), (0.195, 0.0), (1.406, 0.0), (10.14, 0.0), (60.0, 0.0), (0.195, math.pi/2), (0.195, math.pi)]:
            t = time.time()
            up, lo = K.nu(arb(r)*arb(th).cos(), arb(r)*arb(th).sin(), r, r, [0, 1, 2], A.eps)
            print("r=%.4g th=%.3f  nu0 [%.7g, %.7g]  nu1 [%.7g, %.7g]  nu2 [%.7g, %.7g]   %.2fs" % (r, th, lo[0], up[0], lo[1], up[1], lo[2], up[2], time.time() - t), flush=True)
    else:
        raise SystemExit("unknown command")

if __name__ == "__main__":
    main()
