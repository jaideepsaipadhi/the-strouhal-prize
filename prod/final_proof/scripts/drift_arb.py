#!/usr/bin/env python3
# 50 (part 2): COMPUTED-RIGOROUS version of the wall-drift constants of 40 / 45:
#   kernel constants Mg, M2, Lg, m0;  Lambda = sup_{k>=K}[G_A(T + N0) + Dir]  (40 §3, eta = 0);
#   P1*, qhat, D_fl (19 §3, via tail_gp2_arb.enclose);  M = Lambda D_fl/(1 - qhat);
#   the envelope chain f_n (45 §2, UNCAPPED per REFEREE N1: f_0 = G_W y e^{-b'y}, f_n = G_W y C f_{n-1}),
#   Slip(f_n), Xi(f_n), and the order-N bound (45 §1, near/far variant with the cut at t = Tcut):
#     dq_N <= M Xi(f_0^far) + sum_{n=1}^{N} [Slip(f_n^near)] + M Xi(f_N^near) + sum_{m=1}^{N} [Slip(f_m^far) + M Xi(f_m^far)]
# G_W, C_W (and G_A, C_A for Lambda; default = G_W, C_W) and 19's C0, G0, C_osc are INPUT parameters.
#
# Rigour (50 §3):
#  * Bessel data only through arb (python-flint): |K_v(kappa u)| on u-balls (acb), with the real majorant
#    K_v(u/sqrt2) (integral representation) as a fallback; heads [0,u0] and tails [U,inf) in closed form
#    (x K_1(x) <= 1, int_X^inf x K_0 = X K_1(X), int_X^inf x K_1 <= X K_2(X), int_X^inf x^2 K_1 = X^2 K_2(X)).
#  * Convolution C: every envelope is a STEP UPPER function on t-cells (t = s y). C f(x) for x in a target cell is
#    bounded by sum over (u, phi) cells of [upper kernel mass] x [max of f over the t-range the cell can reach],
#    the t-range from interval arithmetic of |z| = sqrt(r_x^2 + rho^2 + 2 r_x rho cos phi) (monotone pieces,
#    float with an absolute pad 1e-9(1+|t|) >> rounding). No quadrature rule, no interpolation.
#  * Elementary majorants (40's Dm, Dpm, psi, W) are evaluated in numpy at cell ENDPOINTS using their proved
#    monotonicity in y, s, n (50 §3.3); every float sum/product of non-negative terms is multiplied by
#    SAFE = 1 + 1e-9, which dominates the accumulated relative rounding (<= 1e-12 for the sizes used).
#  * n > L (Dir sup over l), n > N (Parseval tails), t > Tcut, u > U, y > Ymax and s > s_max are closed by
#    explicit majorants (50 §3.4); nothing is truncated.
#  * NOT covered (INDICATIVE, as in 45 R7): Slip/Xi are evaluated with all harmonics at K (s = s' = s_K).
# Usage: python3 drift_arb.py --K 287 --GW 2,3.95,5 --CW 1.4143 [--GA ..] [--CA ..] [--N 8] [--workers 2]
#        [--Tcut 200 --dt1 0.1 --dt2 1 --uratio 1.05 --nphi 180] [--smax-fac 20 --ns 12] [--float-check]
import sys, os, math, time, argparse, json
import numpy as np
np.seterr(divide='ignore', invalid='ignore', over='ignore')
from flint import arb, acb, ctx
ctx.prec = 96
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

INF = float('inf')
SAFE = 1.0 + 1e-9
NUa = arb(2)/65; NU = 2.0/65.0
SQa = arb(2).sqrt()/3; SQ = math.sqrt(2.0)/3.0          # b' = (sqrt2/3) s  (21 §3.4)
KAP = acb(arb(2).sqrt()/2, arb(2).sqrt()/2)             # e^{i pi/4}
BAL = 8.81881                                           # B_alpha (>= (pi/2)^{3/4}/(1-2^{-1/4}) = 8.818809...)

def up(x):
    if not x.is_finite(): raise ArithmeticError("non-finite enclosure")
    return math.nextafter(float(x.upper()), INF)
def lo(x):
    return math.nextafter(float(x.lower()), -INF)

# ------------------------------------------------------------------ Bessel on balls
def _kre(x, v):
    """K_v(x), x real arb > 0, retrying precision (arb occasionally returns wide balls)"""
    for pr in (96, 192, 384):
        old = ctx.prec; ctx.prec = pr
        try: r = x.bessel_k(v)
        finally: ctx.prec = old
        if r.is_finite() and r.rad() < 1e-8*abs(r.mid()): return r
    return r

def kabs_cell(a, b, v):
    """upper bound of |K_v(kappa u)| for u in [a,b], a > 0 (v = 0, 1):
    min( K_v(a/sqrt2)  [|K_v(z)| <= K_v(Re z), decreasing],
         |K_v(kappa m)| + h sup|d/du K_v(kappa u)| ),  m = midpoint, h = half-width,
    |K_0'| = |K_1|, |K_1'| = |K_0 + K_1/z| <= K_0(a/sqrt2) + K_1(a/sqrt2)/a."""
    A = arb(a); B = arb(b); m = (A + B)/2; h = (B - A)/2
    xr = A/arb(2).sqrt()
    k0r, k1r = _kre(xr, 0), _kre(xr, 1)
    best = up(k0r if v == 0 else k1r)
    der = k1r if v == 0 else k0r + k1r/A
    for pr in (96, 192):
        old = ctx.prec; ctx.prec = pr
        try:
            val = (KAP*m).bessel_k(v)
            if val.is_finite(): best = min(best, up(abs(val) + h*der))
        finally:
            ctx.prec = old
    return best

def fpp_cell(a, b):
    """upper of |K_0(kap u) + K_1(kap u)/(kap u)| on [a,b]: midpoint value + h * (K1r + (K0r + K1r/a)/a + K1r/a^2)"""
    A = arb(a); B = arb(b); m = (A + B)/2; h = (B - A)/2
    xr = A/arb(2).sqrt(); k0r, k1r = _kre(xr, 0), _kre(xr, 1)
    z = KAP*m
    val = z.bessel_k(0) + z.bessel_k(1)/z
    if not val.is_finite(): return INF
    return up(abs(val) + h*(k1r + (k0r + k1r/A)/A + k1r/(A*A)))

class Kern:
    """fine u-cells [u_i,u_{i+1}] on [u0, U]; per cell uppers of int u^j |K_v(kap u)| du, and the global constants"""
    def __init__(self, u0=1e-4, U=45.0, ratio=1.01):
        e = [u0]
        while e[-1] < U: e.append(min(U, e[-1]*ratio if e[-1] > 0.05 else e[-1] + max(e[-1]*(ratio - 1), 5e-4)))
        self.e = np.array(e); n = len(e) - 1
        self.W1 = np.zeros(n); self.W0 = np.zeros(n)
        M2 = 0.0; m0 = 0.0; Lg = 0.0
        for i in range(n):
            a, b = e[i], e[i + 1]
            k0 = kabs_cell(a, b, 0); k1 = kabs_cell(a, b, 1)
            h = (b - a)*SAFE
            i1 = (b*b - a*a)/2*SAFE; i2 = (b**3 - a**3)/3*SAFE        # int u, int u^2 over the cell
            self.W1[i] = i1*k1; self.W0[i] = i1*k0
            M2 += i2*k1; m0 += i2*k0
            fpp = min(k0 + k1/a, fpp_cell(a, b)); fp = k1/a     # |f''| = |K0(kap u) + K1(kap u)/(kap u)|, |f'/u| = |K1|/u
            Lg += i2*math.sqrt((fpp*fpp + fp*fp)/2)
        X0 = arb(u0)/arb(2).sqrt(); XU = arb(U)/arb(2).sqrt(); s2 = arb(2).sqrt()
        # heads on [0,u0] (real majorants at u/sqrt2)
        self.h1 = up(s2*arb(u0))                                   # int_0^u0 u K1(u/sqrt2) <= sqrt2 u0   (x K1(x) <= 1)
        self.h0 = up(2*(1 - X0*_kre(X0, 1)))                       # int_0^u0 u K0(u/sqrt2) = 2(1 - X K1(X))
        hM2 = up(s2*arb(u0)**2/2); hm0 = up(arb(u0))*self.h0
        hLg = hm0 + up(2*s2*arb(u0))                               # u^2 K0 + 2 u K1
        # tails on [U,inf)
        K1U, K2U = _kre(XU, 1), _kre(XU, 2)
        self.t1 = up(2*XU*K2U)                                     # int_U^inf u K1(u/sqrt2) <= 2 X K2(X)
        self.t0 = up(2*XU*K1U)                                     # int_U^inf u K0(u/sqrt2) = 2 X K1(X)
        tM2 = up(2*s2*XU*XU*K2U)                                   # int u^2 K1 = 2sqrt2 X^2 K2
        tm0 = tM2                                                  # K0 <= K1
        tLg = (tm0 + 2*self.t1)*SAFE
        self.Mg = (self.W1.sum() + self.h1 + self.t1)*SAFE
        self.Mp = (self.W0.sum() + self.h0 + self.t0)*SAFE
        self.M2 = (M2 + hM2 + tM2)*SAFE; self.m0 = (m0 + hm0 + tm0)*SAFE; self.Lg = (Lg + hLg + tLg)*SAFE
        self.U = U; self.u0 = u0

    def geo_cells(self, ratio):
        """coarse geometry cells (sums of fine cells) incl. the head cell [0,u0]; returns edges, W1, W0"""
        E = [0.0, self.e[0]]; W1 = [self.h1]; W0 = [self.h0]
        i = 0; n = len(self.W1)
        while i < n:
            j = i; a = self.e[i]
            while j < n and (self.e[j + 1] <= a*ratio or j == i): j += 1
            E.append(self.e[j]); W1.append(self.W1[i:j].sum()*SAFE); W0.append(self.W0[i:j].sum()*SAFE)
            i = j
        return np.array(E), np.array(W1), np.array(W0)

    def tailmass1(self, d, E, W1):
        """upper for int_{u>=d} u|K1(kap u)| du (d >= 0)"""
        if d >= self.U:
            X = arb(d)/arb(2).sqrt(); return up(2*X*_kre(X, 1 + 1))
        i = max(0, int(np.searchsorted(E, d, 'right')) - 1)
        return (W1[i:].sum() + self.t1)*SAFE

# ------------------------------------------------------------------ 40's elementary majorants (numpy, cell endpoints)
def Qn(n, s, y):
    """40's Q_n (increasing in y and s, decreasing in n); log1p form (no cancellation)"""
    a, b = n - 1.0, SQ*s
    out = s*s*(y/b - (a/b**2)*np.log1p(b*y/(a + b)))
    out = np.where(n == 1, s*s*y/b, out)
    return np.maximum(out, 0.0)

def cell_term(l, s, ya, yb):
    """upper of r Dpm_l + l Dm_l over y in [ya,yb] (40's majorants; monotone pieces at endpoints)"""
    ra, rb = 1 + ya, 1 + yb
    Dm = ra**(-l)*np.minimum(2.0, Qn(l, s, yb))
    g = np.minimum(np.exp(-SQ*s*ya), ra**(-l))
    rho = (l - 1) + SQ*s*ra
    Dpm = l/ra*Dm + g*s*s*rb/rho
    return (rb*Dpm + l*Dm)*SAFE

def supx(x, L0, j):
    """sup_{l>=L0} l^j x^l, 0 <= x < 1"""
    if x <= 0: return 0.0
    if x >= 1: return INF
    lx = -math.log(x)
    ls = j/lx
    v = L0**j*x**L0 if L0 >= ls else (ls**j)*math.exp(-j)
    return v*SAFE

def dir_tail_cell(s, ya, yb, L0):
    """upper of sup_{l>=L0} (s+2l+2)(r Dpm_l + l Dm_l) over the cell (50 §3.4; L0 >= 2)"""
    ra, rb = 1 + ya, 1 + yb; b = SQ*s; x = 1/ra
    c1 = max((s + 2*L0 + 2)/(L0 - 1 + b*ra), 2.0)            # >= (s+2l+2)/(l-1+b ra), l >= L0
    c1b = max((s + 2*L0 + 2)/(L0 - 1 + b), 2.0)
    # part A: (s+2l+2) l (rb/ra + 1) (1+y)^{-l} min(2, s^2 y(2+y)/(2(l-1+b)))
    fa = (rb/ra + 1)*s*s*(2 + yb)/2
    A1 = fa*c1b*(L0/(L0 - 1.0))                                       # via y(1+y)^{-l} <= 1/(l-1)
    A2 = fa*yb*((s + 2)*supx(x, L0, 0) + 2*supx(x, L0, 1)) if x < 1 else INF   # via y(1+y)^{-l} <= yb x^l
    A3 = (rb/ra + 1)*2*((s + 2)*supx(x, L0, 1) + 2*supx(x, L0, 2)) if x < 1 else INF  # min(2,.) <= 2
    A = min(A1, A2, A3)
    # part B: (s+2l+2) rb * g * s^2 rb/(l-1+b ra),  g <= min(e^{-b' ya}, x^l)
    B1 = rb*rb*s*s*math.exp(-SQ*s*ya)*c1
    B2 = rb*rb*s*s*((s + 2)*supx(x, L0, 0) + 2*supx(x, L0, 1))/(L0 - 1 + b*ra) if x < 1 else INF
    return A + min(B1, B2)

# ------------------------------------------------------------------ convolution geometry
class Conv:
    def __init__(self, s, Tedges, K, uratio, nphi, targets):
        """targets: list of (ta, tb) t-intervals.  Stores per target the index ranges into the t-cells."""
        self.s = s; self.T = Tedges; self.NC = len(Tedges) - 1
        E, W1, W0 = K.geo_cells(uratio)
        self.E, self.W1, self.W0 = E, W1, W0
        ph = np.linspace(0, math.pi, nphi + 1)
        ca = np.cos(ph[1:]) - 1e-15; cb = np.cos(ph[:-1]) + 1e-15      # cos range on [ph_j, ph_{j+1}]
        dph = 2*(ph[1:] - ph[:-1])*SAFE                                # phi and -phi
        ua, ub = E[:-1], E[1:]
        self.wg = (np.outer(W1, dph)/(2*math.pi*NU*s)*SAFE).ravel()   # |grad G_lam| mass: s/(2pi nu) |K1(kap s rho)| rho drho dphi
        self.wp = (np.outer(W0, dph)/(2*math.pi*NU*s*s)*SAFE).ravel() # |G_lam| mass
        self.tailg = K.t1/(NU*s)*SAFE; self.tailp = K.t0/(NU*s*s)*SAFE
        RA = (ua/s)[:, None]; RB = (ub/s)[:, None]
        CA = ca[None, :]; CB = cb[None, :]
        self.ranges = []
        for (ta, tb) in targets:
            xa, xb = 1 + ta/s, 1 + tb/s
            p_lo = np.where(CA < 0, xb*RB*CA, xa*RA*CA)
            p_hi = np.where(CB > 0, xb*RB*CB, xa*RA*CB)
            R2lo = xa*xa + RA*RA + 2*p_lo
            R2hi = xb*xb + RB*RB + 2*p_hi
            tlo = (s*(np.sqrt(np.maximum(R2lo, 0)) - 1)).ravel(); thi = (s*(np.sqrt(R2hi) - 1)).ravel()
            tlo -= 1e-9*(1 + np.abs(tlo)); thi += 1e-9*(1 + np.abs(thi))
            ilo = np.searchsorted(Tedges, tlo, 'right') - 1
            ihi = np.searchsorted(Tedges, thi, 'left') - 1
            ilo = np.clip(ilo, 0, self.NC - 1); ihi = np.minimum(ihi, self.NC - 1)
            empty = (thi < 0) | (tlo >= Tedges[-1]) | (ihi < ilo)
            ilo = np.where(empty, -1, ilo); ihi = np.where(empty, -1, ihi)
            self.ranges.append((ilo.astype(np.int32), ihi.astype(np.int32)))

    @staticmethod
    def _sparse(f):
        st = [f]; k = 1
        while (1 << k) <= len(f):
            p = st[-1]; h = 1 << (k - 1)
            st.append(np.maximum(p[:-h], p[h:]))
            k += 1
        return st

    def apply(self, f, kern='g', which=None):
        """upper of C f on every target (or the listed ones); f = step upper on the t-cells (>= 0), 0 beyond"""
        st = self._sparse(f)
        fmax = float(f.max())
        w = self.wg if kern == 'g' else self.wp
        tail = (self.tailg if kern == 'g' else self.tailp)*fmax
        out = []
        idx = range(len(self.ranges)) if which is None else which
        for t in idx:
            ilo, ihi = self.ranges[t]
            ok = ilo >= 0
            a = np.where(ok, ilo, 0); b = np.where(ok, ihi, 0)
            ln = b - a + 1
            k = np.floor(np.log2(ln)).astype(np.int64)
            v = np.zeros(len(a))
            for kk in np.unique(k[ok]):
                m = ok & (k == kk)
                arr = st[kk]
                v[m] = np.maximum(arr[a[m]], arr[b[m] - (1 << kk) + 1])
            out.append((float(w @ v) + tail)*SAFE)
        return np.array(out)

# ------------------------------------------------------------------ the s-dependent pieces
def Wfun(y): return np.sqrt((2 + y)*(3 + 2*y))

class Setup:
    def __init__(self, K, Om, A, Kn):
        self.K = K; self.Om = Om
        s = math.sqrt(K*Om/NU); self.s = s*(1 + 1e-12)      # s_K (upper; only enters grids and monotone majorants)
        self.slo = s*(1 - 1e-12)
        T1 = np.arange(0, 40 + 1e-9, A.dt1); T2 = np.arange(40 + A.dt2, A.Tcut + 1e-9, A.dt2)
        T = np.concatenate([[0.0, 1e-6], T1[1:], T2])
        self.T = T; self.NC = len(T) - 1
        self.ya = T[:-1]/s; self.yb = T[1:]/s; self.dy = (T[1:] - T[:-1])/self.slo*SAFE
        targets = [(0.0, 0.0)] + list(zip(T[:-1], T[1:]))
        t0 = time.time()
        self.C = Conv(s, T, Kn, A.uratio, A.nphi, targets)
        self.tbuild = time.time() - t0
        self.Kn = Kn
        # Dir matrix l = 1..L  and tail l > L
        L = int(8*s) + 400
        ls = np.arange(1, L + 1, dtype=float)[:, None]
        term = cell_term(ls, s, self.ya[None, :], self.yb[None, :])
        self.Dmat = (s + 2*ls + 2)/(NU*self.slo**2)*term*self.dy[None, :]*SAFE
        self.Dtail = np.array([dir_tail_cell(s, a, b, L + 1) for a, b in zip(self.ya, self.yb)])/(NU*self.slo**2)*self.dy*SAFE
        self.L = L

    def slip_near(self, f):
        v = self.C.apply(f, 'g', which=[0])[0]                 # trace: C f at the wall point
        a0 = (self.s + 2)*self.C.apply(f, 'p', which=[0])[0]
        dl = self.Dmat @ f; dt = float(self.Dtail @ f)
        dmax = max(float(dl.max()), dt)
        return max(v + dmax, a0)*SAFE, v, dmax, int(np.argmax(dl)) + 1, a0

    def xi_near(self, f):
        return float(np.max(Wfun(self.yb)*f))/math.sqrt(self.K)*SAFE

    def far(self, fprev, G, Mc):
        """far piece f^far = G y C(fprev) on t > Tcut (fprev = near step function on the cells).
        Returns (Slip(f^far), Xi(f^far)) upper bounds."""
        s, Kn, E, W1 = self.s, self.Kn, self.C.E, self.C.W1
        Tc = self.T[-1]
        suf = np.maximum.accumulate(fprev[::-1])[::-1]          # suf[c] = max_{c'>=c} fprev
        fmax = float(fprev.max())
        def e_at(ta):                                           # upper of C fprev on [ta, ...], ta >= Tc
            tot = 0.0
            for i in range(len(W1)):
                tau = ta - E[i + 1]                            # sources have t_z >= t - u > ta - u_{i+1}
                c = int(np.searchsorted(self.T, tau, 'right')) - 1
                c = max(c, 0)
                if c >= self.NC: continue
                tot += W1[i]*suf[c]
            if ta - Kn.U < Tc: tot += Kn.t1*fmax
            return tot/(NU*s)*SAFE
        edges = np.arange(Tc, Tc + Kn.U + 1e-9, 1.0)
        phib = []; xs = []
        for a, b in zip(edges[:-1], edges[1:]):
            e = e_at(a); yb = b/self.slo
            phib.append(G*yb*e); xs.append(float(Wfun(yb))*G*yb*e)
        # beyond Tinf = Tc + U: phi(t) <= G y fmax (1/(nu s)) 2 X K2(X), X = (t - Tc)/sqrt2, log-decreasing (50 §3.4)
        Tinf = edges[-1]; X = (Tinf - Tc)/math.sqrt(2)
        c_inf = up(2*arb(X)*_kre(arb(X), 2))*fmax/(NU*s)
        yI = Tinf/self.slo
        hI = float(Wfun(yI))*G*yI*c_inf
        rate = (1/math.sqrt(2))*X/(X + 2) - 1/Tinf - 0.6/self.slo
        assert rate > 0.1
        xi = max(max(xs), hI)/math.sqrt(self.K)*SAFE
        supphi = max(max(phib), G*yI*c_inf)
        intphi = (sum(phib)*1.0/self.slo + (G*yI*c_inf)/rate/self.slo)*SAFE     # int phi dy
        # Slip(far)
        tr = supphi*Kn.tailmass1(Tc, E, W1)/(NU*s)
        Wp_tail = (self.C.W0[int(np.searchsorted(E, Tc, 'right')) - 1:].sum() + Kn.t0) if Tc < Kn.U else Kn.t0
        a0 = (s + 2)*supphi*Wp_tail/(NU*s*s)
        rc = 1 + Tc/self.slo
        # sup_{l>=1} (s+2l+2) rc^{1-l} (4l + s/SQ): the ratio term(l+1)/term(l) is decreasing in l, so the max is
        # attained before the first l0 with ratio < 1
        ls = np.arange(1, 20000, dtype=float)
        ratio = (s + 2*ls + 4)*(4*ls + 4 + s/SQ)/((s + 2*ls + 2)*(4*ls + s/SQ))/rc
        l0 = int(np.argmax(ratio < 1))
        assert ratio[l0] < 1
        dd = np.exp(np.log(s + 2*ls[:l0 + 1] + 2) + (1 - ls[:l0 + 1])*math.log(rc) + np.log(4*ls[:l0 + 1] + s/SQ))
        Dstar = float(dd.max())*SAFE
        dirf = Dstar*intphi/(NU*self.slo**2)
        return max(tr + dirf, a0)*SAFE, xi

# ------------------------------------------------------------------ Lambda (40 §3, eta = 0), sup over s >= s_K
def lam_interval(sa, sb, Kn, GA, CA, ny=1600, Ymax=3000.0):
    """upper of G_A(T + N0) + Dir for all s in [sa, sb] (sb may be inf: s-free majorants, 50 §3.5)"""
    A = Kn.M2/(NU*sa*sa); B = Kn.Lg/(NU*sa)
    T = min(math.sqrt(2*math.pi*A*B), BAL*(2*A)**0.25*B**0.75)
    N0 = (sa + 2)*Kn.m0/(NU*sa**3)
    y = np.concatenate([[0.0], np.geomspace(1e-7, 1e-2, 300), np.geomspace(1e-2, Ymax, ny)[1:]])
    ya, yb = y[:-1], y[1:]; ra, rb = 1 + ya, 1 + yb
    sinf = not math.isfinite(sb)
    s_top = sa if sinf else sb
    N = int(8*s_top) + 400
    St = np.zeros(len(ya)); Sr = np.zeros(len(ya))
    for n0 in range(1, N + 1, 100):
        n = np.arange(n0, min(n0 + 100, N + 1), dtype=float)[:, None]
        if sinf:
            # s-free majorants for s >= sa
            c_th = np.minimum(2*(sa + 2*n + 2)/sa**2 * (ra[None, :]**(-n)),
                              np.maximum((sa + 2*n + 2)/(n - 1 + SQ*sa), 1/SQ)*yb*(2 + yb)/2*ra[None, :]**(-n))
            wth = n*c_th/NU
            # r Dpm <= n Dm + rb * g * s^2 rb/(n-1+SQ s ra); (s+2n+2)/s^2 <= (sa+2n+2)/sa^2
            # g s^2/(n-1+SQ s ra) <= min(x^n s/(SQ ra), e^{-SQ s ya} s/(SQ ra)); sup_{s>=sa} s e^{-SQ s ya}
            cfac = np.maximum((sa + 2*n + 2)/(n - 1 + SQ*sa*ra[None, :]), 1/(SQ*ra[None, :]))
            gmin = np.minimum(np.exp(-SQ*sa*ya)[None, :], ra[None, :]**(-n))
            wr = (rb/ra)[None, :]*wth + cfac*rb*rb*gmin/NU
        else:
            Rn = (sb + 2*n + 2)/sa**2                       # |R_n|/s^2 upper on the interval
            Dm = ra[None, :]**(-n)*np.minimum(2.0, Qn(n, sb, yb[None, :]))
            g = np.minimum(np.exp(-SQ*sa*ya)[None, :], ra[None, :]**(-n))
            rho = (n - 1) + SQ*sa*ra[None, :]
            Dpm = n/ra[None, :]*Dm + g*sb*sb*rb[None, :]/rho
            wth = Rn*n*Dm/NU
            wr = Rn*rb[None, :]*Dpm/NU
        St += np.sum(wth**2, axis=0); Sr += np.sum(wr**2, axis=0)
    # tail n > N (N >= s + 2 for every s in the interval; for sinf the (sa+2n+2) <= 3n form is used)
    x = 1/ra; q2 = x*x; NN = float(N)
    def tsum(j):     # sum_{n>N} n^{2j} q2^n, j = 0, 1, 2  (closed forms via derivative of geometric series)
        z = q2; a0 = z**(NN + 1)/(1 - z)
        if j == 0: return a0
        a1 = z**(NN + 1)*((NN + 1) - NN*z)/(1 - z)**2
        if j == 1:
            return z**(NN + 1)*((NN + 1)**2 - (2*NN*NN + 2*NN - 1)*z + NN*NN*z*z)/(1 - z)**3
        # sum n^4 z^n <= (N+1)^2 sum n^2 z^n (n/(N+1))^2 ... bound: n^4 z^n with ratio test
        r = ((NN + 2)/(NN + 1))**4*z
        with np.errstate(divide='ignore', invalid='ignore'):
            return np.where(r < 1, (NN + 1)**4*z**(NN + 1)/np.where(r < 1, 1 - r, 1.0), INF)
    cN = (NN + 1)/NN
    # w^th_n <= q^n min(6 n^2/(nu s^2), (3 cN/2) n y(2+y)/nu)  -> squares
    s_min = sa
    th1 = 36/(NU*s_min**2)**2*tsum(2)
    th2 = (1.5*cN*yb*(2 + yb)/NU)**2*tsum(1)
    tth = np.sqrt(np.minimum(th1, th2))
    trr = 3*rb*rb*cN/NU*np.sqrt(tsum(0))
    wt = np.sqrt(2*St) + math.sqrt(2)*tth
    wr = np.sqrt(2*Sr) + math.sqrt(2)*((rb/ra)*tth + trr)
    psi = ((1 + ra)*np.sqrt(1 + 2*ra))**-0.5
    capv = np.minimum(GA*yb, CA)
    integ = (yb - ya)*(wt + wr)*capv*psi
    # first cell [0, y1]: all-n closed form (50 §3.5): ||w|| <= C y^{-1/2}, int_0^y1 C y^{-1/2} G_A y psi(1) dy
    y1 = yb[0]; bq = SQ*sa; shi_ = sa if sinf else sb
    mu = max(1.0, (shi_ + 4)/(2*bq)); lam_ = max((shi_ + 4)/bq, 2.0)
    Cth = math.sqrt(2)*mu*(2 + y1)/NU*(1 + y1)**3/2
    Cr = math.sqrt(2)*lam_*(1 + y1)**2/NU*(1 + y1)/math.sqrt(2)
    integ[0] = (Cth*(1 + (1 + y1)) + Cr)*GA*(2/3)*y1**1.5*psi[0]
    D = float(np.sum(integ))
    # y > Ymax (r >= R): Dm <= 2 r^{-n}; r Dpm <= 2n r^{-n} + r g s/SQ, g <= sqrt(e^{-SQ s y} r^{-n});
    # ||w||_2 <= sqrt2 ||w||_1.  With c(n) >= (s+2n+2)/s^2 and c'(n) >= (s+2n+2)/s (all s in the interval):
    #   ||w^th|| + ||w^r|| <= sqrt2/nu [ sum c(n) 4n r^{-n} + (r/SQ) e^{-SQ s_lo y/2} sum c'(n) r^{-n/2} ]
    R = 1 + Ymax
    shi = sa if sinf else sb
    def P(z, a, b):     # sum_{n>=1} (a + b n) n^j z^n  for j = 1 -> a S1 + b S2 ; returns (sum (a+bn) z^n, sum (a+bn) n z^n)
        S0 = z/(1 - z); S1 = z/(1 - z)**2; S2 = z*(1 + z)/(1 - z)**3
        return a*S0 + b*S1, a*S1 + b*S2
    ca, cb = (shi + 2)/sa**2, 2/sa**2
    _, first = P(1/R, ca, cb)                           # sum c(n) n R^{-n}
    C1 = 4*first*R                                      # r * sum c(n) 4 n r^{-n} is decreasing in r: <= C1 for r >= R
    cpa, cpb = (1 + 2/sa) if sinf else (shi + 2)/sa, 2/sa
    sec, _ = P(R**-0.5, cpa, cpb)
    E2 = (R/SQ)*math.exp(-SQ*sa*Ymax/2)*sec             # r e^{-SQ s y/2}: decreasing for y >= Ymax (checked below)
    assert SQ*sa/2 > 1/R
    tail_int = math.sqrt(2)/NU*(C1*CA*2**-0.25*(4/3)*R**-0.75 + E2*CA*2**-0.25*R**-0.75/(SQ*sa/2 - 1/R))
    D += tail_int + 1e-12
    lam = GA*(T + N0) + D
    return lam*SAFE, GA*T, GA*N0, D

def Lambda_sup(K, Om, Kn, GA, CA, smax_fac, ns):
    sK = math.sqrt(K*Om/NU)*(1 - 1e-12)
    # edges sK (1 + eps 2^i): fine where Lambda is largest (it decays ~1/s), ns = number of doublings
    eps = (smax_fac - 1)/2**ns
    ed = [sK] + [sK*(1 + eps*2**i) for i in range(ns + 1)]
    rows = []
    for a, b in zip(ed[:-1], ed[1:]):
        rows.append((a, b) + lam_interval(a, b, Kn, GA, CA))
    rows.append((ed[-1], INF) + lam_interval(ed[-1], INF, Kn, GA, CA))
    return max(r[2] for r in rows), rows

# ------------------------------------------------------------------ 19's GP constants (tail_gp2_arb)
def _enc(a, b, l, habs, hrel="0.05"):
    import tail_gp2_arb as TG
    return tuple(up(x) for x in TG.enclose(a, b, l, habs=habs, hrel=hrel))

def gp_consts(K, Om, C0, G0, Cosc, nc, workers, habs="0.02", cache=None, hrel="0.05"):
    import tail_gp2_arb as TG
    key = "K=%d Om=%r C0=%r nc=%d habs=%s hrel=%s" % (K, Om, C0, nc, habs, hrel)
    if cache and os.path.exists(cache):
        dd = json.load(open(cache))
        if key in dd: res = dd[key]; res = [tuple(r) for r in res]; return _gp_finish(K, Om, C0, G0, Cosc, res)
    l = math.sqrt(NU/(K*Om))
    cmax = C0/(2*math.sqrt(NU*K*Om))*(1 + 1e-12)
    ed = np.linspace(0, cmax, nc + 1)
    jobs = [(repr(float(a)), repr(float(b)), repr(l*(1 + 1e-12)), habs, hrel) for a, b in zip(ed[:-1], ed[1:])]
    if workers > 1:
        from multiprocessing import Pool
        with Pool(workers) as p: res = p.starmap(_enc, jobs)
    else:
        res = [_enc(*j) for j in jobs]
    if cache:
        dd = json.load(open(cache)) if os.path.exists(cache) else {}
        dd[key] = res; json.dump(dd, open(cache, 'w'))
    return _gp_finish(K, Om, C0, G0, Cosc, res)

def _gp_finish(K, Om, C0, G0, Cosc, res):
    """res: per c-interval UPPER (P0, P1, P2) of tail_gp2_arb.enclose; covers c in [0, C0/(2 sqrt(nu K Om))]"""
    l = math.sqrt(NU/(K*Om)); cmax = C0/(2*math.sqrt(NU*K*Om))
    P1 = max(float(r[1]) for r in res); P2 = max(float(r[2]) for r in res)
    P1 = math.nextafter(P1, INF); P2 = math.nextafter(P2, INF)
    rt = math.sqrt(NU*K*Om)*(1 - 1e-12)
    qhat = (G0*l*(1 + 1e-12)*P2 + Cosc*P1)/rt*SAFE
    Dfl = P1/math.sqrt(NU*Om)/(1 - 1e-12)*SAFE
    return dict(P1=P1, P2=P2, qhat=qhat, Dfl=Dfl, l=l, cmax=cmax)

# ------------------------------------------------------------------ chain
def chain(S, G, M, N):
    s = S.s; sp = S.slo
    # f_0 = G y e^{-b' y}, b' = SQ s_K  (source at K; uncapped, N1)
    b = SQ*sp
    ya, yb = S.ya, S.yb
    ystar = 1/b
    fv = np.where((ya <= ystar) & (ystar <= yb), ystar*math.exp(-1.0), np.maximum(ya*np.exp(-b*ya), yb*np.exp(-b*yb)))
    f = G*fv*SAFE
    # far part of f_0: t >= Tcut, closed immediately (M Xi); y e^{-by} decreasing there (Tcut/s >= 1/b checked)
    yc = S.T[-1]/s; assert yc > ystar
    # sup_{y>=yc} W(y) G y e^{-b y}: log-derivative 1/y + (..)/2 - b <= 0 for y >= yc if checked
    assert 1/yc + 0.5*(1/(2 + yc) + 2/(3 + 2*yc)) < b
    xi0far = float(Wfun(yc))*G*yc*math.exp(-b*yc)/math.sqrt(S.K)*SAFE
    total_fixed = M*xi0far
    explicit = 0.0; farsum = 0.0; hist = []
    for n in range(1, N + 1):
        e = S.C.apply(f, 'g')[1:]                    # targets 1.. are the t-cells
        fn = G*yb*e*SAFE
        sf, xf = S.far(f, G, M)
        farsum += sf + M*xf
        sl = S.slip_near(fn)
        xi = S.xi_near(fn)
        dq = (total_fixed + explicit + sl[0] + M*xi + farsum)*SAFE
        hist.append(dict(n=n, dq=dq, xi=xi, expl=explicit, slip=sl[0], trace=sl[1], dirmax=sl[2], lstar=sl[3], a0=sl[4], MXi=M*xi, far=farsum,
                         argmax_t=float(S.T[int(np.argmax(Wfun(yb)*fn))]), supWf=float(np.max(Wfun(yb)*fn))))
        explicit += sl[0]
        f = fn
    return hist, total_fixed

# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--K", type=int, default=287)
    ap.add_argument("--omega", type=float, default=0.42)
    ap.add_argument("--GW", default="2,3.95,5")
    ap.add_argument("--CW", type=float, default=math.sqrt(2)*(1 + 1e-9))
    ap.add_argument("--GA", default=None, help="G_A for Lambda (default: = G_W)")
    ap.add_argument("--CA", type=float, default=None, help="C_A for Lambda (default: = C_W)")
    ap.add_argument("--C0", type=float, default=1.5); ap.add_argument("--G0", type=float, default=2.5)
    ap.add_argument("--Cosc", type=float, default=0.25)
    ap.add_argument("--N", type=int, default=8)
    ap.add_argument("--Tcut", type=float, default=200.0)
    ap.add_argument("--dt1", type=float, default=0.1); ap.add_argument("--dt2", type=float, default=1.0)
    ap.add_argument("--uratio", type=float, default=1.05); ap.add_argument("--nphi", type=int, default=180)
    ap.add_argument("--kratio", type=float, default=1.01)
    ap.add_argument("--smax-fac", type=float, default=20.0); ap.add_argument("--ns", type=int, default=13)
    ap.add_argument("--nc", type=int, default=40, help="c-intervals for 19's P1, P2 (tail_gp2_arb.enclose)")
    ap.add_argument("--gp-habs", default="0.02"); ap.add_argument("--gp-hrel", default="0.05"); ap.add_argument("--gp-cache", default=None)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--float-check", action="store_true")
    ap.add_argument("--gp-only", action="store_true", help="compute/cache the 19 GP constants and stop")
    ap.add_argument("--json")
    A = ap.parse_args()
    t0 = time.time()
    Gs = [float(g) for g in A.GW.split(',')]
    GAs = [float(g) for g in A.GA.split(',')] if A.GA else Gs
    CA = A.CA if A.CA is not None else A.CW
    print("# drift_arb: K=%d Omega=%g C_W=%.6g C_A=%.6g  C0=%g G0=%g Cosc=%g  N<=%d  Tcut=%g dt=%g/%g uratio=%g nphi=%d"
          % (A.K, A.omega, A.CW, CA, A.C0, A.G0, A.Cosc, A.N, A.Tcut, A.dt1, A.dt2, A.uratio, A.nphi))
    Kn = Kern(ratio=A.kratio)
    print("kernel constants (UPPER): int u|K1| = %.6f  M2 = %.6f  Lg = %.6f  m0 = %.6f  int u|K0| = %.6f   (%.0f s)"
          % (Kn.Mg, Kn.M2, Kn.Lg, Kn.m0, Kn.Mp, time.time() - t0)); sys.stdout.flush()
    gp = gp_consts(A.K, A.omega, A.C0, A.G0, A.Cosc, A.nc, A.workers, A.gp_habs, A.gp_cache, A.gp_hrel)
    print("19 GP at K=%d (c in [0,%.4f], l=%.5f): P1* <= %.5f  P2 <= %.5f  qhat <= %.5f  D_fl <= %.4f   (%.0f s)"
          % (A.K, gp['cmax'], gp['l'], gp['P1'], gp['P2'], gp['qhat'], gp['Dfl'], time.time() - t0)); sys.stdout.flush()
    if A.gp_only: return
    if gp['qhat'] >= 1: print("qhat >= 1: no bound"); return
    S = Setup(A.K, A.omega, A, Kn)
    print("setup s_K=%.4f: %d t-cells, %d (u,phi) cells/target, L=%d, build %.0f s"
          % (S.s, S.NC, len(S.C.wg), S.L, S.tbuild)); sys.stdout.flush()
    out = dict(args=vars(A), consts=dict(Mg=Kn.Mg, M2=Kn.M2, Lg=Kn.Lg, m0=Kn.m0, Mp=Kn.Mp), gp=gp, rows=[])
    for G, GA in zip(Gs, GAs):
        lam, lrows = Lambda_sup(A.K, A.omega, Kn, GA, CA, A.smax_fac, A.ns)
        M = lam*gp['Dfl']/(1 - gp['qhat'])*SAFE
        am = max(lrows, key=lambda r: r[2])
        print("\nG_W=%.4g (G_A=%.4g): Lambda <= %.4f  [argmax s in [%.2f,%.4g]: trace %.3f n0 %.4f Dir %.3f]  M <= %.2f"
              % (G, GA, lam, am[0], am[1], am[3], am[4], am[5], M))
        hist, fx = chain(S, G, M, A.N)
        for h in hist:
            print("   N=%d dq_N <= %.5g  [Slip %.4g (trace %.3g, Dir %.3g @l=%d, a0 %.3g), M*Xi %.4g, far %.2e; argmax_t %.1f]"
                  % (h['n'], h['dq'], h['slip'], h['trace'], h['dirmax'], h['lstar'], h['a0'], h['MXi'], h['far'], h['argmax_t']))
        best = min(hist, key=lambda h: h['dq'])
        q30 = 4.36*G/(A.K*A.omega)
        print("  => dq <= %.5g (N=%d); M*Xi(f0 far) = %.2e;  q30 + dq = %.5g  (q30 = 4.36 G/(K Om), input)   [%.0f s]"
              % (best['dq'], best['n'], fx, q30 + best['dq'], time.time() - t0))
        row = dict(G=G, GA=GA, Lambda=lam, M=M, lam_rows=[list(map(float, r)) for r in lrows], hist=hist, best=best['dq'], bestN=best['n'])
        if A.float_check:
            try:
                sys.argv = [sys.argv[0], str(A.omega)]
                import gpw_expand as GE
                Mf, lamf, Dflf, qhf = GE.Mconst(A.K, GA, CA)
                q1, bf, hf = GE.expand(A.K, G, 1e12, A.N, 1e9, Mf)
                bestf = min(hf, key=lambda h: h[1])
                print("  float (gpw_expand, uncapped, td=inf): M=%.2f Lam=%.3f Dfl=%.3f qhat=%.3f  dq=%.5g (N=%d)  | arb/float = %.4f"
                      % (Mf, lamf, Dflf, qhf, bestf[1], bestf[0], best['dq']/bestf[1]))
                for (n, dqn, sn, mx, fr), h in zip(hf, hist):
                    alt = h['expl'] + h['slip'] + Mf*h['xi']
                    print("     N=%d float %.5g  arb %.5g  ratio %.3f   | arb chain with the float M: %.5g (ratio %.3f)"
                          % (n, dqn, h['dq'], h['dq']/dqn, alt, alt/dqn))
                row['float'] = dict(M=Mf, Lambda=lamf, Dfl=Dflf, qhat=qhf, dq=bestf[1], N=bestf[0])
            except Exception as ex:
                print("  float check failed:", ex)
        out['rows'].append(row)
        sys.stdout.flush()
    if A.json: json.dump(out, open(A.json, 'w'), indent=1, default=float)

if __name__ == "__main__":
    main()
