# 142_KERNEL_ARB: core tables for the RIGOROUS directional majorant of the k != 0 time-harmonic Oseen kernel E_k.
#
# Pointwise majorant (142 §1): for z = r e^{i phi}, s = r - z1 = r(1 - cos phi), lambda = i k Om,
#   |E_k(z)|_F = |L_k(z)|_F  (Lemma F: E = tr(L) I - L, L = Hess Delta^{-1} G_lambda, 2x2 symmetric)
#   |L_k(z)|_F <= B_k(z) := min( L0(z), (1/(k Om)) [ sqrt2/(2 pi r^2) + A(z) + C(z) ] )
#   L0        <= sqrt2 min( (pi - |phi|)/(2 pi r sin|phi|), l0(r) )                          (direct t-integral)
#   A         <= (8 pi nu)^-1 [ e^{-as} (2 sqrt2/r) eK1 + (1/nu)( 2 e^{-as} E2 + 2 (s e^{-as}) eK1 / r ) ]  (closed form)
#   C         <= min( F3/(pi r s), lC(r) )                                                   (int dt/|w|^3 = 1/(r s))
# Every factor is non-increasing in r and in s (or is replaced by its sup over the row), so the sup of B over a
# polar cell {r0<=r<=r1, phi in cell} is B at (r0, s_min = r0 (1 - cos phi*)), phi* = min|phi| on the cell.
# ALL transcendental values are computed with python-flint arb and rounded UP to float (up()); the float stage uses only
# + - * / sqrt, max/min and table lookups at grid points below the argument (non-increasing tables).
import math
import numpy as np
from flint import arb, acb, ctx
ctx.prec = 200

NU = arb(2)/65
A_ = 1/(2*NU)                      # a = 16.25
nu_f, a_f = 2/65, 16.25
PI = arb.pi()
SQ2 = arb(2).sqrt()

def up(x, chk=True):
    """float >= every point of the arb ball x (refuses loose balls: rad <= 1e-12 |mid| or <= 1e-300)."""
    if chk and not (x.rad() <= abs(x.mid())*arb(10)**-12 or x.rad() < arb(10)**-300):
        raise ValueError(f"loose arb ball {x}")
    v = float(x.upper())
    return math.nextafter(v, math.inf) if v >= 0 else math.nextafter(v, math.inf)
def lo(x):
    v = float(x.lower())
    return math.nextafter(v, -math.inf)

def bks(x, n):
    """scaled Bessel e^x K_n(x) for real arb x > 0, re-evaluated at higher precision until the ball is tight."""
    old = ctx.prec
    try:
        for p in (200, 400, 800, 1600):
            ctx.prec = p
            X = arb(x)
            # arb's K_0 loses accuracy for x ~ 30-60; use K_0 = K_2 - (2/x) K_1 (exact recurrence)
            v = X.bessel_k(n, scaled=True) if n != 0 else X.bessel_k(2, scaled=True) - 2*X.bessel_k(1, scaled=True)/X
            if v.is_finite() and v.rad() <= abs(v.mid())*arb(10)**-20:
                return v
        raise ValueError(f"bessel_k not tight at {x}")
    finally:
        ctx.prec = old

# ---------------------------------------------------------------- angular grid (exact Delta = pi/4096 in the proof)
NPHI = 8192
NH = NPHI//2
DEL_A = PI/NH
DEL = float(DEL_A.mid())           # float used ONLY in window index computations (widened by >= 1 cell)

# ---------------------------------------------------------------- constants F3 = sup f3, H0 = sup f3(u) u^{-3/2}
def _f3(u):
    e = (-u).exp(); n = (1 + u)*e - 1
    g = (2*u*u*e + n)**2 + 3*n*n
    return arb(g.upper()).sqrt()            # upper bound of f3 on the ball u
def sup_consts():
    # sup over u >= 0 by interval evaluation on cells; u >= U: f3 <= sqrt((2u^2e^-u+1)^2+3) <= 2 + 2U^2 e^-U (U>=2)
    F3 = 0.0; H0 = 0.0
    edges = [arb(i)/2000 for i in range(0, 40001)] + [arb(20)*arb(1.01)**j for j in range(1, 700)]
    for u0, u1 in zip(edges[:-1], edges[1:]):
        m = (u0 + u1)/2; rr = (u1 - u0)/2
        U = arb(m.mid(), rr.upper()) if u0 > 0 else arb(m.mid(), rr.upper())
        f = _f3(U)
        if u1 <= arb(7)/100:
            # f3 = |2u^2e^-u + n| + sqrt3|n| <= 2u^2 + sqrt3 u^2/2  (n in [-u^2/2, 0]) -> h <= 2.87 sqrt(u)
            c = 2 + arb(3).sqrt()/2
            H0 = max(H0, up(c*u1.sqrt(), False)); F3 = max(F3, up(c*u1*u1, False))
        else:
            assert f.is_finite()
            F3 = max(F3, up(f, False))
            H0 = max(H0, up(f/(u0*u0.sqrt()), False))       # f3(u) u^-1.5 <= sup f3 on cell / u0^1.5

    Uend = edges[-1]
    tailF = 2 + 2*Uend*Uend*(-Uend).exp()
    F3 = max(F3, up(tailF))
    H0 = max(H0, up(tailF/(Uend*Uend.sqrt())))
    return arb(F3), arb(H0)

# ---------------------------------------------------------------- row grid (z radial cells); row 0 = [0, R_IN] (disk)
R_IN = 1e-5
def row_edges(rmax):
    e = [0.0, R_IN]
    r = R_IN
    while r < 2.0:
        r = r*1.03; e.append(r)
    e[-1] = 2.0
    k = 1
    while 2.0 + 0.05*k <= 30.0 + 1e-9:
        e.append(2.0 + 0.05*k); k += 1
    r = 30.0
    while r < rmax:
        r = r*1.0025; e.append(r)
    return np.array(e, dtype=float)

class RowTables:
    """k-free per-row values (arb -> float up), for rows [r0, r1], r0 > 0."""
    def __init__(self, edges, F3, H0):
        self.edges = edges
        n = len(edges) - 1
        self.eK1 = np.full(n, np.inf); self.E2 = np.full(n, np.inf); self.l0 = np.full(n, np.inf)
        self.lC = np.full(n, np.inf); self.area = np.zeros(n)
        c0 = (F3/H0)**(arb(1)/3)
        for i in range(1, n):
            r0, r1 = arb(edges[i]), arb(edges[i + 1])
            x0, x1 = A_*r0, A_*r1
            ek1_0 = bks(x0, 1)
            self.eK1[i] = up(ek1_0)
            # E2 = e^x(K0 + K1(1/x - 1)) = e^x K1/x + e^x(K0 - K1); first decreasing, second increasing in x
            e01 = bks(x1, 0) - bks(x1, 1)
            v = ek1_0/x0 + e01; assert v.is_finite() and v.rad() < arb(10)**-6
            self.E2[i] = max(0.0, up(v, False))
            # l0(rho) = sqrt2 [1/(pi (t+ - rho)) + log(t+/rho)/(4 pi nu)], t+ = rho + 2nu + 2 sqrt(nu rho + nu^2); decreasing
            tp = r0 + 2*NU + 2*(NU*r0 + NU*NU).sqrt()
            self.l0[i] = up(SQ2*(1/(PI*(tp - r0)) + (tp/r0).log()/(4*PI*NU)))
            # lC(row) = min_delta F3/(pi delta^2) + 2 delta H0/(pi (4 nu (r0 - delta))^1.5), delta = c sqrt(4 nu r0) < r0/2
            best = None
            for fac in (0.6, 0.8, 1.0, 1.25, 1.6):
                d = c0*arb(fac)*(4*NU*r0).sqrt()
                if d < r0/2:
                    v = F3/(PI*d*d) + 2*d*H0/(PI*(4*NU*(r0 - d))**1.5)
                    best = v if best is None else (v if v < best else best)
            if best is not None:
                self.lC[i] = up(best)
            self.area[i] = up((r1*r1 - r0*r0)*DEL_A/2)

class PhiTables:
    def __init__(self):
        i = np.arange(NH)
        self.omc = np.zeros(NH); self.Lphi = np.full(NH, np.inf)
        for j in range(NH):
            p = DEL_A*j
            self.omc[j] = max(0.0, lo(2*(p/2).sin()**2))
            if j > 0:
                self.Lphi[j] = up((PI - p)/(2*PI*p.sin()))
        # W factor per theta cell j (theta in [j D, (j+1) D]): 1 - cos(theta_hi) (upper)
        self.omcW = np.array([up(2*((DEL_A*(j + 1))/2).sin()**2) for j in range(NH)])

class STables:
    """e^{-a s} and S1(s) = sup_{s'>=s} s' e^{-a s'} at grid points; lookup at grid point <= s (non-increasing)."""
    def __init__(self, smax=4.0, ds=2.0**-13):
        self.ds = ds
        n = int(smax/ds) + 1
        self.grid = np.arange(n)*ds
        self.Es = np.array([up((-A_*arb(g)).exp()) for g in self.grid])
        sm = 1/A_
        S1 = []
        for g in self.grid:
            g = arb(g)
            S1.append(up(g*(-A_*g).exp()) if g >= sm else up(sm*(-A_*sm).exp()))
        self.S1 = np.array(S1)
    def idx(self, s):
        s = np.asarray(s)*(1 - 2.0**-50)
        return np.minimum(np.searchsorted(self.grid, s, side='right') - 1, len(self.grid) - 1)

def disk_bound():
    """int_{|z|<R_IN} B^2 <= (sqrt(2 I_G) + sqrt(I_L))^2 (arb).  K0(alpha r) <= K0(a r) <= log(2/(a r)) for a r <= 0.05."""
    eps = arb(R_IN)
    assert up(A_*eps) <= 0.05
    L = (2/(A_*eps)).log()
    IG = arb(2)*PI*(eps*eps/2)*(L*L + L + arb(1)/2)*(2*A_*eps).exp()/(2*PI*NU)**2
    Tp = eps + 2*NU + 2*(NU*eps + NU*NU).sqrt()
    L2 = (arb(1).exp()*Tp/eps).log()
    IL = 2*PI*(2/(16*PI*PI*NU*NU))*(eps*eps/2)*(L2*L2 + L2 + arb(1)/2)
    return up(IL)          # |E|_F = |L|_F <= l0(|z|) (Lemma F); IG kept only for the record

def alpha_kappa(k, Om):
    lam_over_nu = arb(k)*arb(Om)/NU
    q = acb(A_*A_, lam_over_nu).sqrt()
    al = q.real
    return al, al - A_

class KTables:
    """per-k scalar 1/(k Om) (upper)."""
    def __init__(self, k, Om, rt=None):
        self.k = k
        self.invkOm = up(1/(arb(k)*arb(Om))) if k > 0 else None

C8 = up(1/(8*PI*NU)); INVNU = up(1/NU); SQ2U = up(SQ2); C2P = up(SQ2/(2*PI))
def B_row(i, rt, pt, st, kt, F3pi):
    """rigorous upper bound of B_k on the NH polar cells of row i with phi* = j Delta, j = 0..NH-1 (float)."""
    r0 = rt.edges[i]
    s = r0*pt.omc*(1 - 2.0**-50)
    ix = st.idx(s)
    Es, S1 = st.Es[ix], st.S1[ix]
    L0 = np.minimum(SQ2U*pt.Lphi/r0, rt.l0[i])
    if getattr(rt, 'L0s', None) is not None and np.isfinite(rt.L0s[i, 0]):
        L0[:JL] = np.minimum(L0[:JL], rt.L0s[i])
    if kt.k == 0:
        Lm = L0
    else:
        A = C8*(Es*(2*SQ2U/r0)*rt.eK1[i] + INVNU*(2*Es*rt.E2[i] + 2*S1*rt.eK1[i]/r0))
        with np.errstate(divide='ignore'):
            C = np.minimum(F3pi/(r0*s), rt.lC[i])
        ibp = kt.invkOm*(C2P/(r0*r0) + A + C)
        Lm = np.minimum(L0, ibp)
    return Lm*(1 + 1e-13)          # |E_k|_F = |L_k|_F exactly (142 Lemma F): no scalar term

# ---------------------------------------------------------------- exact-Frobenius direct bound near the axis (142 §1.3)
# |Hess Psi_t(w)|_F = q(u)/(8 pi nu t), q(u) = sqrt((1-(1+2u)e^-u)^2 + (1-e^-u)^2)/u <= min(sqrt2, sqrt2/u),
# so |L(z)| <= int_0^inf qbar(u_lo)/(8 pi nu t) dt with u_lo from the cell-to-(t,0) distance (upper Riemann sum).
class QTables:
    def __init__(self):
        g = np.concatenate([[0.0], np.geomspace(1e-8, 1e6, 24001)])
        self.grid = g
        loc = np.empty(len(g))
        loc[0] = up(SQ2)
        for i in range(1, len(g)):
            u0 = arb(g[i]); u1 = arb(g[i + 1]) if i + 1 < len(g) else None
            if u1 is None:
                loc[i] = up(SQ2/u0); continue
            U = arb(((u0 + u1)/2).mid(), ((u1 - u0)/2).upper())
            e = (-U).exp()
            val = ((1 - (1 + 2*U)*e)**2 + (1 - e)**2)
            v = arb(val.upper()).sqrt()/u0
            loc[i] = min(up(v, False), up(SQ2/u0), up(SQ2))
        self.qbar = np.minimum.accumulate(loc) if False else np.maximum.accumulate(loc[::-1])[::-1]
    def look(self, u):
        u = np.asarray(u)*(1 - 2.0**-50)
        return self.qbar[np.minimum(np.searchsorted(self.grid, u, side='right') - 1, len(self.grid) - 1)]

JL = 300          # phi-indices (phi* < JL*Delta ~ 0.23) that get the exact-Frobenius bound
RL = 60.0         # rows with r0 <= RL
def L0star_table(edges, qt):
    cosU = np.array([up((DEL_A*j).cos()) for j in range(JL)])      # upper bound of cos phi*
    c8 = up(1/(8*PI*NU)); s2p = up(SQ2/(2*PI)); nu4 = lo(4*NU)
    out = np.full((len(edges) - 1, JL), np.inf)
    for i in range(1, len(edges) - 1):
        r0, r1 = edges[i], edges[i + 1]
        if r0 > RL: break
        w = math.sqrt(4*nu_f*max(r0, 1e-9))
        h = 0.03*w
        t1 = 1e-3*r0
        a, b = 0.7*r0, 1.3*r1 + 4*math.sqrt(4*nu_f*r1)
        T = 1e4*(r1 + 1)
        tg = np.concatenate([np.geomspace(t1, a, max(3, int(math.log(a/t1)/0.05))), np.arange(a, b, h), np.geomspace(b, T, max(3, int(math.log(T/b)/0.05)))])
        tg = np.unique(tg)
        ta, tb = tg[:-1], tg[1:]
        tc = 0.5*(ta + tb); hw = 0.5*(tb - ta)*(1 + 1e-12)
        c = cosU[:, None]
        rc = np.clip(tc[None, :]*c, r0, r1)
        d2 = rc*rc + tc[None, :]**2 - 2*rc*tc[None, :]*c
        d2 = np.maximum(d2 - 1e-12*(r1*r1 + tc[None, :]**2), 0)
        dlo = np.maximum(np.sqrt(d2)*(1 - 1e-15) - hw[None, :], 0)
        ulo = dlo*dlo/(nu4*tb[None, :])*(1 - 1e-13)
        s = np.sum(qt.look(ulo)*((tb - ta)/ta)[None, :], axis=1)*c8*(1 + 1e-12)
        # [0, t1]: integrand <= sqrt2/(2 pi |w|^2), |w| >= r0 - t1 (cell has |z| >= r0)
        s += s2p*t1/(r0 - t1)**2
        # [T, inf): <= sqrt2/(2 pi (t - r1)^2)
        s += s2p/(T - r1)
        out[i] = s*(1 + 1e-12)
    return out
