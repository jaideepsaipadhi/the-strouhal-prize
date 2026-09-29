#!/usr/bin/env python3
# 50: COMPUTED-RIGOROUS (python-flint / arb) version of 39's wall-block numbers.
#   Rows d-half and b; slots G (flux), m (Omega-class), f (pointwise); hybrid split of 39 Theorem S
#   (modes 0<|n|<N_c by Parseval + sup data, |n|>=N_c by dyadic Bernstein), best N_c = 2^j0, j0 = 0..9.
#
# What is rigorous here (details in 50_WALLBLOCK_ARB.md):
#  * r-integrals: the radial axis is cut into cells; on each cell every kernel is evaluated on the BALL r in [ra,rb]
#    and the integral is bounded by width * sup (upper sum). No quadrature rule, hence no quadrature remainder.
#    The wall cells [1,1+y0], [1-t0,1] (39 dropped them) are included with analytic integrable bounds.
#  * Bessel data: K_0,K_1,I_0 at exact points by arb; on balls by midpoint + radius*derivative bound with
#    |K_v(w)| <= K_v(Re w), |I_n(w)| <= I_0(|Re w|) (integral representations). Higher orders by the exact
#    three-term recurrences in ball arithmetic: K-ratios forward, I-ratios backward from the rigorous start disk
#    |I_{M+1}/I_M(z)| <= |z|/M  (valid when M(M+1) >= |z|^2, see md §2).
#  * The Dirichlet difference D_n = r^-n - g_n is computed WITHOUT cancellation from the recurrence for
#    Delta_n = u_n(kr) - u_n(k), u_n = z K_{n+1}/K_n  (md §2), so ball widths stay O(cell width).
#  * Blocks beyond the exact range: 39 §3 L4 majorants, maximised over each dyadic block in closed form
#    (unimodal/log-concave), each polar component separately (39 Theorem S); infinite block sums closed by a
#    ratio test (<= 2x the first omitted term).  39's float code used max(|A^r|+|A^th|) and stopped at j = 47.
#  * b-row weights c_n: rigorous sup over r in [1,R] (cells) and r >= R (K_v(Re) bound), n <= NCEX;
#    beyond, the PROVED majorant sqrt6(2n + s^2/(n-1)) (n >= 2).  39 used a float r-grid sup.
#  * float post-processing only adds/multiplies/sqrts non-negative upward-rounded numbers; a relative safety factor
#    (1+1e-9) >> (1+u)^(#ops) is applied to every final number.
# Usage: python3 wallblock_arb.py --k 26 [--k 3,26] [--kmin 1 --kmax 300 [--shard i/n]] [--omega 0.42] [--workers N]
#        [--rout 1.02 --rin 1.03 --nout 800 --ncex 800] [--json out.json]
import sys, math, time, argparse, json
from flint import arb, acb, ctx
ctx.prec = 128
INF = float('inf')
SAFE = 1.0 + 1e-9
OMLO, OMHI = 0.42, 0.52      # Omega range of the proof
AL = arb(3)/4
NU = arb(2)/65
SQ2 = arb(2).sqrt()
SQ6 = arb(6).sqrt()
DEBUG = False

def up(x):
    """float upper bound of a real arb"""
    if not x.is_finite():
        raise ArithmeticError("non-finite enclosure")
    v = float(x.upper())
    return math.nextafter(v, INF)
def upa(z):
    return up(z.abs_upper())
def disk(e):
    v = up(e) if isinstance(e, arb) else float(e)
    return acb(arb(0, v), arb(0, v))
def ball(a, b):
    """arb enclosing [a,b] (a,b floats), exact midpoint"""
    A = arb(a); B = arb(b); m = (A + B)/2
    return m + arb(0, up((B - A)/2)), m

def _subs(a, b, sf, tol=0.5):
    n = max(1, int(math.ceil(sf*(b - a)/tol)))
    pts = [a + (b - a)*i/n for i in range(n)] + [b]
    return list(zip(pts[:-1], pts[1:]))
def _hull1(xs):
    lo = min((x.lower() for x in xs), key=float); hi = max((x.upper() for x in xs), key=float)
    lo = arb(math.nextafter(float(lo), -INF)); hi = arb(math.nextafter(float(hi), INF))
    return (lo + hi)/2 + arb(0, up((hi - lo)/2))
def hull(zs):
    """acb enclosing all acb balls zs"""
    if len(zs) == 1: return zs[0]
    return acb(_hull1([z.real for z in zs]), _hull1([z.imag for z in zs]))

def pick(a, b):
    """both are enclosures of the same number: keep the tighter"""
    ra, rb = a.rad(), b.rad()
    return a if (a.is_finite() and (not b.is_finite() or float(ra) <= float(rb))) else b

def beta(j):
    return arb.pi()**AL*arb(2)**(arb(j)/2)*arb(2)**(-(arb(j) + 1)*AL)
BETA = [up(beta(j)) for j in range(80)]
BTAIL = [up(beta(j)/(1 - arb(2)**(-arb(1)/4))) for j in range(80)]   # sum_{i>=j} beta_i

# ------------------------------------------------------------------ per-s precomputation
class SData:
    def __init__(self, spec, Nmax, ncex):
        """spec = ('k', k, omega_str): s = sqrt(k Omega/nu), a tight ball around the exact value.
        (An s-BALL mode covering k- and Omega-intervals was tried and dropped: arb's dependency wrapping of
        K_0(kappa r)/K_0(kappa) over a wide kappa ball destroys the near-wall enclosures, 50 §5.)"""
        s = (arb(spec[1])*arb(spec[2])/NU).sqrt()
        self.s = s
        self.sf = float(s.mid())
        kap = acb(s/SQ2, s/SQ2); self.kap = kap; self.kap2 = kap*kap
        self.lam = NU*kap*kap
        K0 = BK(kap, 0); K1 = BK(kap, 1)
        u0 = kap*K1/K0; I0 = kap.bessel_i(0)
        self.K0k = K0
        u = [u0]
        for n in range(1, 8*Nmax + 4*int(math.ceil(float(s.upper()))) + 60):
            u.append(self.kap2/u[-1] + 2*n)
        self.u = u
        self.pk = [x/kap for x in u]
        M = Nmax + 60 + 2*int(math.ceil(self.sf)) + 2
        q = acb(arb(0, up(s/M)), arb(0, up(s/M)))          # |q_M| <= |k|/M, M(M+1) >= s^2
        qs = [None]*(Nmax + 3)
        for mm in range(M, 0, -1):
            q = 1/(2*mm/kap + q)
            if mm - 1 <= Nmax + 2: qs[mm - 1] = q
        self.q = qs
        self.I0k = I0
        self.IKnu = [None] + [1/(kap*(qs[n] + u[n]/kap))/NU for n in range(1, Nmax + 2)]
        self.RL = [None] + [u[n - 1]/self.lam for n in range(1, Nmax + 2)]     # R_n/lambda, R_n = k p_{n-1} = u_{n-1}
        # |K_n(k)| lower bounds (for the c_n tail)
        Kn = K0; self.Kabs_lo = []
        for n in range(0, ncex + 2):
            self.Kabs_lo.append(Kn.abs_lower())
            Kn = Kn*u[n]/kap
        self.Nmax = Nmax


def BK(z, v):
    """K_v(z), acb.  arb's acb bessel_k loses all accuracy near |z|~35-45 on the diagonal (observed, python-flint 0.9);
    we use K_v(z) = sqrt(pi)(2z)^v e^{-z} U(v+1/2, 2v+1, 2z) and keep the tighter of the two enclosures."""
    a = arb.pi().sqrt()*(2*z)**v*(-z).exp()*(2*z).hypgeom_u(acb(v) + acb(1)/2, acb(2*v + 1))
    return pick(a, z.bessel_k(v))

def Kreal(x, v):
    """K_v(x), x > 0 real (arb); same U-representation guard as BK (arb's bessel_k(0) fails near x ~ 60)."""
    a = arb.pi().sqrt()*(2*x)**v*(-x).exp()*(2*x).hypgeom_u(arb(v) + arb(1)/2, arb(2*v + 1))
    return pick(a, x.bessel_k(v))

# ------------------------------------------------------------------ outer cell kernels (r = 1 + y, y in [ya,yb])
def outer_seq(S, ya, yb, N, want_kernels=True, wall=False):
    """yields per n = 1..N the (acb) g_n, and if want_kernels (A^r_n, A^th_n); also returns n=0 data.
    Implementation: 50 §2."""
    kap, s = S.kap, S.s
    y, ym = ball(ya, yb)
    rad = arb(up((arb(yb) - arb(ya))/2))
    r = 1 + y; rm = 1 + ym
    z = kap*r; zm = kap*rm
    K0m = BK(zm, 0); K1m = BK(zm, 1)
    g0s = []; p0s = []
    for (a_, b_) in _subs(ya, yb, S.sf):          # sub-balls with s*halfwidth <= 1/4
        _, am = ball(a_, b_); rd = arb(up((arb(b_) - arb(a_))/2)); dz = s*rd
        wm = kap*(1 + am)
        xl = arb(math.nextafter(float((s*(1 + arb(a_))/SQ2).lower()), -INF))
        K0x, K1x = Kreal(xl, 0), Kreal(xl, 1); K2x = K0x + 2/xl*K1x
        K0b = BK(wm, 0) + disk(dz*K1x)
        K1b = BK(wm, 1) + disk(dz*(K0x + K2x)/2)
        pm = BK(wm, 1)/BK(wm, 0); wb = kap*(1 + ball(a_, b_)[0])
        # a-priori enclosure of p0 = K1/K0 on the sub-ball via the Riccati ODE p0' = p0^2 - p0/w - 1 (50 §2):
        # if T(P) := pm + disk(dz sup_P |F|) lies inside P, then p0(segment) stays in P (first-exit argument).
        P = None; dl = 0.05
        for _ in range(12):
            Pt = pm + disk(dl)
            d = Pt - pm
            try:
                T = pm + disk(dz*((pm*pm - pm/wb - 1) + d*(2*pm - 1/wb + d)).abs_upper())
            except ArithmeticError:
                break
            if Pt.contains(T):
                P = T
                for _ in range(40):                   # T(P) subset P => iterate (stays an enclosure)
                    d = P - pm
                    T = pm + disk(dz*((pm*pm - pm/wb - 1) + d*(2*pm - 1/wb + d)).abs_upper())
                    if float(T.rad()) >= 0.999*float(P.rad()): break
                    P = T
                break
            dl *= 4
        if P is None:
            P = K1b/K0b                               # fallback: direct quotient enclosure
        g0s.append(K0b/S.K0k); p0s.append(P)

    g0 = hull(g0s); p0b = hull(p0s)
    if DEBUG: print("p0s", p0s, "p0b", p0b)
    e0 = 1 - g0
    u0m = zm*K1m/K0m
    Delta = pick((u0m - S.u[0]) + disk(rad*(kap*z*(p0b*p0b - 1)).abs_upper()), z*p0b - S.u[0])
    uz_prev = S.u[0] + Delta
    zz2 = S.kap2*y*(2 + y)
    z2 = S.kap2*r*r
    rinv = 1/r
    # ---- forward pass: Delta_n, u_n(z), p_n(z)  (n = 0..Mtop)
    yhi = arb(yb)
    Zmax = s*s*yhi*(2 + yhi)                            # |z^2 - k^2| on the cell
    zabs = s*(1 + yhi)
    Mtop = max(G_BACKFAC*N, N + 2*int(math.ceil(float(zabs.upper()))) + 12)
    back = False     # superseded by outer_seq_C
    NF = Mtop if back else N + 1
    Dl = [Delta]; ul = [uz_prev]; pl = [p0b]
    for n in range(1, NF + 1):
        pz = 1/pl[-1] + 2*n/z
        Dn = (zz2*S.u[n - 1] - S.kap2*Dl[-1])/(ul[-1]*S.u[n - 1])
        uz = pick(S.u[n] + Dn, z*pz)
        Dl.append(pick(Dn, uz - S.u[n])); ul.append(uz); pl.append(pz)
    # ---- e_n = 1 - E_n, E_n = r^n g_n.  Forward: e_{n} = e_{n-1} - E_{n-1} rho_{n-1}.
    #      Backward (cancellation-free, 50 §2.2): E_n = prod_{m>=n} (1+rho_m)^{-1} (E_inf = 1),
    #      e_n = (e_{n+1} + rho_n)/(1 + rho_n), start e_Mtop in disk(exp(S)-1) from the rigorous tail bound.
    eb = None
    if back:
        M = Mtop
        ulo = min(float(ul[M - 1].abs_lower().lower()), float(S.u[M - 1].abs_lower().lower()))
        ep = zabs*zabs/(2*(arb(M) - 1)**2)                    # |u_m| >= 2m(1-ep) for m >= M-1 (induction, 50 §2.2)
        if ulo >= 2*(M - 1)*float((1 - ep).upper()) and float((M - 1) - zabs.upper()) > 0 and ep < arb("0.1"):
            q1 = 1 - ep
            Bc = Dl[M - 1].abs_upper()
            Bc2 = Zmax/(2*(arb(M) - 1)*q1)/(1 - s*s/(4*(arb(M) - 1)**2*q1*q1))
            B = arb(max(up(Bc), up(Bc2)))
            St = Zmax/(4*q1*q1*(arb(M) - 1)) + s*s*B/(16*q1**3*(arb(M) - 2)**2)
            rmax = (Zmax/(2*(arb(M) - 1)*q1) + s*s*B/(4*(arb(M) - 1)**2*q1*q1))/(2*M*q1)
            St = St/(1 - rmax)
            eM = disk((St.exp() - 1))
            eb = [None]*(M + 1); eb[M] = eM
            for m in range(M - 1, -1, -1):
                rho = Dl[m]/S.u[m]
                eb[m] = (eb[m + 1] + rho)/(1 + rho)
    E = g0; e = e0 if eb is None else pick(e0, eb[0]); rp = arb(1); g = g0
    out = {'r': r, 'y': y, 'g0': g0, 'u0': ul[0], 'z': z, 'p0b': p0b, 'back': eb is not None}
    seq = []
    for n in range(1, N + 1):
        rho = Dl[n - 1]/S.u[n - 1]
        E_new = E*(1 + rho)
        e = pick(e - E*rho, 1 - E_new)
        if eb is not None:
            e = pick(e, eb[n])
            if DEBUG and n in (5, 50, 400): print("eb", n, eb[n], "rho", rho, "Dl", Dl[n-1])
        E = pick(E_new, 1 - e)
        rp = rp*rinv
        g = pick(rp*E, g*pl[n - 1]/S.pk[n - 1])
        D = pick(rp*e, rp - g)
        uz = ul[n]; uz_prev = ul[n - 1]
        if want_kernels:
            gz = g*pick(z2/uz_prev, z/pl[n - 1])
            Ar = S.IKnu[n]*g*(n - uz) + S.RL[n]*(gz - n*D)
            At = acb(0, -n)*(S.IKnu[n]*g + S.RL[n]*D)
            seq.append((g, uz, Ar, At, D))
        else:
            seq.append((g, uz, None, None, D))
    out['seq'] = seq
    return out

def p0_K0_on(S, a, b):
    """enclosures (acb) of w, p0(w) = K1/K0(w), K0(w)/K0(k) for w = k(1+y), y in [a,b] (list over sub-balls)"""
    kap, s = S.kap, S.s
    out = []
    for (a_, b_) in _subs(a, b, S.sf):
        yb_, am = ball(a_, b_); rd = arb(up((arb(b_) - arb(a_))/2)); dz = s*rd
        wm = kap*(1 + am); wb = kap*(1 + yb_)
        xl = arb(math.nextafter(float((s*(1 + arb(a_))/SQ2).lower()), -INF))
        K0x, K1x = Kreal(xl, 0), Kreal(xl, 1)
        K0b = BK(wm, 0) + disk(dz*K1x)
        pm = BK(wm, 1)/BK(wm, 0)
        P = None; dl = 0.05
        for _ in range(12):
            Pt = pm + disk(dl); d = Pt - pm
            try:
                T = pm + disk(dz*((pm*pm - pm/wb - 1) + d*(2*pm - 1/wb + d)).abs_upper())
            except ArithmeticError:
                break
            if Pt.contains(T):
                P = T
                for _ in range(40):
                    d = P - pm
                    T = pm + disk(dz*((pm*pm - pm/wb - 1) + d*(2*pm - 1/wb + d)).abs_upper())
                    if float(T.rad()) >= 0.999*float(P.rad()): break
                    P = T
                break
            dl *= 4
        if P is None:
            K1b = BK(wm, 1) + disk(dz*(K0x + (K0x + 2/xl*K1x))/2)
            P = K1b/K0b
        out.append((wb, P, K0b/S.K0k))
    return out

def outer_seq_C(S, ya, yb, N, want_kernels=True):
    """near-wall y-scaled form (50 §2.2): Delta_n = y delta_n, e_n = 1 - E_n = y eps_n, E_inf = 1,
       eps by the backward recurrence from a rigorous tail disk.  Returns None if the tail conditions fail."""
    kap, s = S.kap, S.s
    y, _ = ball(ya, yb)
    r = 1 + y
    yhi = arb(yb)
    zabs = s*(1 + yhi)
    M = max(G_BACKFAC*N, N + 2*int(math.ceil(float(zabs.upper()))) + 12)
    if M + 2 >= len(S.u):
        return None
    ep = zabs*zabs/(2*(arb(M) - 1)**2)
    if not (ep < arb("0.1")) or not (s*s*(2 + yhi)*yhi/(M - 1) < arb("0.25")):
        return None
    seg = p0_K0_on(S, 0.0, yb)                       # w over the whole segment k[1, 1+yb]
    d0 = hull([kap*w*(P*P - 1) for (w, P, g0) in seg])        # delta_0 = (u_0(z)-u_0(k))/y  (integral mean)
    eps0 = hull([kap*P*g0 for (w, P, g0) in seg])              # eps_0 = (1 - g_0)/y = mean of k K1(kt)/K0(k)
    c2y = S.kap2*(2 + y)
    dl = [d0]; ul = [S.u[0] + y*d0]
    for n in range(1, M + 1):
        dn = (c2y*S.u[n - 1] - S.kap2*dl[-1])/(ul[-1]*S.u[n - 1])
        dl.append(dn); ul.append(S.u[n] + y*dn)
    q1 = 1 - ep
    ulo = min(float(ul[M - 1].abs_lower().lower()), float(S.u[M - 1].abs_lower().lower()))
    if not (ulo >= 2*(M - 1)*float(q1.upper())):
        return None
    Zy = s*s*(2 + yhi)                                   # |z^2-k^2|/y
    Bc = dl[M - 1].abs_upper()
    Bc2 = Zy/(2*(arb(M) - 1)*q1)/(1 - s*s/(4*(arb(M) - 1)**2*q1*q1))
    B = arb(max(up(Bc), up(Bc2)))                        # |delta_m| <= B, m >= M-1
    Sy = Zy/(4*q1*q1*(arb(M) - 1)) + s*s*B/(16*q1**3*(arb(M) - 2)**2)   # sum_{m>=M} |rho_m| / y
    rmax = yhi*(Zy/(2*(arb(M) - 1)*q1) + s*s*B/(4*(arb(M) - 1)**2*q1*q1))/(2*M*q1)
    # centred tail (50 §2.2): sum_{m>=M} rho_m/y = k^2(2+y)/(4(M-1)) + disk(err1)   (telescoping 1/(m(m-1)))
    tt = zabs*zabs/(4*(arb(M) - 1)*(arb(M) - 2)*q1)
    tau = 1/(1 - tt)**2 - 1
    err1 = Zy/(4*(arb(M) - 1))*tau + s*s*B/(16*q1**3*(arb(M) - 2)**2)
    Ly = Sy/(1 - rmax)                                   # |L|/y, L = sum log(1+rho_m)
    err2 = rmax*Sy/(1 - rmax) + yhi*Ly*Ly*(yhi*Ly).exp()/2
    epsM = S.kap2*(2 + y)/(4*(arb(M) - 1)) + disk(err1 + err2)
    eps = [None]*(M + 1); eps[M] = epsM
    for m in range(M - 1, -1, -1):
        rho = y*dl[m]/S.u[m]
        eps[m] = (eps[m + 1] + dl[m]/S.u[m])/(1 + rho)
    eps[0] = pick(eps[0], eps0)
    rinv = 1/r; rp = arb(1)
    seq = []
    for n in range(1, N + 1):
        rp = rp*rinv
        uz = ul[n]
        yeps = y*eps[n]
        g = rp*(1 - yeps)
        if want_kernels:
            IK = S.IKnu[n]; RL = S.RL[n]
            X = IK*(n - uz) + RL*(uz - n)
            cn = IK*(n - S.u[n]) + 1/NU
            Ar = rp*(cn + y*(RL - IK)*dl[n] - yeps*X)
            At = acb(0, -n)*rp*(IK + (RL - IK)*yeps)
            seq.append((g, uz, Ar, At, None))
        else:
            seq.append((g, uz, None, None, None))
    return {'seq': seq, 'g0': 1 - y*eps[0], 'u0': ul[0]}

def _fin(x):
    try:
        return up(x)
    except ArithmeticError:
        return INF

def outer_upper(S, ya, yb, N, want_kernels=True):
    """per-n upper bounds on the cell y in [ya,yb]:  min of
       (A) the ball evaluation of outer_seq on the whole cell, and
       (B) the centred-magnitude bound: value at the midpoint + radius * (scalar sup of the r-derivative),
           the derivative sups from Gronwall and the scalar recurrence for sup|p_n'| (50 §2.3).
       Returns (ar, at, cw) lists indexed n = 0..N (index 0: n = 0 data for cw only)."""
    s = S.s
    y, ymA = ball(ya, yb)
    ym = float(ymA.mid())
    radA = arb(up(max(arb(yb) - arb(ym), arb(ym) - arb(ya))))
    try:
        oC = outer_seq_C(S, ya, yb, N, want_kernels)
    except (ArithmeticError, ZeroDivisionError):
        oC = None
    oA = None
    if oC is None:
        oA = outer_seq(S, ya, yb, N, want_kernels)
    oB = outer_seq(S, ym, ym, N, want_kernels)
    r_lo = 1 + arb(ya); r_hi = 1 + arb(yb)
    zmin = s*r_lo; zmax = s*r_hi
    dz = s*radA
    W = ((1 + r_hi)*(1 + 2*r_hi)).sqrt()
    ar = [0.0]*(N + 1); at = [0.0]*(N + 1); cw = [0.0]*(N + 1)
    # n = 0 (c-weights only)
    if oA is not None:
        cw[0] = _fin(W*(oA['g0']*oA['u0']).abs_upper()/r_lo)
    else:
        cw[0] = INF
    if oC is not None:
        cw[0] = min(cw[0], _fin(W*(oC['g0']*oC['u0']).abs_upper()/r_lo))
    # B: scalar data
    P = oA['p0b'] if oA is not None else hull([Q for (_, Q, _) in p0_K0_on(S, ya, yb)])
    zb = S.kap*(1 + y)
    d = P - P.mid()
    Pd = ((P*P - P/zb - 1)).abs_upper()                   # sup|p0'| on the cell
    pm_prev = oB['u0']/(S.kap*(1 + arb(ym)))
    lo_prev = pm_prev.abs_lower() - dz*Pd
    Pd_prev = Pd
    gm0 = oB['g0']
    U0 = zmax*(pm_prev.abs_upper() + dz*Pd)
    G0 = gm0.abs_upper()*((radA*U0/r_lo).exp())
    cB0 = W*G0*U0/r_lo
    cw[0] = min(cw[0], _fin(cB0))
    for n in range(1, N + 1):
        gA, uA, ArA, AtA, DA = oA['seq'][n - 1] if oA is not None else (None,)*5
        gm, um, Arm, Atm, Dm = oB['seq'][n - 1]
        pm = um/(S.kap*(1 + arb(ym)))
        if lo_prev > 0:
            Pd_n = Pd_prev/lo_prev**2 + 2*n/zmin**2
            U = zmax*(pm.abs_upper() + dz*Pd_n)
            ulo_prev = zmin*lo_prev
            G = gm.abs_upper()*((radA*(n + U)/r_lo).exp())
            Gp = G*(n + U)/r_lo
            Bn = G*zmax*zmax/ulo_prev
            Ds = (Dm.abs_upper() + radA*Bn/r_lo)*((radA*n/r_lo).exp())
            Dp = (n*Ds + Bn)/r_lo
            cB = W*G*((n + U)**2 + n*n).sqrt()/r_lo
            if want_kernels:
                IK = S.IKnu[n].abs_upper(); RL = S.RL[n].abs_upper()
                Q = r_hi*(s*s + n*n/(r_lo*r_lo))*G
                atB = Atm.abs_upper() + radA*n*(IK*Gp + RL*Dp)
                arB = Arm.abs_upper() + radA*(IK*Q + RL*(Dp + n*(n + 1)*r_lo**(-(n + 1)) + Gp + Q))
            lo_n = pm.abs_lower() - dz*Pd_n
            Pd_prev = Pd_n; lo_prev = lo_n
        else:
            cB = arb(INF) if False else None; atB = arBn = None
            arB = None
        def mn(a, b):
            va = _fin(a) if a is not None else INF
            vb = _fin(b) if b is not None else INF
            return min(va, vb)
        cw[n] = mn(W*gA.abs_upper()*((n - uA).abs_upper()**2 + n*n).sqrt()/r_lo if oA is not None else None, cB)
        if oC is not None:
            gC, uC = oC['seq'][n - 1][0], oC['seq'][n - 1][1]
            cw[n] = min(cw[n], _fin(W*gC.abs_upper()*((n - uC).abs_upper()**2 + n*n).sqrt()/r_lo))
        if want_kernels:
            ar[n] = mn(ArA.abs_upper() if oA is not None else None, arB if lo_prev is not None else None)
            at[n] = mn(AtA.abs_upper() if oA is not None else None, atB if lo_prev is not None else None)
            if oC is not None:
                ar[n] = min(ar[n], _fin(oC['seq'][n - 1][2].abs_upper()))
                at[n] = min(at[n], _fin(oC['seq'][n - 1][3].abs_upper()))
            if n >= 2:      # 39 L4 majorant with m = n (PROVED for every n >= 2), sup over the cell
                ma = arb(n); c1 = 2 + (s + 2)/ma; c2 = ma/(ma - 1)
                rp = r_lo**(-n); q = n*(r_hi*r_hi - 1)/2
                ar[n] = min(ar[n], up(rp*(c1*c2*(q + r_hi*r_hi) + (1 + c2*s*s*r_hi*r_hi/(ma*ma))/2)/NU))
                at[n] = min(at[n], up(rp*(c1*c2*q + arb(1)/2)/NU))
            if ar[n] == INF or at[n] == INF:
                raise ArithmeticError("no finite enclosure at n=%d, y=[%g,%g]" % (n, ya, yb))
    return ar, at, cw

def inner_seq(S, ta, tb, N):
    kap, s = S.kap, S.s
    t, tm = ball(ta, tb)
    rad = arb(up((arb(tb) - arb(ta))/2))
    r = 1 - t; rm = 1 - tm
    z = kap*r; zm = kap*rm
    I0s = []
    for (a_, b_) in _subs(ta, tb, S.sf):
        _, am = ball(a_, b_); rd = arb(up((arb(b_) - arb(a_))/2))
        xh = arb(math.nextafter(float((s*(1 - arb(a_))/SQ2).upper()), INF))
        I0s.append((kap*(1 - am)).bessel_i(0) + disk(s*rd*xh.bessel_i(0)))
    Irat = hull(I0s)/S.I0k
    M = N + 60 + 2*int(math.ceil(S.sf)) + 2
    zmax = up(s*(1 - arb(ta)))
    q = acb(arb(0, zmax/M*1.0000001), arb(0, zmax/M*1.0000001))
    qz = [None]*(N + 2)
    for mm in range(M, 0, -1):
        q = 1/(2*mm/z + q)
        if mm - 1 <= N + 1: qz[mm - 1] = q
    seq = []
    F = Irat; rpow = arb(1); rinv = 1/r
    for n in range(1, N + 1):
        # F_n = r^-n I_n(kr)/I_n(k): factors (q_{n-1}(z)/q_{n-1}(k))/r are ~1 (no rectangle-wrapping growth)
        F = F*((qz[n - 1]/S.q[n - 1])*rinv)
        rpow = rpow*r
        zIp = n + z*qz[n]
        Irat = rpow*F
        Ar = S.IKnu[n]*Irat*zIp
        At = acb(0, -n)*S.IKnu[n]*Irat
        seq.append((Ar, At, Irat, zIp))
    return {'r': r, 't': t, 'seq': seq}

def inner_upper(S, ta, tb, N):
    """per-n upper bounds of |A^r_n|, |A^th_n| on the inner cell r = 1-t, t in [ta,tb]: min of the ball
       evaluation and the centred-magnitude bound (Gronwall on d/dr log I_n(kr) = zI'/I / r and
       d/dr (zI'/I) = ((z^2+n^2) - (zI'/I)^2)/r, hence (I_n(kr) zI'/I)' = I_n(kr)(z^2+n^2)/r), 50 §2.4."""
    s = S.s
    _, tmA = ball(ta, tb); tm = float(tmA.mid())
    radA = arb(up(max(arb(tb) - arb(tm), arb(tm) - arb(ta))))
    oA = inner_seq(S, ta, tb, N)
    oP = inner_seq(S, tm, tm, N)
    r_lo = 1 - arb(tb)
    zmax = s*(1 - arb(ta))
    ar = [0.0]*(N + 1); at = [0.0]*(N + 1)
    for n in range(1, N + 1):
        ArA, AtA, IA, ZA = oA['seq'][n - 1]
        ArP, AtP, IP, ZP = oP['seq'][n - 1]
        a1 = _fin(ArA.abs_upper()); t1 = _fin(AtA.abs_upper())
        Zq = ZA.abs_upper()
        if Zq.is_finite():
            IK = S.IKnu[n].abs_upper()
            G = IP.abs_upper()*((radA*Zq/r_lo).exp())
            t2 = _fin(AtP.abs_upper() + radA*n*IK*G*Zq/r_lo)
            a2 = _fin(ArP.abs_upper() + radA*IK*G*(zmax*zmax + n*n)/r_lo)     # (Irat zIp)' = Irat (z^2+n^2)/r
        else:
            a2 = t2 = INF
        ar[n] = min(a1, a2); at[n] = min(t1, t2)
        if ar[n] == INF or at[n] == INF:
            raise ArithmeticError("no finite inner enclosure at n=%d, t=[%g,%g]" % (n, ta, tb))
    return ar, at

# ------------------------------------------------------------------ c_n (b-row weights)
def cpass_cell(S, ya, yb, N):
    return outer_upper(S, ya, yb, N, want_kernels=False)[2]

def c_tail(S, R, N):
    """sup_{r>=R} W|grad(g_n e^{in th})|, n = 0..N (50 §3).  |K_v(w)| <= K_v(Re w), |K_v'(w)| <= -K_v'(Re w)
    (integral representation), r K_v(xr), r K_v'(xr) decreasing for xr >= 1 (50 §3); sup_th W <= sqrt6 r.
    Ratio form (no overflow): K_n(x)/|K_n(k)| = [K_0(x)/|K_0(k)|] prod_{m<n} P_m(x)/|p_m(k)|, P_m = K_{m+1}/K_m (x real)."""
    s = S.s; x = s/SQ2*R
    assert x > 1
    K0x, K1x = Kreal(x, 0), Kreal(x, 1)
    base = K0x/S.K0k.abs_lower()
    P = [K1x/K0x]
    for m in range(1, N + 2):
        P.append(1/P[-1] + 2*m/x)
    out = []
    t = base                                   # t_n = K_n(x)/|K_n(k)|
    for n in range(0, N + 1):
        if n == 0:
            v = SQ6*R*s/SQ2*P[0]*t              # |g_0'| r W <= sqrt6 R (s/sqrt2)... see below
            # g_0' = k K_0'(kr)/K_0(k): |g_0'| <= |k| K_1(x)/|K_0(k)| = s K_1(x)/|K_0(k)|
            v = SQ6*R*s*P[0]*t
        else:
            # |K_n'| <= (K_{n-1} + K_{n+1})/2 at x;  K_{n-1} = K_n / P_{n-1}, K_{n+1} = K_n P_n
            v = SQ6*(R*s*(1/P[n - 1] + P[n])/2 + n)*t
        out.append(up(v))
        t = t*P[n]/S.pk[n].abs_lower()
    return out

def c_major(s, n):
    return up(SQ6*(2*n + s*s/(arb(n) - 1)))

# ------------------------------------------------------------------ block maxima of majorants
def fmax_out(L, al, be, lo, hi, s, weighted):
    """upper bound of max_{lo<=n<=hi} e^{-L n}(al n + be) w(n), w = 1 or sqrt6(2n + s^2/(lo-1)); L>0, al>=0."""
    lo_a = arb(lo); hi_a = arb(hi)
    c = s*s/(lo_a - 1) if weighted else None
    def f(n):
        v = (-L*n).exp()*(al*n + be)
        return v*SQ6*(2*n + c) if weighted else v
    cands = [f(lo_a), f(hi_a)]
    if weighted:
        A = 2*al*L; B = L*(al*c + 2*be) - 4*al; C = L*be*c - al*c - 2*be
        disc = B*B - 4*A*C
        if disc > 0 and A > 0:
            ns = (-B + disc.sqrt())/(2*A)
        else:
            ns = None
    else:
        ns = 1/L - be/al if al > 0 else None
    if ns is None:     # crude but valid: e^{-L lo}(al hi + be) w(hi)
        v = (-L*lo_a).exp()*(al*hi_a + be)
        cands.append(v*SQ6*(2*hi_a + c) if weighted else v)
    elif not (ns < lo_a) and not (ns > hi_a):
        cands.append(f(ns))
    return max(up(v) for v in cands)

# ------------------------------------------------------------------ one cell -> reduced data
NCLIST = [2**j for j in range(0, 10)]
def work_cell(args):
    kind, ya, yb, k = args
    S = G_S
    s = S.s
    N = G_N_OUT if kind in ('o', 'ow') else G_N_IN
    cvec = G_CVEC
    def cw(n):
        return cvec[n] if n < len(cvec) else c_major(s, n)
    if kind in ('o', 'ow'):
        ar, at, _ = outer_upper(S, ya, yb, N)
        r = 1 + ball(ya, yb)[0]
    else:
        ar, at = inner_upper(S, ya, yb, N)
        r = 1 - ball(ya, yb)[0]
    rhi = up(r); rlo = float(r.lower())
    width = up(arb(yb) - arb(ya))
    wall = kind in ('ow', 'iw')
    # --- low part (Parseval), n < N_c <= 512 < N
    lowd = []; lowb = []; sd = 0.0; sb = 0.0; n = 1
    for Nc in NCLIST:
        if Nc - 1 > N:
            lowd.append(INF); lowb.append(INF); continue
        while n < Nc:
            v = ar[n]**2 + at[n]**2; sd += v; sb += v*cw(n)**2; n += 1
        lowd.append(width*math.sqrt(2*sd)); lowb.append(width*math.sqrt(2*sb))
    # --- f slot, Parseval over all n (tail by majorants)
    fd = 0.0; fb = 0.0
    for n in range(1, N + 1):
        v = (at[n]*rhi/n)**2; fd += v; fb += v*cw(n)**2
    m = N + 1; ma = arb(m)
    c3 = 2 + s*s/(ma*(ma - 1))
    rH = arb(rhi); b1 = 1/(2*NU)
    if kind in ('o', 'ow'):
        c1 = 2 + (s + 2)/ma; c2 = ma/(ma - 1)
        alpha = c1*c2/(2*NU)                       # a = alpha (r^2-1)
        a_u = alpha*(rH*rH - 1)
        b2 = (c1*c2*rH*rH + (1 + c2*s*s*rH*rH/(ma*ma))/2)/NU
        if not wall:
            x = 1/(arb(rlo)*arb(rlo)); om = 1 - x; xm = x**m
            S0 = xm/om; S1 = xm*(m - (m - 1)*x)/om**2; S2 = xm*(m*m - (2*m*m - 2*m - 1)*x + (m - 1)**2*x*x)/om**3
            tld = rH*rH*(a_u + b1/m)**2*S0
            tlb = 6*c3*c3*rH*rH*(a_u*a_u*S2 + 2*a_u*b1*S1 + b1*b1*S0)
            fI_d = width*math.sqrt(2*(fd + up(tld))); fI_b = width*math.sqrt(2*(fb + up(tlb)))
        else:   # tail <= Cst * u, u = 1/(1-x) <= r^2/(2y)
            Cd = rH*rH*(alpha*rH*rH + b1/m)**2
            Cb = 6*c3*c3*rH*rH*(2*m*m*alpha*alpha*rH**4 + 2*alpha*rH*rH*m*b1 + b1*b1)
            Cd = up(Cd*rH*rH/2); Cb = up(Cb*rH*rH/2)
            fI_d = width*math.sqrt(2*fd) + math.sqrt(2*Cd)*2*math.sqrt(width)
            fI_b = width*math.sqrt(2*fb) + math.sqrt(2*Cb)*2*math.sqrt(width)
    else:
        # |z I_n'/I_n| <= n cz for n >= m (z = kappa r, |z| <= s):
        #  (i) 39 L3 (needs delta < 1/2);  (ii) 50 §2.5: |I_{n+1}/I_n(z)| <= |z|/n when (n+1)(n+2) >= |z|^2
        #      (invariant disk of the backward recurrence), so |zI'/I| = |n + z q_n| <= n + s^2/n <= n(1 + s^2/m^2).
        cands = []
        d_ = (s*s/(4*(ma + 1))).exp() - 1
        if d_ < arb(1)/2:
            cands.append(1 + (s*s/(2*(ma + 1)))*(1 + d_)/(1 - d_)/ma)
        if ma*(ma + 1) >= s*s:
            cands.append(1 + s*s/(ma*ma))
        assert cands, "N_in too small for the r<1 tail bound"
        cz = arb(min(up(c) for c in cands))
        if not wall:
            x = rH*rH; S0 = x**m/(1 - x)
            tld = rH*rH*S0/(4*NU*NU*ma*ma); tlb = 6*c3*c3*rH*rH*S0/(4*NU*NU)
            fI_d = width*math.sqrt(2*(fd + up(tld))); fI_b = width*math.sqrt(2*(fb + up(tlb)))
        else:   # u = 1/(1-r^2) <= 1/t
            Cd = up(rH*rH/(4*NU*NU*ma*ma)); Cb = up(6*c3*c3*rH*rH/(4*NU*NU))
            fI_d = width*math.sqrt(2*fd) + math.sqrt(2*Cd)*2*math.sqrt(width)
            fI_b = width*math.sqrt(2*fb) + math.sqrt(2*Cb)*2*math.sqrt(width)
    # --- high part: per dyadic block j, integrated block max (sum of the two component maxima)
    hid = []; hib = []
    jex = N.bit_length()            # blocks j < jex contain exact modes (2^j <= N)
    # exact portions
    for j in range(0, jex):
        lo, hi = 2**j, min(2**(j + 1) - 1, N)
        mr = max(ar[lo:hi + 1]); mt = max(at[lo:hi + 1])
        mrb = max(ar[i]*cw(i) for i in range(lo, hi + 1)); mtb = max(at[i]*cw(i) for i in range(lo, hi + 1))
        hid.append([mr, mt]); hib.append([mrb, mtb])
    # majorant portions n >= m
    if kind == 'o':
        L = arb(rlo).log(); L = arb(float(L.lower()))
        J = jex
        while not (2**J >= m and arb(2**J)*L >= 4): J += 1
        for j in range(0, J):
            lo, hi = 2**j, 2**(j + 1) - 1
            if hi < m: continue
            lo2 = max(lo, m)
            vr = fmax_out(L, a_u, b2, lo2, hi, s, False); vt = fmax_out(L, a_u, b1, lo2, hi, s, False)
            vrb = fmax_out(L, a_u, b2, lo2, hi, s, True); vtb = fmax_out(L, a_u, b1, lo2, hi, s, True)
            while len(hid) <= j: hid.append([0.0, 0.0]); hib.append([0.0, 0.0])
            hid[j] = [max(hid[j][0], vr), max(hid[j][1], vt)]; hib[j] = [max(hib[j][0], vrb), max(hib[j][1], vtb)]
        lo, hi = arb(2**J), arb(2**(J + 1) - 1)
        E = (-L*lo).exp(); cJ = s*s/(lo - 1)
        Ud = (E*(a_u*hi + b2) + E*(a_u*hi + b1))*BETA[J]
        Ub = Ud*SQ6*(2*hi + cJ)
        remd = width*2*up(Ud); remb = width*2*up(Ub)
        hid = [[width*x[0], width*x[1]] for x in hid]; hib = [[width*x[0], width*x[1]] for x in hib]
    elif kind == 'i':
        rho = arb(rhi); L = -(rho.log()); L = arb(float(L.lower()))
        J = jex
        while not (2**J >= m and arb(2**J)*L >= 4): J += 1
        for j in range(0, J):
            lo, hi = 2**j, 2**(j + 1) - 1
            if hi < m: continue
            lo2 = max(lo, m)
            E = rho**lo2; w = SQ6*(2*hi + s*s/(arb(lo2) - 1))
            vr = up(E*cz/(2*NU)); vt = up(E/(2*NU))
            while len(hid) <= j: hid.append([0.0, 0.0]); hib.append([0.0, 0.0])
            hid[j] = [max(hid[j][0], vr), max(hid[j][1], vt)]
            hib[j] = [max(hib[j][0], up(w*E*cz/(2*NU))), max(hib[j][1], up(w*E/(2*NU)))]
        lo, hi = arb(2**J), arb(2**(J + 1) - 1)
        E = rho**lo; w = SQ6*(2*hi + s*s/(lo - 1))
        Ud = E*(1 + cz)/(2*NU)*BETA[J]
        remd = width*2*up(Ud); remb = width*2*up(Ud*w)
        hid = [[width*x[0], width*x[1]] for x in hid]; hib = [[width*x[0], width*x[1]] for x in hib]
    else:   # wall cells: integrate the majorant analytically (50 §4)
        hid = [[width*x[0], width*x[1]] for x in hid]; hib = [[width*x[0], width*x[1]] for x in hib]
        w0 = arb(width)
        JB = 64
        for j in range(0, JB + 1):
            lo, hi = 2**j, 2**(j + 1) - 1
            if hi < m: continue
            lo2 = arb(max(lo, m)); hia = arb(hi)
            wmax = SQ6*(2*hia + s*s/(lo2 - 1))
            if kind == 'ow':
                gam = 1/(1 + w0); cp = alpha*(2 + w0)
                def I(bb):
                    return cp*hia*_amin(w0*w0/2, 1/(lo2*gam)**2) + bb*_amin(w0, 1/(lo2*gam))
                vr, vt = I(b2), I(b1)
            else:
                f = _amin(w0, 1/(lo2 + 1))/(2*NU)
                vr, vt = cz*f, f
            while len(hid) <= j: hid.append([0.0, 0.0]); hib.append([0.0, 0.0])
            hid[j] = [hid[j][0] + up(vr), hid[j][1] + up(vt)]
            hib[j] = [hib[j][0] + up(vr*wmax), hib[j][1] + up(vt*wmax)]
        J = JB + 1
        lo = arb(2**J)
        om_ = SQ6*(4 + s*s/(lo*(lo - 1)))
        if kind == 'ow':
            gam = 1/(1 + w0); cp = alpha*(2 + w0)
            per = (2*cp/gam**2 + (b1 + b2)/gam)/lo   # term_j/beta_j <= per (unweighted); weighted: *omega*lo
            remd = up(per*BTAIL[J]); remb = up(per*lo*om_*BTAIL[J])
        else:
            per = (1 + cz)/(2*NU)/(lo + 1)
            remd = up(per*BTAIL[J]); remb = up(per*lo*om_*BTAIL[J])
    return dict(kind=kind, ya=ya, yb=yb, lowd=lowd, lowb=lowb, fd=fI_d, fb=fI_b, hid=hid, hib=hib, remd=remd, remb=remb)

def _amin(a, b):
    return a if a < b else (b if b < a else arb(min(up(a), up(b))))

def cp_cell(args):
    ya, yb, k, N = args
    c = cpass_cell(G_S, ya, yb, N)
    if any(not (v < INF) for v in c):             # fallback: sup over r >= 1+ya (c_tail), valid for the cell
        ct = c_tail(G_S, 1 + arb(ya), N)
        c = [min(a, b) for a, b in zip(c, ct)]
    return c

# ------------------------------------------------------------------ profiles (39 §4), upper bounds on a cell
C342, C134, C171, C195, C105 = arb("3.42"), arb("1.34"), arb("1.71"), arb("19.5"), arb("1.05")
def profiles(kind, ya, yb):
    y, _ = ball(ya, yb)
    if kind in ('o', 'ow'):
        r = 1 + y
        Lg = (1/((1 + r)*(1 + 2*r)**arb(1.5))).sqrt()
        Lm = (1/((1 + r)*(1 + 2*r).sqrt())).sqrt()
        if yb > 99.0 + 1e-12:
            Lg = Lg*C105; Lm = Lm*C105
        ra = r**AL
        hHg = ra/(1 + r); hSg = (C342*ra + C134)/(1 + r)
        sq = (1 + r).sqrt()
        hHm = ra/sq; hSm = (C171*(2*r)**(1 - AL)*ra/sq + C134)/sq
    else:
        r = 1 - y
        zg = 2*r - 1
        Lb = (1/((1 + r)*(1 + 2*r)**arb(1.5))).sqrt()
        Lg = zg*Lb
        ra = r**(-AL)
        hHg = zg*ra/(1 + r); hSg = zg*(C342*ra + C134)/(1 + r)
        if ya >= 0.2 - 1e-15:       # r <= 0.8: m-slot extension vanishes
            Lm = arb(0); hHm = arb(0); hSm = arb(0)
        else:
            zm = (r - arb("0.8"))/arb("0.2")
            L1 = (1/(2*arb(3).sqrt())).sqrt()
            Lm = zm*(3/r**2 + 4/r**3)*L1
            hHm = zm*C195/SQ2; hSm = hHm
    return [max(0.0, up(v)) for v in (Lg, Lm, hHg, hSg, hHm, hSm)]

# ------------------------------------------------------------------ grids
def geo(a, b, ratio, breaks=(), hmax=INF):
    pts = [a]
    while pts[-1] < b:
        pts.append(min(b, pts[-1]*ratio, pts[-1] + hmax))
    pts = sorted(set(pts + [x for x in breaks if a < x < b]))
    return list(zip(pts[:-1], pts[1:]))

# ------------------------------------------------------------------ driver
G_BACKFAC = 2
G_S = None; G_N_OUT = None; G_N_IN = None; G_CVEC = None
def _init(spec, nout, nin, ncex, cvec):
    global G_S, G_N_OUT, G_N_IN, G_CVEC
    G_S = SData(spec, max(nout, nin), ncex)
    G_N_OUT, G_N_IN, G_CVEC = nout, nin, cvec

def spec_info(spec):
    """(s_hi float for grid choices, k_hi arb for the d-half factor sqrt6 sqrt|k|)"""
    return math.sqrt(spec[1]*float(spec[2])/float(NU.mid()))*(1 + 1e-12), arb(spec[1])

def run_k(spec, A, pool_factory):
    k = spec[1]
    s_f, k_hi = spec_info(spec)
    N_out = A.nout
    N_in = max(N_out, int(math.ceil(s_f)) + 2)      # 50 §2.5 (was 0.62 s^2 in 39, needed only for L3)
    ncex = min(A.ncex, N_out)
    y0 = 1e-10
    out_cells = [('ow', 0.0, y0)] + [('o', a, b) for (a, b) in geo(y0, 101.0, A.rout, breaks=(99.0,))]
    in_cells = [('iw', 0.0, y0)] + [('i', a, b) for (a, b) in geo(y0, 0.5, A.rin, breaks=(0.2,), hmax=A.hin/s_f)]
    t0 = time.time()
    # stage 1: c_n
    Rm1 = max(80.0/s_f, 2.0)
    ccells = [(0.0, y0)] + [(a, b) for (a, b) in geo(y0, Rm1, A.rout)]
    Rb = 1 + arb(ccells[-1][1])
    pool = pool_factory(spec, N_out, N_in, ncex, None)
    cres = pool.map(cp_cell, [(a, b, k, ncex) for (a, b) in ccells], chunksize=max(1, len(ccells)//(8*A.workers)))
    pool.close(); pool.join()
    S0 = SData(spec, ncex + 2, ncex)
    ctl = c_tail(S0, Rb, ncex)
    cvec = [max([c[n] for c in cres] + [ctl[n]]) for n in range(ncex + 1)]
    tail_ok = max(ctl[n]/cvec[n] for n in range(ncex + 1))
    # stage 2: kernels
    pool = pool_factory(spec, N_out, N_in, ncex, cvec)
    cells = out_cells + in_cells
    jobs = [(kd, a, b, k) for (kd, a, b) in cells]
    # interleave expensive inner cells
    res = pool.map(work_cell, jobs, chunksize=max(1, len(jobs)//(16*A.workers)))
    pool.close(); pool.join()
    s = S0.s
    c0 = cvec[0]
    # assembly
    tab = {}
    for row in ('d', 'b'):
        for slot in ('G', 'm'):
            lst = []
            for jj, Nc in enumerate(NCLIST):
                cS = 0.0; cH = 0.0
                for R in res:
                    Lg, Lm, hHg, hSg, hHm, hSm = profiles(R['kind'], R['ya'], R['yb']) if 'prof' not in R else R['prof']
                    R['prof'] = (Lg, Lm, hHg, hSg, hHm, hSm)
                    Lp, hH, hS = (Lg, hHg, hSg) if slot == 'G' else (Lm, hHm, hSm)
                    low = R['lowd'] if row == 'd' else R['lowb']
                    if Nc > 1: cS += low[jj]*Lp
                    hi = R['hid'] if row == 'd' else R['hib']
                    blk = 0.0
                    for j in range(jj, len(hi)):
                        blk += BETA[j]*(hi[j][0] + hi[j][1])
                    blk += R['remd'] if row == 'd' else R['remb']
                    cH += blk*hH; cS += blk*hS
                if slot == 'G':
                    a0 = (s + 2)/(NU*s*s)
                else:
                    a0 = (s + 2)*2*(7/SQ2)/(NU*s*s)
                if row == 'd':
                    fac = up(SQ6*k_hi.sqrt())
                    cS_t = fac*(cS + up(a0)); cH_t = fac*cH
                else:
                    cS_t = cS + c0*up(a0); cH_t = cH
                lst.append((Nc, cS_t*SAFE, cH_t*SAFE))
            tab[(row, slot)] = lst
    fd = sum(R['fd']*R['prof'][0] for R in res); fb = sum(R['fb']*R['prof'][0] for R in res)
    a0f = (s + 2)/(2*NU*s*s)
    fac = up(SQ6*k_hi.sqrt())
    f_d = fac*(fd + up(a0f))*SAFE; f_b = (fb + c0*up(a0f))*SAFE
    return dict(k=k, spec=spec, khi=up(k_hi), s=s_f, N_in=N_in, cells=len(cells), secs=time.time() - t0, tab=tab, f_d=f_d, f_b=f_b,
                c_tail_over_sup=tail_ok, c0=c0)

class _Serial:
    def __init__(self, *a): _init(*a)
    def map(self, f, xs, chunksize=1): return [f(x) for x in xs]
    def close(self): pass
    def join(self): pass

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", default="26")
    ap.add_argument("--kmin", type=int); ap.add_argument("--kmax", type=int)
    ap.add_argument("--omega", default="0.42")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--rout", type=float, default=1.02)
    ap.add_argument("--rin", type=float, default=1.03)
    ap.add_argument("--hin", type=float, default=0.2)    # inner cells: s*width <= hin
    ap.add_argument("--nout", type=int, default=800)
    ap.add_argument("--ncex", type=int, default=800)
    ap.add_argument("--thetas", default="0.0893,0.19")
    ap.add_argument("--json")
    ap.add_argument("--shard", default=None, help="i/n: this process takes ks[i::n] (pod: one process per node/slot)")
    A = ap.parse_args()
    ks = list(range(A.kmin, A.kmax + 1)) if A.kmin is not None else [int(x) for x in A.k.split(',')]
    if A.shard:
        si, sn = (int(x) for x in A.shard.split('/')); ks = ks[si::sn]
    ths = [float(x) for x in A.thetas.split(',')]
    if A.workers > 1:
        from multiprocessing import Pool
        pf = lambda *a: Pool(A.workers, initializer=_init, initargs=a)
    else:
        pf = lambda *a: _Serial(*a)
    print("# wallblock_arb: Omega = %s, prec = %d, rout = %g, rin = %g, N_out = %d, NCEX = %d, workers = %d" %
          (A.omega, ctx.prec, A.rout, A.rin, A.nout, A.ncex, A.workers))
    allres = []; worst = {}
    specs = [('k', k, A.omega) for k in ks]
    for spec in specs:
        R = run_k(spec, A, pf)
        lab = "k = %d" % spec[1]
        print("\n=== %s  s_hi = %.3f  N_in = %d  cells = %d  %.0f s   (c tail/sup max = %.2e, c0 = %.4g)" %
              (lab, R['s'], R['N_in'], R['cells'], R['secs'], R['c_tail_over_sup'], R['c0']))
        rec = dict(spec=list(spec), s=R['s'], secs=R['secs'], f_d=R['f_d'], f_b=R['f_b'])
        for key in [('d', 'G'), ('d', 'm'), ('b', 'G'), ('b', 'm')]:
            best = {}
            for th in ths:
                v, nc = min((max(cS, cH/th), Nc) for (Nc, cS, cH) in R['tab'][key])
                best[th] = (v, nc)
            det = " ".join("%d:%.0f/%.0f" % (Nc, cS, cH) for (Nc, cS, cH) in R['tab'][key])
            print("  row %s slot %s  BEST " % key + "; ".join("theta=%.4f: %.5g (N_c=%d)" % (th, best[th][0], best[th][1]) for th in ths))
            print("      N_c:coef_S/coef_H  " + det)
            for th in ths:
                rec["%s%s@%g" % (key[0], key[1], th)] = best[th][0]
                kk = "%s%s@%g" % (key[0], key[1], th)
                worst[kk] = max(worst.get(kk, 0), best[th][0])
        print("  f slot: d-half %.5g   b %.5g" % (R['f_d'], R['f_b']))
        worst['fd'] = max(worst.get('fd', 0), R['f_d']); worst['fb'] = max(worst.get('fb', 0), R['f_b'])
        allres.append(rec)
        sys.stdout.flush()
    print("\n# MAX over k in %s:" % (("[%d,%d]" % (ks[0], ks[-1])) if A.kmin is not None else ks))
    for kk, v in sorted(worst.items()):
        print("   %-12s %.5g" % (kk, v))
    if A.json:
        json.dump(dict(args=vars(A), per_k=allres, max=worst), open(A.json, 'w'), indent=1)

if __name__ == "__main__":
    main()
