"""arb238q.py -- arb238 with the doc-244 Riccati-Q fix (centered enclosures).  (orig) arb238.py -- doc 238: RIGOROUS (python-flint arb/acb) upper bounds for the frozen-Stokes remainder constants
N0, N_g, N1, N_U of azimuthal modes m >= 1 (Lemmas 210/211/225), core or exterior layout, at given k.

Lemma 238 (doc 238 sec 1).  Output dual v in H^1_0(1,R), E(v) = ||grad v||^2.  x = log r, S = [s0, s2], p = chi_x.
  zeta := G_D q*v   (inviscid adjoint stream function: -zeta_xx + m^2 zeta = Qv := 2 p v_x + p_x v on (0,X), Dirichlet)
  exact split of the adjoint stream function  psi* = zeta + d_W + d_V:
     d_W = -(zeta_x(0) D_1 + zeta_x(X) D_R)   (D_1, D_R: homogeneous adjoint Stokes, unit x-slip at r = 1 / r = R)
     d_V : viscous remainder, ||T_V|| <= nu ||grad q[psi]||_S   (energy estimates)
  N_* <= M_*(m) [k-free] + W_*(m,k) + V_*(m,k).
  M: e_m := sup E(zeta)^1/2 <= min(P/m, 2 sqrt(Gs P));  Mg <= G_eff e_m;
     MU^2 <= [(U_S/r1)(Qm + sqrt2 e_m)]^2 + G(s0,s0) e^2 Gam_in^U + G(s2,s2) e^2 Gam_out^U,
     Qm := sup ||Qv||_{L2(S)} (Riccati certificate for small m; analytic otherwise).
  W: exact Bessel (I_m, K_m of complex argument; closed-form piece integrals from endpoint values) for m <= MB,
     energy lifting bound for m > MB.
usage: [LAY=core|ext WS=D|pol CUT=3|5 OM=0.4355 MMAX=440 MB=12 MLIST=1,2,..] python3 arb238.py k1 k2 ...
Output: per k the max over 1 <= m <= MMAX of each constant (+ argmax) and a per-m table for m in MSHOW."""
import sys, os, json, math, time
import numpy as np
from flint import arb, acb, ctx, acb_mat
ctx.prec = int(os.environ.get('PREC', 256))
HERE = os.path.dirname(os.path.abspath(__file__))
SP = '/tmp/claude-0/-home-claude/2a4c636d-049d-5764-a7fd-b24786910b13/scratchpad'
LAY = os.environ.get('LAY', 'core'); WS = os.environ.get('WS', 'D'); CUT = int(os.environ.get('CUT', 3))
MMAX = int(os.environ.get('MMAX', 440 if LAY == 'ext' else 220)); MB = int(os.environ.get('MB', 12))
MSHOW = [int(v) for v in os.environ.get('MSHOW', '1,2,3,5,10,20,50,100,200,400').split(',')]
nu = arb(2)/65; Om = arb(os.environ.get('OM', '0.4355'))
if LAY == 'core': R, r1, r2 = arb(100), arb(37), arb(50)
else: R, r1, r2 = arb(1000), arb(20), arb(24)
Rf, r1f, r2f = float(R.mid()), float(r1.mid()), float(r2.mid())
X = R.log(); s0 = r1.log(); s2 = r2.log(); L = s2 - s0
# ---------------- weights (per-cell certified sups; r > 100: stand-ins as 211/226/233)
if WS == 'D': GSJ, USJ, FARG, FARU = SP + '/d233/gs_D.json', SP + '/d225/us_3zone.json', 0.089, 1.43
else: GSJ, USJ, FARG, FARU = os.path.join(HERE, 'gs_sup_pol_k16.json'), os.path.join(HERE, 'usup209_pol_k16_1_100.json'), 8.2634, 1.3895
if WS == 'file': GSJ, USJ = os.environ['GSJ'], os.environ['USJ']   # doc 286: any weight file (final R0 = 300 rerun); FARG/FARU from env
FARG = float(os.environ.get('FARG', FARG)); FARU = float(os.environ.get('FARU', FARU))
GC = sorted([(c['r0'], c['r1'], c['Gfull']) for c in json.load(open(GSJ))['cells']])
UC = sorted([(c['r0'], c['r1'], c['Uinf_G']) for c in json.load(open(USJ))['cells']])
GEND, UEND = GC[-1][1], UC[-1][1]
def up(v): return arb(float(v))*(1 + arb(2)**-40)
def gsup(a, b):
    v = [w for (p, q, w) in GC if q > a and p < b]
    if b > GEND: v.append(FARG)
    return up(max(v))
def usup(a, b):
    v = [w for (p, q, w) in UC if q > a and p < b]
    if b > UEND: v.append(FARU)
    return up(max(v))
_gi = [0.0]
for (p, q, w) in GC: _gi.append(_gi[-1] + w*(q - p))
def gint(b):   # int_1^b g (upper)
    s = arb(0)
    for (p, q, w) in GC:
        if p >= b: break
        s += up(w)*(arb(min(q, b)) - arb(p))
    if b > GEND: s += up(FARG)*(arb(b) - arb(GEND))
    return s
def Upiece(a, b): return min(usup(a, b), gint(b))
GMAX = up(max(max(w for _, _, w in GC), FARG)); UMAX = up(max(max(w for _, _, w in UC), FARU))
gS = gsup(r1f, r2f); US = usup(r1f, r2f)
# ---------------- cut (tau = (x - s0)/L):  chi = 1 - s(tau);  p = chi_x, px, pxx as polynomials in tau (/L powers)
if CUT == 3: sd = [0, 0, 3, -2]          # smoothstep 3t^2 - 2t^3  (C^1: Delta chi jumps at r1, r2 -> see doc 238 sec 0)
else: sd = [0, 0, 0, 10, -15, 6]         # smootherstep (C^2)
sp = np.polynomial.Polynomial(sd); P1p, P2p, P3p = sp.deriv(1), sp.deriv(2), sp.deriv(3)
def pev(poly, t): return sum(arb(float(c))*t**i for i, c in enumerate(poly.coef))  # coefficients are small integers
def p_x(t): return -pev(P1p, t)/L
def px_x(t): return -pev(P2p, t)/L**2
def pxx_x(t): return -pev(P3p, t)/L**3
def boxsup(f, n=400):
    best = arb(0)
    for j in range(n):
        t = arb((j + 0.5)/n, 0.5/n); v = abs(f(t))
        u = arb(v.upper())
        if u > best: best = u
    return best
PINF = boxsup(p_x)                                         # ||p||_inf  (1.5/L or 1.875/L)
Vfun = lambda t: -(px_x(t)**2 + 2*p_x(t)*pxx_x(t))         # ||Qv||^2 = int 4p^2|v_x|^2 + V|v|^2
VPMAX = arb(0)
for j in range(800):
    t = arb((j + 0.5)/800, 0.5/800); u = Vfun(t).upper()
    if u > VPMAX: VPMAX = arb(u)
VPINT = arb(0)                                              # int_S V_+ dx (upper)
for j in range(800):
    t = arb((j + 0.5)/800, 0.5/800); u = Vfun(t).upper()
    if u > 0: VPINT += arb(u)*L/800
# r-coordinate sups on S for the viscous remainder (as 216 Lemma M / arb226): a, H, Lap, D
def chi_r(t):   # t = r ball
    tau = (t/r1).log()/L; s1v = pev(P1p, tau); s2v = pev(P2p, tau); s3v = pev(P3p, tau)
    c1 = -s1v/(L*t); c2 = (-s2v/L + s1v)/(L*t*t)           # chi', chi''
    lap = -s2v/(L*L*t*t); dlap = (-s3v/L)/(L*L*t**3) + 2*s2v/(L*L*t**3)
    return c1, c2, lap, dlap
def chisup(n=600):
    out = [arb(0)]*4; h = (r2 - r1)/n
    for j in range(n):
        t = arb((r1 + (j + arb(1)/2)*h).mid(), (h/2).upper()); c1, c2, lap, dl = chi_r(t)
        for i, v in enumerate((c1, arb(max(abs(c2).upper(), abs(c1/t).upper())), lap, dl)):
            u = arb(abs(v).upper())
            if u > out[i]: out[i] = u
    return out
CA, CH, CL, CD = chisup()
# ---------------- Green function diagonal, harmonic-extension integrals
def Gdiag(m, x): return (m*x).sinh()*(m*(X - x)).sinh()/(m*(m*X).sinh())
def Gs(m):
    v = [Gdiag(m, s0), Gdiag(m, s2)]
    if s0 < X/2 < s2: v.append(arb(1)/(2*m))
    return max(u.upper() for u in v)
def zones_x(cells, lo, hi, far, key=None):   # r-cells -> x-zones inside (lo, hi) (x-coords), weight upper
    out = []
    for (p, q, w) in cells:
        a, b = max(math.log(p), lo), min(math.log(q), hi)
        if b > a: out.append((a - 1e-12, b + 1e-12, w))
    e = math.log(cells[-1][1])
    if hi > e: out.append((max(lo, e), hi, far))
    return out
def Jexp(c, a, b):
    if c == 0: return b - a
    return ((c*b).exp() - (c*a).exp())/c
X_f, s0f, s2f = float(X.mid()), float(s0.mid()), float(s2.mid())
GZ_in = zones_x(GC, 0.0, s0f, FARG); GZ_out = zones_x(GC, s2f, X_f, FARG)
def Geff2(m):
    m = arb(m); den = (2*m*s0).sinh(); a_in = arb(0)
    for (a, b, w) in GZ_in: a_in += up(w)**2*((2*m*arb(b)).sinh() - (2*m*arb(a)).sinh())/den
    den2 = (2*m*(X - s2)).sinh(); a_out = arb(0)
    for (a, b, w) in GZ_out:
        ya, yb = X - arb(b), X - arb(a); a_out += up(w)**2*((2*m*yb).sinh() - (2*m*ya).sinh())/den2
    return max((gS**2).upper(), a_in.upper(), a_out.upper())
# U zones outside S (x-coords): U <= min(Uinf, int g); cells split coarsely (<= ~200 pieces) with sup weights
def Uzones(lo, hi, npc=160):
    xs = np.linspace(lo, hi, npc + 1); out = []
    for i in range(npc):
        a, b = math.exp(xs[i]), math.exp(xs[i+1]); out.append((xs[i] - 1e-12, xs[i+1] + 1e-12, Upiece(a*(1-1e-12), b*(1+1e-12))))
    return out
UZ_in = Uzones(0.0, s0f); UZ_out = Uzones(s2f, X_f)
def GamH(m, U):   # Hessian of harmonic extensions; U=True: U-weighted, else unweighted
    m_ = arb(m); s = (m_*s0).sinh(); t_in = arb(0)
    for (a, b, w) in UZ_in:
        A, B = arb(a), arb(b); ww = w**2 if U else arb(1)
        t_in += ww*((m_ - 1)**2*Jexp(2*m_ - 2, A, B) + (m_ + 1)**2*Jexp(-2*m_ - 2, A, B))
    t_in *= m_**2/s**2
    sp_ = (m_*(X - s2)).sinh(); t_out = arb(0)
    for (a, b, w) in UZ_out:
        ya, yb = X - arb(b), X - arb(a); ww = w**2 if U else arb(1)
        t_out += ww*((m_ + 1)**2*Jexp(2*m_ + 2, ya, yb) + (m_ - 1)**2*Jexp(2 - 2*m_, ya, yb))
    t_out *= m_**2*(-2*X).exp()/sp_**2
    return t_in, t_out
# ---------------- Riccati certificate: mu >= sup (int_S Pc|v_x|^2 + Vc|v|^2)/E(v)  (v harmonic outside S)
#   form mu E - (...) >= int_S (mu - Pc)|v_x|^2 + (mu m^2 - Vc)|v|^2 + mu din|v(s0)|^2 + mu dout|v(s2)|^2 >= 0  if a
#   continuous piecewise-linear y (in x) has  (mu m^2 - Vc - y_x)(mu - Pc) - y^2 >= 0 on every cell, y(s0) <= mu din,
#   y(s2) >= -mu dout  (integration by parts; doc 238 sec 2.2).  y from an RK4 Riccati shot; the check is arb on cell balls.
def riccati(m, Pcf, Vcf, Pca, Vca, pmax, tol=2e-3):
    Lf = float(L.mid()); din = m/math.tanh(m*s0f); dout = m/math.tanh(m*(X_f - s2f))
    GR = {}
    def grids(n):
        if n not in GR:
            t = np.arange(2*n + 1)/(2*n); GR[n] = (np.array([Pcf(v) for v in t]), np.array([Vcf(v) for v in t]))
        return GR[n]
    def shoot(mu, eta=0.0, n=4000):
        Pg, Vg = grids(n); h = 1.0/n; y = mu*din*(1 - 1e-12); ys = [y]
        A_ = Lf*(mu*m*m - Vg - eta); B_ = Lf/(mu - Pg)
        for i in range(n):
            j = 2*i
            k1 = A_[j] - B_[j]*y*y; y2 = y + h/2*k1; k2 = A_[j+1] - B_[j+1]*y2*y2; y3 = y + h/2*k2
            k3 = A_[j+1] - B_[j+1]*y3*y3; y4 = y + h*k3; k4 = A_[j+2] - B_[j+2]*y4*y4
            y += h/6*(k1 + 2*k2 + 2*k3 + k4); ys.append(y)
            if not (y > -1e9) or not math.isfinite(y): return False, None
        return y >= -mu*dout, ys
    lo = pmax*(1 + 1e-9); hi = max(2*lo, 1.0)
    if shoot(lo)[0]: hi = lo
    else:
        while not shoot(hi)[0]: hi *= 2
        for _ in range(40):
            mid = (lo + hi)/2
            if shoot(mid)[0]: hi = mid
            else: lo = mid
    for fac in (1 + tol, 1 + 3*tol, 1 + 10*tol, 1.05, 1.15):
        mu = hi*fac; eta = 0.5*(mu - hi)*m*m
        for n in (4000, 20000):
            ok, ys = shoot(mu, eta, n)
            if ok and cert(mu, m, ys, Pca, Vca): return mu
    return None
def cert(mu, m, ys, Pca, Vca):
    n = len(ys) - 1; mu = arb(mu); mm = arb(m)
    if not (arb(ys[0]) <= mu*mm*(mm*s0).cosh()/(mm*s0).sinh()) or not (arb(ys[-1]) >= -mu*mm*(mm*(X - s2)).cosh()/(mm*(X - s2)).sinh()):
        return False
    for i in range(n):
        t = arb((i + 0.5)/n, 0.5/n); ya, yb = ys[i], ys[i+1]
        yball = arb((ya + yb)/2, abs(yb - ya)/2*(1 + 1e-12) + 1e-300)
        slope = (arb(yb) - arb(ya))*n/L                       # y_x on the cell (exact for the linear interpolant)
        Pp = mu - Pca(t)
        if not Pp > 0: return False
        if not (mu*mm*mm - Vca(t) - slope)*Pp - yball**2 > 0: return False
    return True
_Lf = lambda: float(L.mid())
def _pf(t): return -np.polyval(P1p.coef[::-1], t)/_Lf()
def _pxf(t): return -np.polyval(P2p.coef[::-1], t)/_Lf()**2
def _pxxf(t): return -np.polyval(P3p.coef[::-1], t)/_Lf()**3
def _cpoly(coefs, scale):   # doc 244: centered (mean-value) ball enclosure of scale*sum c_i t^i  (fixes the CUT=5 Q certificate)
    c = [arb(float(v)) for v in coefs]; d = [arb(float(v)) for v in np.polynomial.Polynomial(coefs).deriv().coef]
    def f(t):
        mm = arb(t.mid()); r = arb(t.rad()); val = sum(ci*mm**i for i, ci in enumerate(c))
        return scale*(val + arb(0, 1)*r*abs(sum(di*t**i for i, di in enumerate(d))))
    return f
_P4c = _cpoly((4*P1p*P1p).coef, 1/L**2); _PVc = _cpoly((-(P2p*P2p + 2*P1p*P3p)).coef, 1/L**4)
def riccati_Q(m):   # Qm^2 : Pc = 4p^2, Vc = V   (doc 244: centered enclosures in the arb check)
    mu = riccati(m, lambda t: 4*_pf(t)**2, lambda t: -(_pxf(t)**2 + 2*_pf(t)*_pxxf(t)),
                 _P4c, _PVc, 4*float(PINF.upper())**2)
    return (math.sqrt(mu), mu) if mu else (None, None)
def riccati_e(m, t):  # e_m <= mu(t):  Pc = |p|/t, Vc = t|p|   (|B| <= sup int |p|(t|w|^2 + |w_x|^2/t) / E)
    return riccati(m, lambda s: abs(_pf(s))/t, lambda s: t*abs(_pf(s)), lambda s: abs(p_x(s))/t, lambda s: t*abs(p_x(s)),
                   float(PINF.upper())/t)
def Qbound(m):
    b_a = max((4*PINF**2).upper(), (VPMAX/m**2).upper())
    b_b = (4*PINF**2 + arb(Gs(m))*VPINT).upper()
    best = min(b_a, b_b); tag = 'an'
    if best > (4*PINF**2).upper()*(1 + 1e-6) and m <= int(os.environ.get('MRIC', 30)):
        q, mu = riccati_Q(m)
        if q is not None and arb(mu) < best: best = arb(mu).upper(); tag = 'ric'
    return arb(best).sqrt(), tag
# ---------------- main part per m
def slip_kernel(m, sig, n=240):
    """|zeta(sig)| <= sqrt(||p g||^2 + ||p g_x||^2/m^2) E(v)^1/2,  g = G(sig, .) on S  (zeta(sig) = int_S p (g v_x - g_x v))"""
    m_ = arb(m); A2 = arb(0); B2 = arb(0); sh = (m_*X).sinh()
    for j in range(n):
        tb = arb((j + 0.5)/n, 0.5/n); x = s0 + L*tb; pv = p_x(tb)
        if sig is s2: g = (m_*x).sinh()*(m_*(X - s2)).sinh()/(m_*sh); gx = (m_*x).cosh()*(m_*(X - s2)).sinh()/sh
        else: g = (m_*s0).sinh()*(m_*(X - x)).sinh()/(m_*sh); gx = -(m_*s0).sinh()*(m_*(X - x)).cosh()/sh
        A2 += arb((pv*g)**2).upper()*L/n; B2 += arb((pv*gx)**2).upper()*L/n
    return (A2 + B2/m_**2).sqrt()
ME = int(os.environ.get('ME', 12))
def e_bound(m):
    e = arb(min(U_(PINF/m), U_(2*(arb(Gs(m))*PINF).sqrt()))); tag = 'an'
    if m <= ME:
        for fac in (0.7, 1.0, 1.4):
            mu = riccati_e(m, fac*(3.0 + m))
            if mu is not None and arb(mu) < e: e = arb(mu); tag = 'ric'
    return e, tag
def main_part(m):
    e, etag = e_bound(m); Q, tag = Qbound(m)
    Ge = arb(Geff2(m)).sqrt()
    G0, G2 = Gdiag(m, s0), Gdiag(m, s2)
    tiU, toU = GamH(m, True); ti1, to1 = GamH(m, False)
    Sloc = (Q + arb(2).sqrt()*e)/r1
    MU = ((US*Sloc)**2 + G0*e**2*tiU + G2*e**2*toU).sqrt()
    M1 = (Sloc**2 + G0*e**2*ti1 + G2*e**2*to1).sqrt()
    z0 = arb(min(U_(G0.sqrt()*e), U_(slip_kernel(m, s0)))); z2 = arb(min(U_(G2.sqrt()*e), U_(slip_kernel(m, s2))))
    sl1 = z0*m/(m*s0).sinh(); slR = z2*m/(m*(X - s2)).sinh()
    return dict(M0=e, Mg=Ge*e, M1=M1, MU=MU, Q=Q, Qtag=tag + '/' + etag, Ge=Ge, sl1=sl1, slR=slR)
def env_dec(zs):   # nonincreasing envelope (in x) of zone weights: w^(x) = max_{y >= x} w(y)
    out = []; cur = 0.0
    for (a, b, w) in sorted(zs, key=lambda z: -z[0]): cur = max(cur, w); out.append((a, b, cur))
    return out
def env_inc(zs):  # nondecreasing envelope: w^(x) = max_{y <= x} w(y)
    out = []; cur = 0.0
    for (a, b, w) in sorted(zs, key=lambda z: z[0]): cur = max(cur, w); out.append((a, b, cur))
    return out
def tail_main(mt):
    """majorants valid for all m >= mt (each factor nonincreasing in m; doc 238 sec 2.5)"""
    global GZ_in, GZ_out
    sv = (GZ_in, GZ_out); GZ_in, GZ_out = env_dec(GZ_in), env_inc(GZ_out)
    Ge = arb(Geff2(mt)).sqrt(); GZ_in, GZ_out = sv
    m = arb(mt); e = PINF/m; Q = arb(max((4*PINF**2).upper(), (VPMAX/m**2).upper())).sqrt(); Y = X - s2
    cin = (1 - (-2*m*s0).exp())**2; cout = (1 - (-2*m*Y).exp())**2
    oin = PINF**2/r1**2/cin + PINF**2*(m + 1)/(4*m*(m*s0).sinh()**2)
    oout = PINF**2*(m + 1)/(m*r2**2*cout) + PINF**2*(m - 1)**2*Y*2*(-2*X).exp()/(m*(m*Y).sinh()**2)
    Sloc = (Q + arb(2).sqrt()*e)/r1
    MU = ((US*Sloc)**2 + UMAX**2*(oin + oout)).sqrt(); M1 = (Sloc**2 + oin + oout).sqrt()
    z = (1/(2*m)).sqrt()*e
    return dict(M0=e, Mg=Ge*e, M1=M1, MU=MU, sl1=z*m/(m*s0).sinh(), slR=z*m/(m*Y).sinh())
# ---------------- viscous remainder
def visc(m, k):
    Ok = Om*k; sq = (2*nu*Ok).sqrt(); cc = (2*CH + CL + CD*r2/m)
    V0 = nu*(2*CA/sq + cc/Ok); V1 = 2*CA + nu*cc/sq
    return dict(V0=V0, Vg=GMAX*V0, V1=V1, VU=UMAX*V1)
# ---------------- wall slip solutions: exact (Bessel) and crude (energy lifting)
def lift_norms(m, k, wall):
    """rigorous bounds on ||w grad D||, ||w Hess D|| for the unit x-slip solution at wall ('in': r=1, 'out': r=R)
       via D = e + dt, e = cubic lifting on a layer of width l, dt in H^2_0 by the energy estimate (doc 238 sec 2.4)."""
    Ok = Om*k; best = None
    c1, c2, c3 = arb(2)/15, arb(1)/105, arb(4)   # e = l t(1-t)^2: int e'^2 = 2l/15, int e^2 = l^3/105, int e''^2 = 4/l
    for fl in (0.5, 1, 2, 4, 8):
        l = arb(fl)*(nu/Ok).sqrt()
        if wall == 'in': rlo, rhi, sc = arb(1), 1 + l, arb(1)
        else: rlo, rhi, sc = R - l, R, 1/R
        # unit-normalised profile s(1-s/l)^2 (slope 1) times sc; norms in r dr with rlo <= r <= rhi
        E1 = sc**2*l*c1; E0 = sc**2*l**3*c2; E2 = sc**2*c3/l      # int e'^2, int e^2, int e''^2 (ds)
        gr2 = rhi*E1 + m*m*E0/rlo                                  # ||grad e||^2
        lap = (rhi*(E2.sqrt() + E1.sqrt()/rlo + m*m*E0.sqrt()/rlo**2)**2)   # ||Delta e||^2 (triangle)
        hes2 = lap + (1 if wall == 'in' else 0)                  # ||Hess e||^2 = ||Delta e||^2 + [F]; [F] = +1 (r=1), -1/R^2 (r=R)
        Eh = (Ok*gr2 + nu*lap).sqrt()
        dgr = arb(2).sqrt()*Eh/Ok.sqrt(); dlap = arb(2).sqrt()*Eh/nu.sqrt()
        if wall == 'in': gw, uw = gsup(1.0, float(rhi.upper())), min(usup(1.0, float(rhi.upper())), gint(float(rhi.upper())))
        else: gw, uw = gsup(float(rlo.lower()), Rf), usup(float(rlo.lower()), Rf)
        cand = dict(g0=gr2.sqrt() + dgr, gg=gw*gr2.sqrt() + GMAX*dgr, h1=hes2.sqrt() + dlap, hU=uw*hes2.sqrt() + UMAX*dlap)
        if best is None or cand['hU'] < best['hU']: best = cand
    return best
def bessel_norms(m, k):
    """exact unit-slip solutions D1 (r=1) and DR (r=R): D = A r^m + B r^-m + C I_m(kr)/I_m(kR) + E K_m(kr)/K_m(k).
       piece integrals from endpoint values (doc 238 sec 2.3):  int|grad D|^2 r dr = Re[r phib phi' + 2 r phib' Z + r Zb Z'],
       int|Hess D|^2 r dr = |k|^4 (nu/Om k) [r Im(Zb Z')] + [F],  F = -|D'|^2 + 2 m^2 Re(Db D')/r - m^2 |D|^2/r^2."""
    kap0 = (acb(0, Om*k)/nu).sqrt(); kap = acb(kap0.real.mid(), kap0.imag.mid())   # exact point (arb Bessel on balls is loose)
    Ok = (nu*kap**2).imag; xk = float(kap.real.mid())      # effective Omega k of the point kappa (rel. diff ~ 2^-prec)
    IR, K1 = (kap*R).bessel_i(m), kap.bessel_k(m)
    def basis(r):
        r = arb(r); z = kap*r
        Im_, Im1 = z.bessel_i(m), z.bessel_i(m + 1); Km_, Km1 = z.bessel_k(m), z.bessel_k(m + 1)
        Ip = Im1 + m/z*Im_; Kp = -Km1 + m/z*Km_
        return [acb(r**m), acb(r**(-m)), Im_/IR, Km_/K1], [acb(m*r**(m - 1)), acb(-m*r**(-m - 1)), kap*Ip/IR, kap*Kp/K1]
    b1, d1 = basis(1.0); bR, dR = basis(Rf)
    Mx = acb_mat([b1, d1, bR, dR])
    sol1 = Mx.solve(acb_mat([[0], [1], [0], [0]])); solR = Mx.solve(acb_mat([[0], [0], [0], [1/R]]))
    c1 = [sol1[i, 0] for i in range(4)]; cR = [solR[i, 0] for i in range(4)]
    dl = 0.25/xk; pts = [1 + j*dl for j in range(41)]
    t = 10/xk
    while t < 80/xk: t *= 1.5; pts.append(1 + min(t, 80/xk))
    mid = [v for v in np.geomspace(pts[-1], Rf - 80/xk, 30)[1:-1]] if Rf - 80/xk > pts[-1]*1.01 else []
    outer = sorted([Rf - 80/xk*(1.5**-i) for i in range(6)] + [Rf - j*dl for j in range(40, -1, -1)])
    pts = sorted(set([round(v, 12) for v in pts + mid + outer if 1 <= v <= Rf]))
    vals = [basis(r) for r in pts]
    def ev(c, bd, r):
        (b, d) = bd; phi = c[0]*b[0] + c[1]*b[1]; phip = c[0]*d[0] + c[1]*d[1]
        Z = c[2]*b[2] + c[3]*b[3]; Zp = c[2]*d[2] + c[3]*d[3]
        r = arb(r); D = phi + Z; Dp = phip + Zp
        g = (r*(phi.conjugate()*phip + 2*phip.conjugate()*Z + Z.conjugate()*Zp)).real
        h = abs(kap)**4*(nu/Ok)*(r*(Z.conjugate()*Zp)).imag + (-abs(Dp)**2 + 2*m*m*(D.conjugate()*Dp).real/r - m*m*abs(D)**2/r**2)
        return g, h
    out = {}
    for tag, c in (('1', c1), ('R', cR)):
        E = [ev(c, vals[i], pts[i]) for i in range(len(pts))]
        G0 = arb(0); Gg = arb(0); H1 = arb(0); HU = arb(0)
        for i in range(len(pts) - 1):
            a, b = pts[i], pts[i+1]; dg = E[i+1][0] - E[i][0]; dh = E[i+1][1] - E[i][1]
            # piece integrals are >= 0 mathematically; keep the balls (their radii are checked by the caller)
            G0 += dg; H1 += dh; Gg += gsup(a, b)**2*dg; HU += Upiece(a, b)**2*dh
        out[tag] = {q: arb(max(0.0, float(v.upper()))).sqrt() if float(v.rad()) <= 1e-8*float(abs(v).upper()) + 1e-300 else arb('nan')
                    for q, v in (('g0', G0), ('gg', Gg), ('h1', H1), ('hU', HU))}
    return out
def wall(m, k, mp):
    if m <= MB:
        p0 = ctx.prec; bp = p0
        while True:
            try:
                ctx.prec = bp; B = bessel_norms(m, k)
                if all(v.is_finite() and float(v.rad()) <= 1e-8*float(abs(v).upper()) + 1e-300 for d in B.values() for v in d.values()): break
            except ZeroDivisionError: pass
            bp *= 2
            if bp > 16384: raise RuntimeError('Bessel precision escalation failed')
        ctx.prec = p0; n1, nR = B['1'], B['R']; how = 'bes' if bp == p0 else f'bes{bp}'
    else:
        n1, nR = lift_norms(m, k, 'in'), lift_norms(m, k, 'out'); how = 'lift'
    s1, sR = mp['sl1'], mp['slR']
    return dict(W0=s1*n1['g0'] + sR*nR['g0'], Wg=s1*n1['gg'] + sR*nR['gg'], W1=s1*n1['h1'] + sR*nR['h1'],
                WU=s1*n1['hU'] + sR*nR['hU'], how=how)
def U_(v): return float(arb(v).upper())
if __name__ == '__main__':
    ks = sys.argv[1:] or ['120']
    print(f"# arb238 LAY={LAY} WS={WS} CUT={CUT} OM={float(Om.mid())} MMAX={MMAX} MB={MB}  P_inf={U_(PINF):.4f} Vmax+={U_(VPMAX):.1f}"
          f" intV+={U_(VPINT):.1f} gS={U_(gS):.4f} US={U_(US):.4f} gmax={U_(GMAX):.4f} Umax={U_(UMAX):.4f}"
          f"  chi: a={U_(CA):.4f} H={U_(CH):.4f} L={U_(CL):.4f} D={U_(CD):.4f}", flush=True)
    t0 = time.time(); MP = {m: main_part(m) for m in range(1, MMAX + 1)}
    print(f"# main parts m=1..{MMAX} in {time.time()-t0:.1f}s; Riccati Q for m in {[m for m in MP if MP[m]['Qtag'].startswith('ric')]}, Riccati e for m in {[m for m in MP if MP[m]['Qtag'].endswith('ric')]}", flush=True)
    TL = tail_main(MMAX + 1)
    print(f"# tail m >= {MMAX+1} (monotone majorants, doc 238 sec 2.5): M0<={U_(TL['M0']):.4f} Mg<={U_(TL['Mg']):.4f} M1<={U_(TL['M1']):.4f} MU<={U_(TL['MU']):.4f}", flush=True)
    for k in ks:
        kk = arb(k); t1 = time.time(); best = {}; rows = []
        for m in range(1, MMAX + 1):
            mp = MP[m]; vs = visc(m, kk); w = wall(m, kk, mp)
            N = dict(N0=mp['M0'] + w['W0'] + vs['V0'], Ng=mp['Mg'] + w['Wg'] + vs['Vg'],
                     N1=mp['M1'] + w['W1'] + vs['V1'], NU=mp['MU'] + w['WU'] + vs['VU'])
            for q in N:
                if q not in best or U_(N[q]) > best[q][0]: best[q] = (U_(N[q]), m)
            if m in MSHOW:
                rows.append(f"  m={m:4d} N0<={U_(N['N0']):.4f} (M {U_(mp['M0']):.4f} W {U_(w['W0']):.1e} V {U_(vs['V0']):.1e})"
                            f" Ng<={U_(N['Ng']):.4f} (M {U_(mp['Mg']):.4f} W {U_(w['Wg']):.1e} V {U_(vs['Vg']):.1e})"
                            f" N1<={U_(N['N1']):.4f} NU<={U_(N['NU']):.4f} (M {U_(mp['MU']):.4f} W {U_(w['WU']):.3f} V {U_(vs['VU']):.3f})"
                            f" Q={U_(mp['Q']):.2f}[{mp['Qtag']}] Ge={U_(mp['Ge']):.3f} sl={U_(mp['sl1']):.1e}/{U_(mp['slR']):.1e} {w['how']}")
        mt = MMAX + 1; vt = visc(mt, kk); wt = wall(mt, kk, TL)
        NT = dict(N0=TL['M0'] + wt['W0'] + vt['V0'], Ng=TL['Mg'] + wt['Wg'] + vt['Vg'], N1=TL['M1'] + wt['W1'] + vt['V1'], NU=TL['MU'] + wt['WU'] + vt['VU'])
        for q in NT:
            if U_(NT[q]) > best[q][0]: best[q] = (U_(NT[q]), f'>={mt}')
        rows.append(f"  tail m>={mt}: " + ' '.join(f"{q}<={U_(NT[q]):.4f}" for q in NT))
        print(f"k={k} " + ' '.join(f"{q}<={best[q][0]:.4f}(m={best[q][1]})" for q in ('N0', 'Ng', 'N1', 'NU')) + f"  [{time.time()-t1:.1f}s]", flush=True)
        for r in rows: print(r, flush=True)
