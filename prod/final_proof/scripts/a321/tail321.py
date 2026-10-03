"""321 PIECE 1: far-field asymptotic expansion of the 312 street-model harmonics y_k(s), k = 1..KC, as s = x - R0 -> inf.

Model = street312's equations VERBATIM (k != 0, y units, y = yt/W):
    y_k' + gam_k y_k + C_k(x)[(S_k y_k)(x) - ell_k(x) y_k(x)] = Q_k(y),        C_k = M_k(x)/|ell_k(x)|
    x y_0' + mu0 y_0 = (R0 x)^{1/2} Q_0(y)
S_k = exact non-causal BS kernel (sources on x' >= R0), ell_k its frozen-x local value (see 321_TAIL_ASYMP.md §1).

Expansion (321 §2-§4):  y_k(s) = y_k^E(s) + e^{-i th_k s} h_k(s)
  y_k^E : Oseen-wave sector = EXACT local ODE system (ode_E: all Reynolds orders, k=0 inside, self-consistent BS local rate
          rho*); Picard exponential sums (esector) are used ONLY for the memory data at s'=0 (not converged at large s).
  h_k   : BS MEMORY wave. Forcing g_k = -C_k e^{i th_k s} mem_k(x), mem_k = upstream memory of the sources at x' ~ R0
          (closed form via complex erfcx; Watson: mem ~ x^{3/2}/s for odd k, ~ x^{5/2}/s^3 for even k), and
          h_k = sum_{n<N} h_(n), h_(0) = g/Dt, h_(n) = -h_(n-1)'/Dt, Dt = gam_k - i th_k - C_k ell_k.
  y_0   : x^{-mu0}[R0^{mu0} A0 + int_{R0}^x x'^{mu0-1}(R0 x')^{1/2} Q_0 dx']  (exact quadrature of the E-sector source).
Remainder: explicit bound terms printed per k (§5 of the doc); float evaluation => IND unless ARB=1 (python-flint for the
closed-form leading terms only).

usage: python3 tail321.py X1 [X2 ...]          (x values; s = x - R0)
env:   TRACE_JSON (trace242 json at R = R0) | A1 A2 A3 A4 G1 OMEGA ; R0 KC CN KAP0 MU0 A0 NR (Picard order) NH (h terms)
       XIGRID=cont|code (continuum xi integrals or street312's xi grid with NXI) NXI ; OUT (json)
"""
import os, sys, json, math, numpy as np
from scipy.special import wofz
from scipy.integrate import quad
env = lambda k, d: type(d)(os.environ.get(k, d))
nu = 2/65; R0 = env('R0', 300.0); KC = env('KC', 8); CN = env('CN', 0.146); KAP0 = env('KAP0', 0.01511); MU0 = env('MU0', 1.0)
A0 = env('A0', 0.0); NR = env('NR', 3); NH = env('NH', 3); S_REF = env('S_REF', math.sqrt(2/65*300.0)); XIGRID = env('XIGRID', 'cont'); NXI = env('NXI', 160); ARB = env('ARB', 0)
Om = env('OMEGA', 0.4392314457); g1 = env('G1', 3.962e-3)
amp = {1: env('A1', 0.2228), 2: env('A2', 1.445e-3), 3: env('A3', 3.05e-5), 4: env('A4', 3.8e-7)}
TJ = os.environ.get('TRACE_JSON', '')
if TJ:
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'a346')); from traceprop346 import load_trace
    _tp = load_trace(TJ, R0, verbose=False); amp = {k: a for k, a in _tp['amp'].items() if k <= KC}; g1 = _tp['g1']; Om = _tp['Om']   # 346
assert g1 > 0, 'gamma_1 <= 0: no Oseen-wave decay (Lemma E fails); expansion meaningless'
CJ1, CJ2 = 0.43, 0.15; s_w, eps, M1 = 0.10, 0.155, 1.625e-2; Mn = M1/eps
# ---------------- street312 model functions (verbatim) ----------------
lamp = lambda k: (1-np.sqrt(1+4j*nu*abs(k)*Om))/(2*nu)
th = lambda k: 0.0 if k == 0 else (lamp(k).imag if k > 0 else -lamp(k).imag)
gam = lambda k: 0.0 if k == 0 else (g1 if abs(k) == 1 else -lamp(k).real)
Cb = (math.pi/0.125)**0.25/math.sqrt(2); pre = Cb/math.sqrt(R0); deta = 0.71/math.sqrt(nu*R0)
def Lam(l):
    L = lamp(l); c = abs(1-eps-2*nu*L); Ml = M1*abs(lamp(1))/abs(L); return abs(L)*(1+eps/c)+Ml/c+2.0*gam(l)
Cold = lambda j: pre*(abs(lamp(j))+deta); Cnew = lambda l: pre*(Lam(l)+deta); cJ = lambda j: CJ1 if abs(j) == 1 else CJ2
def aj(j):
    j = abs(j)
    if j in amp: return amp[j]
    m0 = max(amp); a = amp[m0]
    for m in range(m0+1, j+1): a = CJ2*(Cold(1)+Cold(m-1))*amp[1]*a/(m*g1+(-lamp(m).real))
    return a
sig = lambda k: (abs(lamp(k))+Mn*abs(lamp(1))/abs(lamp(k)))*s_w*1.25
def beta(j, l):
    if j == 0 and l == 0: return 0.0
    if j == 0: return -sig(l)/2
    if l == 0: return -sig(j)/2
    if j == -l: return -KAP0*CN/2*(cJ(j)*(Cold(abs(j))+Cnew(abs(j))))/(cJ(1)*(Cold(1)+Cnew(1)))
    return -0.25*(cJ(j)*(Cold(abs(j))+Cnew(abs(l)))+cJ(l)*(Cold(abs(l))+Cnew(abs(j))))
Mk = lambda k, x: M1*abs(lamp(1))/abs(lamp(k))*(200.0/x)**0.5
def QP(k, x, xp, q):
    """Q_k(x,q) and P_k(x',q) of street312.nl_rows (odd k: Gaussian profile; even k: x q b)."""
    b2r, b2f = nu*x, nu*xp
    Q = np.sqrt(2*np.pi*b2r)*np.exp(-b2r*q*q/2)*(.5+b2r*q*q/2); P = 2*np.sqrt(np.pi*b2f)*np.exp(-b2f*q*q)
    if k % 2 == 0: Q = Q*q*np.sqrt(b2r); P = P*q*np.sqrt(b2f)
    return Q, P
# xi integration: continuum (adaptive) or street312's grid
_xg = np.unique(np.concatenate([np.logspace(-4, -1.3, NXI//3), np.linspace(0.05, 3.0, NXI-NXI//3)])); _wg = np.gradient(_xg)
def xint(f, s_scale=None):
    """int_0^inf f(q) dq.  cont: Gauss-Laguerre in q*s_scale (for e^{-q s} integrands) + adaptive remainder; code: 312 grid."""
    if XIGRID == 'code': return np.sum(_wg*f(_xg))
    if s_scale:
        v, w = np.polynomial.laguerre.laggauss(80); q = v/s_scale
        return np.sum(w*np.exp(v)*f(q))/s_scale        # f already contains e^{-q s}
    b = math.sqrt(nu*R0); qmax = 8.0/b; e = np.linspace(0, qmax, 33); v, w = np.polynomial.legendre.leggauss(40)
    q = (0.5*(e[1:]-e[:-1])[:, None]*(v[None, :]+1)+e[:-1, None]).ravel(); ww = (0.5*(e[1:]-e[:-1])[:, None]*w[None, :]).ravel()
    return np.sum(ww*f(q))      # all non-e^{-qs} integrands carry e^{-1.5 nu x q^2}, x >= R0  => truncation < e^{-96}
from functools import lru_cache
def ell(k, x): return _ell(k, float(x), XIGRID)
@lru_cache(maxsize=None)
def _ell(k, x, grid):
    t = th(k); return xint(lambda q: (lambda QPr: QPr[0]*QPr[1])(QP(k, x, x, q))*(1j*t/(t*t+q*q)))
C = lambda k, x: Mk(k, x)/abs(ell(k, x))
erfcx = lambda z: wofz(1j*z)
# ---------------- E sector: exponential sums ----------------
def esector(nr=NR, drop=1e-15):
    """y_k^E = sum c e^{mu s} (k = -KC..KC, k != 0), Picard in the local quadratic ODE y' + gam y = Q_k (j,l != 0, l != -j),
    homogeneous coefficient fixed by y_k^E(0) = a_k (trace). Returns dict k -> list[(c, mu)]."""
    ks = [k for k in range(-KC, KC+1) if k]
    Y = {k: [(aj(k)+0j, -gam(k)+0j, sig(k))] for k in ks}
    for it in range(nr):
        Yn = {}
        for k in ks:
            part = {}
            for j in ks:
                l = k-j
                if l not in Y or l == 0 or l == -j: continue
                bt = beta(j, l); dth = th(j)+th(l)-th(k)
                for c1, m1, w1 in Y[j]:
                    for c2, m2, w2 in Y[l]:
                        mu = m1+m2+1j*dth; c = bt*c1*c2
                        if abs(c) < drop: continue
                        key = (round(mu.real, 12), round(mu.imag, 12), round(w1+w2, 12)); part[key] = part.get(key, 0)+c/(mu+gam(k))
            terms = [(v, complex(kk[0], kk[1]), kk[2]) for kk, v in part.items() if abs(v) > drop]
            Yn[k] = [(aj(k)-sum(t[0] for t in terms), -gam(k)+0j, sig(k))]+terms
        Y = Yn
    return Y
def ev(terms, s, y0=None, Y0=None, k=None):
    """y^E(s). With (y0, Y0 = int_0^s y0, k): slow k=0 factor exp(-sw Y0) per term and the quasi-static slaved denominator
    (mu+gam_k)/(mu+gam_k+(sig_k-sw) y0) for slaved terms (homogeneous term: sw = sig_k, exact)."""
    if y0 is None: return sum(t[0]*np.exp(t[1]*s) for t in terms)
    out = 0
    for i, (c, m, w) in enumerate(terms):
        f = np.exp(m*s-w*Y0)
        if i: f = f*(m+gam(k))/(m+gam(k)+(sig(k)-w)*y0)
        out = out+c*f
    return out
# ---------------- k = 0 ----------------
def y0_of(Y, smax, ds=None, it=3):
    """x y0' + mu0 y0 = (R0 x)^{1/2} Q0, Q0 = sum_l beta_{l,-l} y_l^E y_{-l}^E, solved by exact quadrature (trapezoid, ds) and
    iterated with the slow factors of y_l^E (which depend on y0). Returns (s grid, y0, Y0 = int_0^s y0, moment x*y0 at smax)."""
    ds = ds or max(0.5, smax/4000); sg = np.arange(0, smax+ds, ds); xg = R0+sg; y0 = 0*sg; Y0 = 0*sg
    for _ in range(it):
        Q0 = sum(beta(l, -l)*ev(Y[l], sg, y0, Y0, l)*ev(Y[-l], sg, y0, Y0, -l) for l in range(-KC, KC+1) if l).real
        f = xg**(MU0-1)*np.sqrt(R0*xg)*Q0; I = np.concatenate([[0], np.cumsum(.5*(f[1:]+f[:-1])*ds)])
        y0 = xg**(-MU0)*(R0**MU0*A0+I); Y0 = np.concatenate([[0], np.cumsum(.5*(y0[1:]+y0[:-1])*ds)])
    return sg, y0, Y0, xg[-1]**MU0*y0[-1]
# ---------------- BS memory of the E sector (closed form) ----------------
def mem(k, x, terms):
    """upstream memory part of (S_k y_k^E)(x): -1/2 x sum_m c_m int dq Q(x,q) w(q) e^{-(q+i th)s} J_m(q),
    odd k: w = 2 sqrt(pi nu), J = e^{-nu q^2 R0} sqrt(pi R0) erfcx(u)/u, u = sqrt(-a R0); even k: w = 2 sqrt(pi) nu q, J = -e^{-nu q^2 R0}/a;
    a = q - nu q^2 + i th + mu."""
    s = x-R0; t = th(k); cs = np.array([t[0] for t in terms]); mus = np.array([t[1] for t in terms])
    def f(q):
        q = np.asarray(q, float); Q, _ = QP(k, x, x, q); a = q[:, None]-nu*q[:, None]**2+1j*t+mus[None, :]
        if k % 2:
            u = np.sqrt(-a*R0+0j); J = np.exp(-nu*q*q*R0)[:, None]*np.sqrt(np.pi*R0)*erfcx(u)/u; w = 2*np.sqrt(np.pi*nu)
        else:
            J = -np.exp(-nu*q*q*R0)[:, None]/a; w = 2*np.sqrt(np.pi)*nu*q
        return Q*w*np.exp(-q*s)*(J@cs)
    return -0.5*x*xint(f, s_scale=s)*np.exp(-1j*t*s)
def mem_watson(k, x, terms):
    """leading Watson term (odd k): -1/2 x Q(x,0) 2sqrt(pi nu) sqrt(pi R0) sum c erfcx(u0)/u0 e^{-i th s}/s, u0 = sqrt(-(i th+mu)R0)."""
    s = x-R0; t = th(k)
    if k % 2 == 0: return 0j
    Q0 = 0.5*np.sqrt(2*np.pi*nu*x)
    return -0.5*x*Q0*2*np.sqrt(np.pi*nu)*np.sqrt(np.pi*R0)*sum(c*erfcx(np.sqrt(-(1j*t+mu)*R0+0j))/np.sqrt(-(1j*t+mu)*R0+0j) for c, mu, _ in terms)*np.exp(-1j*t*s)/s
# ---------------- BS local rate on the E sector ----------------
def lam_loc(k, x, mu):
    """EXACT local part of (S_k e^{mu s'})(x)/e^{mu s} (sources on [R0,inf), the R0 end removed = memory):
    odd k : 1/2 x int Q w e^{-nu q^2 x} sqrt(pi x) [erfcx(u)/u + erfcx(u2)/u2],  w = 2 sqrt(pi nu),
    even k: 1/2 x int Q (P/x) [-1/a - 1/a2],
    a = q + i th + mu - nu q^2, a2 = -q + i th + mu - nu q^2, u = sqrt(-a x), u2 = sqrt(-a2 x)."""
    t = th(k)
    def f(q):
        Q, P = QP(k, x, x, q); a = q-nu*q*q+1j*t+mu; a2 = -q-nu*q*q+1j*t+mu
        if k % 2:
            u = np.sqrt(-a*x+0j); u2 = np.sqrt(-a2*x+0j)
            return Q*2*np.sqrt(np.pi*nu)*0.5*x*np.exp(-nu*q*q*x)*np.sqrt(np.pi*x)*(erfcx(u)/u+erfcx(u2)/u2)
        return Q*P*0.5*(-1/a-1/a2)
    return xint(f)
def rho(k, x, mu): return C(k, x)*(lam_loc(k, x, mu)-ell(k, x))
def rho_star(k, x, mu0, it=4):
    """self-consistent BS local rate of the homogeneous Oseen-wave term: rho = rho(mu0 - rho) (the local log-derivative of the
    term is mu0 - rho, mu0 = -gam_k - sig_k y0(s)). The rho^2/gam correction is ~1e-6 at x ~ 1000 (V2-confirmed)."""
    r = 0j
    for _ in range(it): r = rho(k, x, mu0-r)
    return r
# ---------------- T sector ----------------
def g_of(k, x, terms): return -C(k, x)*np.exp(1j*th(k)*(x-R0))*mem(k, x, terms)
def h_series(k, x, terms, nh=NH, ds=None, y0f=None):
    """h = sum_{n<nh} h_(n), h_(0) = g/Dt, h_(n) = -h_(n-1)'/Dt; derivatives by centred differences of step ds (g is smooth
    on scale s); returns (h, list of |h_(n)|, |h_(nh-1)'| = residual of the truncated series)."""
    s = x-R0; ds = ds or max(2.0, 0.02*s); Dt = lambda xx: gam(k)-1j*th(k)-C(k, xx)*ell(k, xx)+(sig(k)*y0f(xx-R0) if y0f else 0)
    npt = 2*nh+3; off = (np.arange(npt)-(npt//2))*ds; xs = x+off
    gv = np.array([g_of(k, xx, terms) for xx in xs]); Dv = np.array([Dt(xx) for xx in xs])
    hn = gv/Dv; parts = [hn[npt//2]]; mags = [abs(hn[npt//2])]
    for n in range(1, nh+1):
        d = np.gradient(hn, ds); hn = -d/Dv
        if n < nh: parts.append(hn[npt//2]); mags.append(abs(hn[npt//2]))
        else: resid = abs(d[npt//2])
    return sum(parts), mags, resid
# ---------------- self-interaction bound ----------------
def kappaH(k, x):
    """Hilbert coefficient of the tail self-interaction C S_0[pi h]: kernel ~ kappaH (x/x')^{1/2} /(s'-s) for |s'-s| >> b."""
    Q, _ = QP(k, x, x, np.array([0.0])); P0 = 2*np.sqrt(np.pi*nu*x)
    return float(C(k, x)*0.5*x*Q[0]*P0/x) if k % 2 else 0.0
def rho_int(k, s, npt=48, y0f=None):
    """int_0^s rho*_k ds' (homogeneous term), mu0 = -gam_k - sig_k y0(s'), composite trapezoid on a sqrt-graded grid."""
    sp = s*np.linspace(0, 1, npt)**2
    rv = np.array([rho_star(k, R0+v, -gam(k)-(sig(k)*y0f(v) if y0f else 0)) for v in sp]); return np.sum(.5*(rv[1:]+rv[:-1])*np.diff(sp))
def yE_full(k, Y, s, sg, y0g, Y0g):
    y0 = np.interp(s, sg, y0g); Y0 = np.interp(s, sg, Y0g); T = Y[k]; y0f = lambda v: np.interp(v, sg, y0g)
    hom = T[0][0]*np.exp(T[0][1]*s-T[0][2]*Y0-rho_int(k, s, y0f=y0f)); return hom+ev(T[1:], s, y0, Y0, k) if len(T) > 1 else hom
def rho_table(smax, npt=40):
    """rho_k(x, mu) ~ rho0_k(x) + rho1_k(x) mu (exact local BS part minus ell, times C); tabulated on a log grid in x.
    Linearisation error checked at mu = -2 gam_k (printed by main)."""
    xg = np.geomspace(R0, R0+smax+10, npt); tab = {}
    for k in range(1, KC+1):
        r0 = np.array([rho(k, x, 0j) for x in xg]); rg = np.array([rho(k, x, -gam(k)+0j) for x in xg])
        tab[k] = (xg, r0, (rg-r0)/(-gam(k)))
    return tab
def ode_E(smax, tab=None, rtol=1e-12):
    """E sector as the EXACT local ODE system (all Reynolds orders, k=0 inside, BS local rate rho* self-consistent):
       y_k' (1 + rho1_k) = -gam_k y_k - rho0_k y_k + sum_{j+l=k} beta_jl y_j y_l e^{i(th_j+th_l-th_k)s},   k = 1..KC, y_-k = conj y_k
       x y_0' = -mu0 y_0 + (R0 x)^{1/2} sum_l beta_{l,-l}|y_l|^2,   y_k(0) = a_k, y_0(0) = A0."""
    from scipy.integrate import solve_ivp
    tab = tab or rho_table(smax); ks = list(range(1, KC+1))
    pairs = {k: [(j, k-j) for j in range(-KC, KC+1) if abs(k-j) <= KC and not (j == 0 and k-j == 0)] for k in ks}
    def get(v, j):
        if j == 0: return v[0]+0j
        return v[j] if j > 0 else np.conj(v[-j])
    def rhs(s, u):
        x = R0+s; v = {0: u[0]}; v.update({k: u[2*k-1]+1j*u[2*k] for k in ks}); du = np.zeros_like(u)
        Q0 = sum(beta(l, -l)*abs(get(v, l))**2 for l in range(-KC, KC+1) if l)
        du[0] = (-MU0*v[0]+np.sqrt(R0*x)*Q0)/x
        for k in ks:
            xg, r0, r1 = tab[k]; rr0 = np.interp(x, xg, r0.real)+1j*np.interp(x, xg, r0.imag); rr1 = np.interp(x, xg, r1.real)+1j*np.interp(x, xg, r1.imag)
            F = -gam(k)*v[k]+sum(beta(j, l)*get(v, j)*get(v, l)*np.exp(1j*(th(j)+th(l)-th(k))*s) for j, l in pairs[k])
            d = (F-rr0*v[k])/(1+rr1); du[2*k-1], du[2*k] = d.real, d.imag
        return du
    u0 = np.zeros(2*KC+1); u0[0] = A0
    for k in ks: u0[2*k-1] = aj(k)
    sol = solve_ivp(rhs, (0, smax), u0, method='DOP853', rtol=rtol, atol=1e-18, dense_output=True)
    def Y(s):
        u = sol.sol(s); return {0: u[0], **{k: u[2*k-1]+1j*u[2*k] for k in ks}}
    return Y, sol
def arb_watson(k, x, terms, prec=200):
    """leading Watson memory amplitude (odd k) in arb (python-flint acb): mem_W = -1/2 x Q(x,0) 2sqrt(pi nu) sqrt(pi R0)
    sum c e^{u0^2} erfc(u0)/u0 * e^{-i th s}/s, u0 = sqrt(-(i th + mu) R0). Inputs c, mu, th are float (IND); arithmetic certified."""
    import flint; flint.ctx.prec = prec; A = flint.acb; R = flint.arb
    s = x-R0; nuA = R(2)/65; pi = R.pi(); Q0 = R(0.5)*(2*pi*nuA*x).sqrt(); tot = A(0)
    for c, mu, _ in terms:
        u0 = (-(A(0, th(k))+A(mu.real, mu.imag))*R0).sqrt(); tot += A(c.real, c.imag)*(u0*u0).exp()*u0.erfc()/u0
    m = -R(0.5)*x*Q0*2*(pi*nuA).sqrt()*(pi*R0).sqrt()*tot/s
    return m*A(0, -th(k)*s).exp()
def ellth(k, x, thv):
    """ell_k evaluated at carrier th (local BS value of a wave e^{i thv u} in the kernel)."""
    return xint(lambda q: (lambda QPr: QPr[0]*QPr[1])(QP(k, x, x, q))*(1j*thv/(thv*thv+q*q)))
def main():
    xs = [float(a) for a in sys.argv[1:]] or [1048.0]
    Y = esector(); out = dict(R0=R0, KC=KC, Omega=Om, g1=g1, amp=amp, CN=CN, KAP0=KAP0, XIGRID=XIGRID, S_REF=S_REF, x={})
    smax = max(xs)-R0+20; tab = rho_table(smax); YO, sol = ode_E(smax, tab); YO2, _ = ode_E(smax, tab, rtol=1e-10)
    lin_err = {k: max(abs(rho(k, xx, -0.5*gam(k)+0j)-(np.interp(xx, tab[k][0], tab[k][1].real)+1j*np.interp(xx, tab[k][0], tab[k][1].imag)
                 +(-0.5*gam(k))*(np.interp(xx, tab[k][0], tab[k][2].real)+1j*np.interp(xx, tab[k][0], tab[k][2].imag)))) for xx in (R0, 1000.0, 5000.0))
               for k in range(1, KC+1)}
    y0f = lambda v: float(YO(v)[0])
    print(f"[321] R0={R0} KC={KC} Om={Om} g1={g1} amps {amp} CN={CN} KAP0={KAP0} XIGRID={XIGRID} S_REF={S_REF:.3f}")
    print(f"[321] E sector = exact local ODE (DOP853, {sol.nfev} rhs evals); rho linear-in-mu interpolation error (mu=-gam/2) "
          f"k=1 {lin_err[1]:.1e}, k=2 {lin_err.get(2, 0):.1e}; memory data = Picard exp-sums NR={NR} ({len(Y[1])} terms at k=1)")
    for x in xs:
        s = x-R0; b = math.sqrt(nu*x); yo = YO(s); yo2 = YO2(s); y0 = float(yo[0]); rec = {}; H = {}
        print(f"  x={x:.1f} s={s:.1f}: y0={y0:.4e}  x*y0={x*y0:.4e}")
        for k in range(1, KC+1):
            T = Y[k]; m = mem(k, x, T); mw = mem_watson(k, x, T); g = -C(k, x)*np.exp(1j*th(k)*s)*m
            h0, mags, res = h_series(k, x, T, y0f=y0f); kH = kappaH(k, x)
            Dt = gam(k)-1j*th(k)-C(k, x)*ell(k, x)+sig(k)*y0; le = kH/Dt
            h = h0*(s/S_REF)**le if kH else h0; H[k] = h
            rec[k] = dict(th=th(k), gam=gam(k), C=C(k, x), ell=complex(ell(k, x)), yE=complex(yo[k]), mem=complex(m), mem_watson=complex(mw),
                          g=complex(g), h0=complex(h0), h=complex(h), logexp=complex(le), kappaH=kH, Dt=complex(Dt), h_terms=mags,
                          R_hseries=res, R_ode=abs(yo[k]-yo2[k])*abs(Dt), R_rho=lin_err[k]*abs(yo[k]))
            # self-interaction after log resummation: non-log Mellin remainder (pi^2/3)(kH/|Dt|)^2 |Dt||h| + finite-x/finite-b part
            rec[k]['R_SI'] = kH*abs(h)*((math.pi**2/3)*kH/abs(Dt)+b/max(s, 1.0)) if kH else 0.0
            rec[k]['R_SI_unres'] = kH*abs(h0)*(1+math.log(max(s/b, 1.0)))
            if ARB and k % 2: rec[k]['mem_watson_arb'] = str(arb_watson(k, x, T))
        for k in range(1, KC+1):    # cross memory waves (E x T, first order, included) and second-order remainders
            cross = 0j; r2 = 0.0; tt = 0.0
            for j in range(-KC, KC+1):
                l = k-j
                if j == 0 or l == 0 or l == -j or abs(l) > KC: continue
                yEj = yo[abs(j)] if j > 0 else np.conj(yo[-j]); hl = H[abs(l)] if l > 0 else np.conj(H[-l])
                om = th(j)-th(k); Dw = gam(k)+1j*om+C(k, x)*(ellth(k, x, th(k)+om)-ell(k, x))+sig(k)*y0
                F = 2*beta(j, l)*yEj*hl
                cross += F*np.exp(1j*om*s)/Dw; r2 += abs(F)*(gam(abs(j))+1.0/s)/abs(Dw)
                hj = H[abs(j)]; tt += abs(beta(j, l))*abs(hj)*abs(hl)
            r = rec[k]; r['yT'] = complex(np.exp(-1j*th(k)*s)*H[k]); r['yT_cross'] = complex(cross)
            r['R_ExT2'] = r2; r['R_TxT'] = tt
            r['R_0T'] = abs(beta(k, -k))*np.sqrt(R0*x)/x*2*abs(yo[k])*abs(H[k])/abs(th(k))   # k=0 wave from y^E_k conj(y^T_k), into y0
            tot = r['R_hseries']+r['R_SI']+r['R_ExT2']+r['R_TxT']+r['R_ode']+r['R_rho']
            r['resid_total'] = tot; r['err_y'] = tot/abs(r['Dt'])
            print(f"    k={k}: |yE|={abs(r['yE']):.4e} |yT|={abs(H[k]):.4e} |yT_cross|={abs(cross):.2e} (|mem| {abs(r['mem']):.3e}, Watson rel.dev "
                  f"{abs(r['mem_watson']-r['mem'])/max(abs(r['mem']), 1e-300):.1e}) logexp={le if (le := r['logexp']) else 0:.2e} | resid: hser {r['R_hseries']:.1e} "
                  f"SI {r['R_SI']:.1e} (unresummed {r['R_SI_unres']:.1e}) ExT2 {r['R_ExT2']:.1e} TxT {r['R_TxT']:.1e} ode {r['R_ode']:.1e} "
                  f"rho {r['R_rho']:.1e} | 0T(y0) {r['R_0T']:.1e} => resid<={tot:.2e} |dy|<~{r['err_y']:.2e}" + (f"  arbW {r['mem_watson_arb']}" if 'mem_watson_arb' in r else ''))
        out['x'][str(x)] = {str(k): {kk: (str(v) if isinstance(v, complex) else v) for kk, v in d.items()} for k, d in rec.items()}
    if os.environ.get('OUT'): json.dump(out, open(os.environ['OUT'], 'w'), indent=1)
if __name__ == '__main__': main()
