# 206 item 2: exact-Oseen d_1 slice lemma  t*N1(t) <= 2phi(1) * x e^x E1(x) < 2phi(1),  x = t/nu.
# Proof is analytic (doc 206 sec 2); this script (a) evaluates the bound in arb, (b) checks each identity numerically
# (mpmath quad, IND), (c) compares the bound with direct quadrature of t*N1 (scipy, as in a200/slice.py). ~1 min.
# Run: python3 arb206_slice.py
from flint import arb, ctx
import mpmath as mp, numpy as np
from scipy.special import k0e, k1e
from scipy.integrate import quad
ctx.prec = 128
nu_s = 2/65; a_s = 1/(2*nu_s)
two_phi1 = 2*(arb(-1)/2).exp()/(2*arb.pi()).sqrt()
print('2 phi(1) = E|X^2-1|/2 =', two_phi1.str(12))
def B(x):   # 2phi(1) x e^x E1(x), arb; E1(x) = -Ei(-x)
    x = arb(x); return two_phi1*x*x.exp()*(-(-x).ei())
# (a) bound values and the gap to 2phi(1)
for x in ['1e-3', '0.01', '0.1', '1', '10', '100', '1000', '1e4', '1e6']:
    b = B(arb(x)); print('x=t/nu=%-6s  bound %s   2phi(1)-bound %s' % (x, b.str(10), (two_phi1-b).str(4)))
# (b) identity checks (nu general, here nu = 2/65), IND
mp.mp.dps = 30; nu = mp.mpf(2)/65
w = lambda t, s: (4*mp.pi*nu*s)**-0.5*mp.exp(-(t-s)**2/(4*nu*s))
for t in (mp.mpf('0.05'), mp.mpf(1), mp.mpf(20)):
    I0 = mp.quad(lambda s: w(t, s), [0, t/4, t, 4*t, mp.inf])
    Elog = mp.quad(lambda s: w(t, s)*mp.log(s), [0, t/4, t, 4*t, mp.inf])
    z = t/(2*nu); pred = mp.log(t) + mp.exp(2*z)*mp.e1(2*z)
    dE = mp.diff(lambda tt: mp.quad(lambda s: w(tt, s)*mp.log(s), [0, tt/4, tt, 4*tt, mp.inf]), t)
    # int |C|/s with C(s) = d/dt P(S<=s): check C <= 0 on a grid and int |C|/s = dE
    C = lambda s: mp.quad(lambda sg: (-(t-sg)/(2*nu*sg) + 0)*w(t, sg) if False else mp.diff(lambda tt: w(tt, sg), t), [0, s])
    Cs = [C(t*mp.mpf(k)/8) for k in (1, 4, 8, 16, 40)]
    print('t=%s: int w = %s ; E log S = %s (closed %s) ; t dE/dt = %s (closed x e^x E1(x) = %s) ; max C on grid = %s' %
          (t, mp.nstr(I0, 12), mp.nstr(Elog, 12), mp.nstr(pred, 12), mp.nstr(t*dE, 10),
           mp.nstr((t/nu)*mp.exp(t/nu)*mp.e1(t/nu), 10), mp.nstr(max(Cs), 3)))
# (c) direct quadrature of t*N1 (IND), must lie below the bound
def d1Phi(t, y):
    r = np.hypot(t, y); ar = a_s*r
    return (a_s*a_s/np.pi)*np.exp(a_s*(t-r))*(k0e(ar)-(t/r)*k1e(ar))
def N1(t):
    wd = np.sqrt(nu_s*t); pts = [0, wd, 5*wd, 20*wd, 3*max(t, 1)]
    s = sum(quad(lambda y: abs(d1Phi(t, y)), lo, hi, limit=400)[0] for lo, hi in zip(pts[:-1], pts[1:]))
    return 2*(s + quad(lambda y: abs(d1Phi(t, y)), pts[-1], np.inf, limit=400)[0])
worst = -1
for t in np.geomspace(1e-3, 1e4, 36):
    v = t*N1(t); b = float(B(arb(float(t/nu_s))).mid()); worst = max(worst, v-b)
    if abs(np.log10(t) - round(np.log10(t))) < 1e-9: print('t=%-8g t*N1 = %.7f   bound %.7f' % (t, v, b))
print('max over grid (t*N1 - bound) =', worst, '(must be <= 0 up to quadrature noise)')
print('--- (d) high-precision t*N1 via zero-mass identity N1 = 4 int_0^{y*} (-d1Phi) dy (mpmath dps 40; T = a t) ---')
import mpmath as mp
mp.mp.dps=40
def G(T):
    T=mp.mpf(T)
    g=lambda Y: mp.exp(T)*((T/mp.sqrt(T*T+Y*Y))*mp.besselk(1,mp.sqrt(T*T+Y*Y))-mp.besselk(0,mp.sqrt(T*T+Y*Y)))
    Ys=mp.findroot(g, mp.sqrt(T))
    s=mp.sqrt(T)
    I=mp.quad(g,[0,s/4,s/2,Ys])
    return 4*T/mp.pi*I, Ys
for T in ['16.25','162.5','1625','16250','162500']:
    v,Y=G(T); x=2*mp.mpf(T)
    print(T, mp.nstr(v,12), 'bound', mp.nstr(2*mp.npdf(1)*x*mp.exp(x)*mp.e1(x),12), 'Y*/sqrtT', mp.nstr(Y/mp.sqrt(mp.mpf(T)),8))
