# agrp_r7a.py -- Round 7a (items 1-2), group A, phi = d_eta f variable. nu=0.04, A=2.14392, R0=200.
import os as _os
_NU=_os.environ.get('PPL_NU','0.04'); _D=_os.environ.get('PPL_D','1.52')
# [253] D may be a point 'x', an arb ball '[m +/- r]', or an interval 'lo,hi' (arb union).
def _Dparse(s):
    from flint import arb as _a
    if ',' in s:
        lo, hi = s.split(','); return _a(lo).union(_a(hi))
    return _a(s)
_DHI = _D.split(',')[-1]   # mpmath paths: upper endpoint (worst case; monotone increasing in D, see doc 253 §2)

import sympy as sp, mpmath as mp
from flint import arb
mp.mp.dps = 30
# ---------- ITEM 1: symbolic check of L_phi T~ phi0 expansion ----------
e = sp.symbols('eta', real=True); G = sp.exp(-e**2/4); f = sp.Function('f')(e); F = sp.Function('F')(e)
d = lambda u, k=1: sp.diff(u, e, k)
u = G*d(f) - d(G, 2)*F                          # T~ phi0, phi0 = f0', F = int_0^eta f0 (F' = f0)
Lu = (d(u, 2) + e/2*d(u) + u).subs(sp.Derivative(F, (e, 2)), d(f)).subs(sp.Derivative(F, e), f)
claim = G*d(f, 3) + d(G)*d(f, 2) + (1 - e**2/4)*G*d(f) - (2*d(G, 3) + e/2*d(G, 2))*f - (d(G, 4) + e/2*d(G, 3) + d(G, 2))*F
assert sp.simplify(Lu - claim) == 0; print('sympy: L_phi T~phi0 expansion verified')
# MR identity: psi_t = psi'' + (eta/2)psi' + c psi + s, chi^2 = exp(-b eta^2/4): d/dt (1/2)int chi^2 psi'^2 =
#   -int chi^2 psi''^2 + int q1 chi^2 psi'^2 - int chi^2 psi'' s + int (b eta/2) chi^2 psi' s, q1 = (1-b)/4 + c + b(1+b)eta^2/8
b, cc = sp.symbols('b c', positive=True); p = sp.Function('p')(e); s = sp.Function('s')(e); X2 = sp.exp(-b*e**2/4)
pt = d(p, 2) + e/2*d(p) + cc*p + s
lhs_density = X2*d(p)*d(pt)                      # integrand of dE/dt
rhs_density = -X2*d(p, 2)**2 + ((1-b)/4 + cc + b*(1+b)*e**2/8)*X2*d(p)**2 - X2*d(p, 2)*s + b*e/2*X2*d(p)*s
diff = sp.expand(lhs_density - rhs_density)
# difference must be an exact derivative: check via Euler operator trick -> test with polynomial*gaussian test fns
for pf, sf in [(e**3*sp.exp(-e**2/5), e*sp.exp(-e**2/3)), (sp.sin(e)*sp.exp(-e**2/2), e**2*sp.exp(-e**2))]:
    ex = diff.subs({p: pf, s: sf}).doit().subs({b: sp.Rational(1, 2), cc: sp.Rational(1, 2)})
    fn = sp.lambdify(e, ex, 'mpmath'); v = mp.quad(fn, [-mp.inf, 0, mp.inf]); assert abs(v) < 1e-15, v
print('sympy: MR energy identity verified (2 test pairs, b=c=1/2)')
# ---------- constants ----------
nu = mp.mpf(_NU); Ac = mp.mpf(_DHI)/mp.sqrt(4*mp.pi*nu); R0 = 200; e0 = Ac/mp.sqrt(R0)
M0, M1 = mp.mpf('1.513'), mp.mpf('0.606'); sig = 1/mp.sqrt(R0)       # |f0|, |f0'|=|phi0|, |g_s|=x^{3/2}|g|<=R0^{-1/2}  (units ||g||)
H = lambda v: mp.sqrt(mp.quad(lambda t: v(t)**2*mp.exp(t*t/4), [-mp.inf, 0, mp.inf]))
Gf = lambda k: (lambda t: mp.diff(lambda z: mp.exp(-z*z/4), t, k))
bA = mp.mpf(1)/2; I0 = 2*mp.sqrt(mp.pi/bA); I2 = 4*mp.sqrt(mp.pi)/bA**1.5
XA = M1**2*(((1-bA)/4 + mp.mpf(1)/2)*I0 + bA*(1+bA)/8*I2) + sig**2*I0/2 + 2*M1*sig
A = lambda ell: M1**2*I0 + 2*ell*XA                                   # int_J ||chi_{1/2} f0''||^2
k1 = 2*mp.exp(-0.5); k2 = 2/mp.e                                      # sup (1+t)e^{-t/2}, sup t e^{-t/2}
# sup-terms of ||S||_H
ca = H(lambda t: (1 - t*t/4)*mp.exp(-t*t/4))
cb = H(lambda t: 2*Gf(3)(t) + t/2*Gf(2)(t))
cc_ = H(lambda t: t*(Gf(4)(t) + t/2*Gf(3)(t) + Gf(2)(t)))
nG = H(lambda t: mp.exp(-t*t/4)); nGF = H(lambda t: t*Gf(2)(t))
Ksup = M1*ca + M0*cb + M0*cc_ + (M1*nG + M0*nGF)/2
print('A: I0 %.4f XA %.5f A(1) %.4f | Hnorms ca %.5f cb %.5f cc %.5f |G| %.5f |eta G\'\'| %.5f Ksup %.5f' % (I0, XA, A(1), ca, cb, cc_, nG, nGF, Ksup))
def W(ell, D1):   # window: int_J ||S||_H^2 <= (sqrt(B)+sqrt(k2 A)+sqrt(ell)Ksup)^2
    Jp = ell + 1
    B = 2*(A(1) + k1*A(Jp) + D1**2*Jp/2 + mp.sqrt(k2*A(Jp))*D1*mp.sqrt(Jp))
    return (mp.sqrt(B) + mp.sqrt(k2*A(ell)) + mp.sqrt(ell)*Ksup)**2, B
# ---------- ITEM 2: IMS gap ----------
def ims(etac, a, eta3, gam, l=10, l3=10, x=R0):
    q = nu/(2*x)
    d1 = q*(etac**2 + 8)                                  # zone-1 commutator (alpha=0): q(eta^4/16+eta^2/2) <= d1 eta^2/16
    Eims = (mp.pi/(2*l))**2; dI = 16*Eims/(etac - l)**2  # IMS error on [etac-l, etac] absorbed into potential
    dl = d1 + dI; rho = (1 - dl)**0.25
    lam1, lam3 = mp.sqrt(1-dl)*3/4 - mp.mpf(3)/4, mp.sqrt(1-dl)*7/4 - mp.mpf(3)/4
    ov = (2*rho/(1+rho**2))**1.5; sp2 = 2*(1-ov)                       # ||psi1(scaled)-psi1||^2
    # flux leak: |<chi1 v, psi1^>| <= eps_f ||v||,  eps_f^2 = int_{|eta|>etac-l} eta^2 e^{-2m} / (4 sqrt pi)
    m2 = lambda t: t*t/4 if t <= etac else (etac**2/4 + a*(t-etac) if t <= eta3 else etac**2/4 + a*(eta3-etac) + gam*mp.log(t/eta3))
    lk = 2*mp.quad(lambda t: t*t*mp.exp(-m2(t)), [etac-l, etac, eta3, mp.inf])/(4*mp.sqrt(mp.pi)); epsf = mp.sqrt(lk)
    t_ = mp.mpf('0.01'); g1 = lam3 - (lam3-lam1)*((1+t_)*sp2 + (1+1/t_)*lk)
    # zone 2 (incl. [etac-l,etac] Gaussian part >= (1-dl)(etac-l)^2/16-3/4): U - C
    U2 = lambda t: a*t/4 - a*a/4 - mp.mpf(3)/4
    C2 = lambda t: q*(a*a*t*t/4 + 3*a*t/4)
    g2 = min((1-dl)*(etac-l)**2/16 - mp.mpf(3)/4, min(U2(t) - C2(t) for t in [etac, eta3]) - (mp.pi/(2*l3))**2)
    g3 = (gam-3)/4 - gam**2/(4*(eta3-l3)**2) - q*(gam**2/4 + gam/2)
    return dict(d1=d1, dI=dI, lam1=lam1, lam3=lam3, sp2=sp2, epsf=epsf, g1=g1, g2=g2, g3=g3, gap=min(g1, g2, g3), U2c=U2(etac), C3=q*(gam**2/4+gam/2),
                memb=mp.sqrt(x/nu))
for cfg in [(31.6, 15.8, 600, 5), (31.6, 15.8, 600, 7), (31.6, 15.8, 400, 6.8), (20, 10, 400, 6.8), (16, 8, 300, 6.8)]:
    r = ims(*[mp.mpf(c) for c in cfg]); print('IMS', cfg, ' '.join('%s=%s' % (k, mp.nstr(v, 6)) for k, v in r.items()))
# ---------- Gamma recheck (agrp_phi.py formulas, arb) ----------
Tb, Cb, Zb, CL, leakc, lT1 = [arb(v) for v in ('1.675109', '1.908418', '0.999984', '1.3463', '1.44721', '0.941947')]
Acoef = _Dparse(_D)/(4*arb.pi()*arb(_NU)).sqrt()
def gam(gap, Ri=200):
    R = arb(Ri); e0 = Acoef/R.sqrt(); Mq = 2000; I = arb(0)
    for j in range(1, Mq+1):
        ee = e0*j/Mq; k = ee*Cb/(1-ee*Cb); c2 = Zb/(1-ee*Tb); v = 2*(c2 - gap*(1-k)/ee); I += (arb(v.upper()) if v.upper() > 0 else arb(0))*e0/Mq
    best = None
    for j in range(1, 401):
        es = e0*j/400; k = es*Cb/(1-es*Cb); c2 = Zb/(1-es*Tb); de = gap*(1-k) - es*c2
        if de > 0:
            val = 2*(e0/es).log() + 1/de
            if best is None or val.upper() < best.upper(): best = val
    Gm = (1+e0*Tb)/(1-e0*Tb)*I.exp(); Gg = I.exp()/(1-e0*Tb)*best
    l = leakc*lT1/(1-e0*Tb)
    a_old = e0*((CL + e0*l)/(1-e0*CL) + Zb/(1-e0*Tb))
    a_g = e0*((CL + e0*l)/(1-e0*CL) + Zb/(gap*(1-e0*Tb)))
    return e0, Gm, Gg, a_old, a_g, 1/(1-a_old), 1/((1-a_g)*gap.sqrt())
f = lambda x: '%.4f' % float(arb(x.upper()).mid())
res = {}
for g in ('1', '0.907', '0.90'):
    for Ri in (200, 300):
        e0_, Gm, Gg, ao, ag, G1o, G1g = gam(arb(g), Ri); res[(g, Ri)] = (e0_, ag, g)
        print('gap %s R0 %d: Gamma %s Gamma_g %s a(gap1) %s a_g %s Gamma_1(old) %s Gamma_1(gap-corrected) %s' % (g, Ri, f(Gm), f(Gg), f(ao), f(ag), f(G1o), f(G1g)))
# ---------- ITEM 1 effect on Gamma_1 ----------
for g in (mp.mpf(1), mp.mpf('0.907')):
    e0_, ag, _ = res[('1' if g == 1 else '0.907', 200)]; ag = mp.mpf(float(ag.upper())); r = (1-ag)*g
    for D1 in (mp.mpf(0), sig*mp.sqrt(2*mp.sqrt(mp.pi)), mp.sqrt(nu)*mp.sqrt(2*mp.sqrt(mp.pi))):
        best = min((W(ell, D1)[0]/(1-mp.exp(-r*ell)), ell) for ell in [mp.mpf(k)/4 for k in range(1, 41)])
        Wv, B = W(best[1], D1)
        add = mp.mpf(float(e0_.upper()))*mp.sqrt(best[0]/(1-ag))
        print('gap %s D1 %.4f: ell* %.2f  int_J||Gphi0\'\'||^2<=%.3f  int_J||S||^2<=%.3f  factor 1/(1-e^{-r ell}) r=%.4f -> sup Q^{1/2} f0-part <= %.4f ||g||' % (g, D1, best[1], B, Wv, r, add))
