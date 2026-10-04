# 206 item 1: r8b Biot-Savart loop, every constant in arb (python-flint). ~5 s.
# Kernel constants: exact polynomial integrals (sympy, rational) + Gaussian moments int_0^inf s^n e^{-s^2/4} ds = 2^n Gamma((n+1)/2).
# Run: PPL_NU=0.03076923076923077 PPL_D=1.3635 R8_G=0.93065 R8_A=0.56994 R8_C="3.718 5.855 4.669 12.442" python3 arb206_loop.py
import os, sys, sympy as sp
from flint import arb, ctx
ctx.prec = 200
NU = arb(os.environ.get('PPL_NU', '0.03076923076923077')); Dd = arb(os.environ.get('PPL_D', '1.3635'))
nu = NU  # doc convention nu = 2/65; env value used exactly as in r8b
R0 = arb(200); pi = arb.pi(); A = Dd/(4*pi*nu).sqrt(); e0 = A/R0.sqrt()
# [278] T~, C_L~, Z read from r8c (Referee 253 R3): env LP_T/LP_CL/LP_Z (as 267 loop.py), else R8C_CFG="lam0 R" runs
# re65/agrp_r8c_Dint.py at the same PPL_D and parses its C2 line (values rounded UP by 1e-6). No hard-coded fallback.
def _r8c_TCLZ():
    if all(k in os.environ for k in ('LP_T', 'LP_CL', 'LP_Z')):
        return os.environ['LP_T'], os.environ['LP_CL'], os.environ['LP_Z'], 'env LP_*'
    cfg = os.environ.get('R8C_CFG')
    if not cfg: sys.exit('arb206_loop: set LP_T, LP_CL, LP_Z (r8c upper bounds) or R8C_CFG="lam0 R"; hard-coded T/CL/Z removed (278)')
    import subprocess, re
    o = subprocess.run([sys.executable, '/root/cyl/prod/re65/agrp_r8c_Dint.py'] + cfg.split(), capture_output=True, text=True, env=os.environ).stdout
    m = re.search(r"\|\|T~\|\|_w <= ([0-9.]+).*\|\|Z\|\|_w <= ([0-9.]+).*C_L~\^w <= ([0-9.]+)", o)
    if not m: sys.exit('arb206_loop: could not parse r8c C2 line')
    up = lambda x: '%.6f' % (float(x) + 1e-6)
    return up(m.group(1)), up(m.group(3)), up(m.group(2)), 'r8c ' + cfg
_T, _CL, _Z, _src = _r8c_TCLZ()
T = arb(_T); CL = arb(_CL); Zn = arb(_Z)
print('[278] T~ %s  C_L~ %s  ||Z|| %s  (source: %s)' % (_T, _CL, _Z, _src))
g = arb(os.environ.get('R8_G', '0.93065')); a = arb(os.environ.get('R8_A', '0.56994')); r = (1-a)*g
n0, n1, LkJ, m2 = [arb(v) for v in os.environ.get('R8_C', '3.718 5.855 4.669 12.442').split()]
qe = 1-e0*T; qL = 1-e0*CL
e, s = sp.symbols('e s', positive=True)
def gmom(poly):   # int_0^inf poly(s) e^{-s^2/4} ds, poly with rational coeffs
    P = sp.Poly(sp.expand(poly), s); tot = arb(0)
    for (n,), c in P.terms():
        c = sp.Rational(c); tot += arb(int(c.p))/int(c.q) * arb(2)**n * arb((n+1)/2).gamma() if (n+1)%2==0 else arb(int(c.p))/int(c.q)*arb(2)**n*(arb(n+1)/2).gamma()
    return tot
def f2(k):
    if k == 'abs2': return sp.integrate((s-2*e)**2, (e, 0, s))
    return sp.integrate(k**2, (e, 0, s))
def f1(k):  # int_0^s |kappa(e,s)| de, sign structure by hand (roots in (0,s))
    if k == 'abs2': return sp.integrate(s-2*e, (e, 0, s/2)) + sp.integrate(2*e-s, (e, s/2, s))
    rts = [x for x in sp.solve(sp.Eq(k, 0), e) if x != 0 and x != s]
    if not rts: return sp.integrate(k, (e, 0, s))  # kappa >= 0 on (0,s) for these kernels
    rt = rts[0]; return sp.integrate(k, (e, 0, rt)) - sp.integrate(k, (e, rt, s))
K = {'1': sp.Integer(1), 's-e': s-e, 'e/2': e/2, '(s-e)^2/2': (s-e)**2/2, 'e(s-e)': e*(s-e),
     '(s2-3e2)/8': (s**2-3*e**2)/8, '|s-2e|': 'abs2', '3e/4': 3*e/4, '1/2': sp.Rational(1, 2)}
C2, C1 = {}, {}
for k, v in K.items():
    F2 = sp.expand(f2(v)); F1 = sp.expand(f1(v))
    C2[k] = gmom(F2).sqrt(); C1[k] = arb(2).sqrt()*gmom(F1**2).sqrt()
    print('%-11s L2 %s  (int k^2 = %s)   L1 %s  (int|k| = %s)' % (k, C2[k].str(8, radius=False), F2, C1[k].str(8, radius=False), sp.factor(F1)))
Le2 = (arb(-1)/2).exp(); Lee4 = 2*(arb(-1)).exp()      # exact sups: (eta/2)e^{-eta^2/8} at eta=2; (eta^2/4)e^{-eta^2/8} at eta^2=8
Dh_hom = (e0/2)*(CL/qL*LkJ + Zn*n0) + (e0**2/2)*(CL**2/qL**2*LkJ + Zn*T*n0/qe)
Dh = 1 + Dh_hom
m3 = ((1+a)*LkJ*Dh + Dh + e0*T*(arb('1.5')*m2 + n0/4))/qe
beta = arb(1)/4 + r/2
cS = (1+beta).gamma()*(nu/R0)**(beta/2); csp = 1/(pi*(1-2*beta)).sqrt()
rho_q = ((r/2).exp()*(1 + 2*(-r/2).exp()/(1-(-r).exp()))).sqrt()
sqn = (nu/R0).sqrt()
obj = lambda L2, L1: (1+cS)*L2 + cS*csp*L1
U2 = C2['s-e']*m2 + C2['e/2']*n0;  U1 = C1['s-e']*m2 + C1['e/2']*n0
Y2 = C2['(s-e)^2/2']*m3 + C2['e(s-e)']*m2 + C2['(s2-3e2)/8']*n0
Y1 = C1['(s-e)^2/2']*m3 + C1['e(s-e)']*m2 + C1['(s2-3e2)/8']*n0
Du = sqn*obj(U2, U1)*rho_q; Dv = sqn*obj(Y2, Y1)*rho_q
# pairing sups (A_ROUND4 3.2), closed form: sup|G''|e^{eta^2/8} = 2e^{-5/4} (eta^2=10);
# sup|(eta G)''/2| e^{eta^2/8} = |m(eta)|, m=(eta^3/8-3eta/4)e^{-eta^2/8}, critical u=eta^2 = 9 +- sqrt57; max at u=9+sqrt57
u2 = 9 + arb(57).sqrt(); u1 = 9 - arb(57).sqrt()
mm = lambda u: (u.sqrt()*(u/8 - arb(3)/4)*(-u/8).exp()).abs_upper()
mu_u = max(arb(mm(u1)), arb(mm(u2)), arb(0))  # |m| -> 0 at 0 and inf; m(0)=0
mu_v = 2*(arb(-5)/4).exp()
lin_u = e0*mu_u*Du; lin_v = e0*mu_v*Dv
# entrainment coefficients (A_ROUND4 3.4) recomputed at this Re: eps0^2 sqrt(nu/R0) * ||.||_H * sqrt(pi)||G erf(eta/2)||_H
# ||G erf||_H^2 = int e^{-eta^2/4} erf(eta/2)^2 = 2 sqrt(pi)/3  (Gaussian-erf^2 integral: (2/sqrt(pi a)) atan(bc/sqrt(a(a+b^2+c^2))) )
Gerf = pi.sqrt()*(2*pi.sqrt()/3).sqrt()
eta = sp.symbols('eta', real=True); G = sp.exp(-eta**2/4)
def Hn(expr):  # ||expr||_H, expr = poly*G: int poly^2 e^{-eta^2/4} over R = 2*gmom
    p = sp.simplify(expr/G); return (2*gmom(sp.expand(p**2).subs(eta, s))).sqrt()
nu1 = Hn(sp.diff(eta*G, eta, 2)/2); nv1 = Hn(eta*sp.diff(G, eta, 2))
ce_u = e0**2*sqn*nu1*Gerf; ce_v = e0**2*sqn*nv1*Gerf
F = 1/(1-(arb(-1)).exp()).sqrt()
print('closed forms: ||(etaG)\'\'/2||_H', nu1.str(8), ' ||eta G\'\'||_H', nv1.str(8), ' sqrt(pi)||G erf||_H', Gerf.str(8))
print('local sups', Le2.str(8), Lee4.str(8), ' mu_u', mu_u.str(8), ' mu_v', mu_v.str(8))
print('e0 %s  r %s beta %s c_S %s c_split %s rho_q %s' % tuple(x.str(8) for x in (e0, r, beta, cS, csp, rho_q)))
print('m3 = %s   ||Du|| %s   ||Dv|| %s' % (m3.str(8), Du.str(8), Dv.str(8)))
print('ent coefficients: this Re %s / %s   (hard-coded r8b 1.0e-3 / 2.6e-3)' % (ce_u.str(6), ce_v.str(6)))
print('1.25777 factor F =', F.str(10))
for lab, cu, cv in (('recomputed', ce_u, ce_v), ('r8b hard-coded', arb('1.0e-3'), arb('2.6e-3'))):
    ent_u = cu*(m2 + n0/2); ent_v = cv*(m3 + 2*m2 + arb('0.75')*n0)
    raw = lin_u+lin_v+ent_u+ent_v; loop = lin_u + lin_v + F*(ent_u+ent_v)
    print('[%s] inner u %s inner v %s ent u %s ent v %s | raw %s | LOOP (F on both ent) %s  upper %s' %
          (lab, lin_u.str(6), lin_v.str(6), ent_u.str(6), ent_v.str(6), raw.str(6), loop.str(8), loop.upper().str(6, radius=False)))
