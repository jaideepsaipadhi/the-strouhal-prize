# agrp_r8b.py -- Group A Round 8b (B1-B3). mpmath (+sympy for one expansion). ~10 s.
# phi-variable, R0=200, nu=0.04, A=2.14392, gap cap g=0.9078, a_g=0.533 (Round 7a); A-norm per unit window data D
# from lipk0_consts.py (n0 3.502, n1 4.953, LkJ 4.226, m2 11.085).
import os as _os
_NU=_os.environ.get('PPL_NU','0.04'); _D=_os.environ.get('PPL_D','1.52')
# [253] D may be a point 'x', an arb ball '[m +/- r]', or an interval 'lo,hi' (arb union).
def _Dparse(s):
    from flint import arb as _a
    if ',' in s:
        lo, hi = s.split(','); return _a(lo).union(_a(hi))
    return _a(s)
_DHI = _D.split(',')[-1]   # mpmath paths: upper endpoint (worst case; monotone increasing in D, see doc 253 §2)

import mpmath as mp, sympy as sp
mp.mp.dps = 30
sq = mp.sqrt; pi = mp.pi; E = mp.e
nu = mp.mpf(_NU); R0 = mp.mpf(200); A = mp.mpf(_DHI)/mp.sqrt(4*mp.pi*mp.mpf(_NU)); e0 = A/sq(R0)
T = mp.mpf('1.675108'); CL = mp.mpf('1.42005'); Zn = mp.mpf('0.99998')
g = mp.mpf(_os.environ.get('R8_G','0.9078')); a = mp.mpf(_os.environ.get('R8_A','0.56994')); r = (1-a)*g
n0, n1, LkJ, m2 = [mp.mpf(v) for v in _os.environ.get('R8_C','3.718 5.855 4.669 12.442').split()]
qe = 1-e0*T; qL = 1-e0*CL
gs = lambda s: mp.exp(-s**2/4)
# ---------- kernel constants: T psi(eta) = int_eta^inf kappa(eta,s) psi(s) ds (half line, odd/even class) ----------
_e, _s = sp.symbols('e s', positive=True)
def _inner(expr, pw):
    if expr == 'abs2':   # |s-2e|
        f = sp.integrate((_s-2*_e)**pw, (_e, 0, _s/2)) + sp.integrate((2*_e-_s)**pw, (_e, _s/2, _s))
    else:
        f = sp.integrate(sp.Abs(expr)**pw if pw == 1 and expr.could_extract_minus_sign() else expr**pw, (_e, 0, _s))
    return sp.lambdify(_s, sp.simplify(f), 'mpmath')
def _inner1(expr):  # int_0^s |kappa| d eta
    if expr == 'abs2': return _inner('abs2', 1)
    roots = [rt for rt in sp.solve(sp.Eq(expr, 0), _e) if rt != 0]
    if not roots: return sp.lambdify(_s, sp.integrate(expr, (_e, 0, _s)), 'mpmath')
    rt = roots[0]
    f = sp.integrate(expr, (_e, 0, rt)) - sp.integrate(expr, (_e, rt, _s))
    return sp.lambdify(_s, sp.Abs(sp.simplify(f)) if False else f, 'mpmath')
def c2(k):
    f = _inner(k, 2); return sq(mp.quad(lambda s: gs(s)*f(s), [0, 5, mp.inf]))
def c1(k):
    f = _inner1(k); return sq(2)*sq(mp.quad(lambda s: gs(s)*abs(f(s))**2, [0, 5, mp.inf]))
def l2(m):   # local multiplier m(eta) psi: L2 <= sup|m| e^{-eta^2/8} ||psi||_H
    return mp.findroot(lambda e: 0, 0) if False else max(abs(m(mp.mpf(i)/100))*mp.exp(-(mp.mpf(i)/100)**2/8) for i in range(0, 2001))
def l1(m):
    return sq(2)*sq(mp.quad(lambda e: m(e)**2*mp.exp(-e**2/4), [0, mp.inf]))
K = {'1': sp.Integer(1)+0*_e, 's-e': _s-_e, 'e/2': _e/2, '(s-e)^2/2': (_s-_e)**2/2, 'e(s-e)': _e*(_s-_e),
     '(s2-3e2)/8': (_s**2-3*_e**2)/8, '|s-2e|': 'abs2', '3e/4': 3*_e/4, '1/2': sp.Rational(1, 2)+0*_e}
C2 = {k: c2(v) for k, v in K.items()}; C1 = {k: c1(v) for k, v in K.items()}
print('kernel L2 consts:', {k: mp.nstr(v, 5) for k, v in C2.items()})
print('kernel L1 consts:', {k: mp.nstr(v, 5) for k, v in C1.items()})
Le2 = l2(lambda e: e/2); Lee4 = l2(lambda e: e**2/4)
print('local: sup|eta/2 e^-eta^2/8| = %s, sup|eta^2/4 e^-eta^2/8| = %s' % (mp.nstr(Le2, 5), mp.nstr(Lee4, 5)))
# ---------- third level m3 (window ||phi_tautau||), h = k_tau, data D_tau := window ||S_tau|| ----------
Dh_hom = (e0/2)*(CL/qL*LkJ + Zn*n0) + (e0**2/2)*(CL**2/qL**2*LkJ + Zn*T*n0/qe)     # per D
def m3f(Dt): Dh = Dt + Dh_hom; return ((1+a)*LkJ*Dh + Dh + e0*T*(mp.mpf(1.5)*m2 + n0/4))/qe, Dh
m3, Dh = m3f(mp.mpf(1)); m3_0, _ = m3f(0)
print('D_h = D_tau + %.4f D ; m3 = %.3f D + %.3f D_tau  (=%.3f at D_tau = D)' % (Dh_hom, m3_0, m3-m3_0, m3))
# ---------- Schur weight distortion / low-mode ----------
beta = mp.mpf(1)/4 + r/2
cS = mp.gamma(1+beta)*(nu/R0)**(beta/2); csp = 1/sq(pi*(1-2*beta))
rho_q = sq(mp.e**(r/2)*(1 + 2*mp.e**(-r/2)/(1-mp.e**(-r))))
print('r=%.4f beta=%.4f c_S=%.4f c_split=%.4f rho_q=%.4f' % (r, beta, cS, csp, rho_q))
sqn = sq(nu/R0)
def obj(L2terms, L1terms):  # ||d^{-(1+beta)}-corrected object|| <= (1+cS) L2 + cS csp L1
    return (1+cS)*L2terms + cS*csp*L1terms
U2 = C2['s-e']*m2 + C2['e/2']*n0;  U1 = C1['s-e']*m2 + C1['e/2']*n0
Y2 = C2['(s-e)^2/2']*m3 + C2['e(s-e)']*m2 + C2['(s2-3e2)/8']*n0
Y1 = C1['(s-e)^2/2']*m3 + C1['e(s-e)']*m2 + C1['(s2-3e2)/8']*n0
F2 = C2['1']*m2 + C2['1/2']*n0 + Le2*n0            # U_eta = F = f_tau - f/2 - eta phi/2 ; low-mode uses L1 of U
Yh2 = C2['s-e']*m3 + C2['|s-2e|']*m2 + C2['3e/4']*n0 + Lee4*n0
Du = sqn*obj(U2, U1)*rho_q; Dv = sqn*obj(Y2, Y1)*rho_q
Du_e = sqn*obj(F2, U1)*rho_q; Dv_e = sqn*obj(Yh2, Y1)*rho_q
Kc = obj(U2, U1)/ (m2+n0); Kpc = obj(Y2, Y1)/(m3+m2+n0)
print('K  (u, 2nd level): ||Du||_J <= sqrt(nu/R0)*[%.3f m2 + %.3f n0]*(1+cS) + low = %.4f D' %
      ((C2['s-e']), C2['e/2'], Du))
print('K\' (v, 3rd level): ||Dv||_J <= sqrt(nu/R0)*[%.3f m3 + %.3f m2 + %.3f n0]*(1+cS)+low = %.4f D' %
      (C2['(s-e)^2/2'], C2['e(s-e)'], C2['(s2-3e2)/8'], Dv))
mu_u = mp.mpf('0.6778'); mu_v = 2*mp.e**(-mp.mpf(5)/4)
lin_u = e0*mu_u*Du; lin_v = e0*mu_v*Dv
ent_u = mp.mpf('1.0e-3')*(m2 + n0/2); ent_v = mp.mpf('2.6e-3')*(m3 + 2*m2 + mp.mpf('0.75')*n0)
print('LINEAR BS defect in data norm: inner u %.4f D, inner v %.4f D, entrainment u %.4f D, v %.4f D; total %.4f D'
      % (lin_u, lin_v, ent_u, ent_v, lin_u+lin_v+ent_u+ent_v))
# relative to gap: data-norm defect enters the Gamma chain like D; compare with 1/b0 scale -> report ratio to D
# (iv) Poisson correction, frozen-coefficient: eta sqrt(nu/x)(1+log+(sqrt(x/nu)/eta)) against (eta G)''/2
lg = sq(R0/nu)
Pc = sq(mp.quad(lambda e: (e*(1+max(0, mp.log(lg/e)) if e > 0 else 0))**2*
       (gs(e)*(e**3/8 - 3*e/4))**2*mp.exp(e**2/4), [0, 1, 10, 40])*2)
iv_u = e0*sqn*Pc*(1/2)*sqn*2*mp.mpf('1.9267')*e0
print('(iv) Poisson correction (frozen coeff.): || eta(1+log)(etaG)\'\'/2 ||_H = %.3f ; term <= %.2e (||phi_tau||+||phi||/2)' % (Pc, iv_u))
# ---------- quadratic BS defect ----------
X = LkJ/qL + mp.mpf(0.75)*n0
LphiT = ((LkJ*Dh) + (e0/2)*CL*LkJ/qL)/qL
Xs = sq((LkJ/qL)**2 + 2*(LkJ/qL)*LphiT) + mp.mpf(0.75)*n0     # sup_tau ||L phi|| + .75 n0 (tau-Sobolev)
eta_dphi = sq(8*Xs**2 + n0**2) + 4*sq(Xs**2 + n0**2/8)
s_tau = sq(m2**2 + 2*m2*m3)
S1 = s_tau + n0 + eta_dphi/2
Q_u = sq(Du*Du_e)*S1; Q_v = sq(Dv*Dv_e)*n1
Qdef = 2*(Q_u+Q_v)/sq(R0)     # polarised: both orders
# BL-level comparison: lipk0 formula per D x D
cf = pi**0.25/sq(2); cT5 = mp.mpf('1.331335')
QBL = (cf*(2*n0*n0 + 2*n0*m2) + cT5*(2*n1*m2))/sq(R0)
print('quadratic: sup_tau||(D-1)phi||<=%.2f (s_tau %.2f, eta phi\' %.2f); window sup_eta|Du|<=%.4f, |Dv|<=%.4f' %
      (S1, s_tau, eta_dphi, sq(Du*Du_e), sq(Dv*Dv_e)))
print('Z2_def (per D x D, polarised) = %.4f   vs BL-level quadratic per D x D = %.3f   ratio %.4f' % (Qdef, QBL, Qdef/QBL))
# ---------- B2: base potential (source) drift ----------
m = 2*sq(pi)*A*sq(nu); dl = m/(2*pi*R0)
print('B2: source m=%.4f  delta=m/(2 pi R0)=%.4e' % (m, dl))
for (lab, etac, aa, eta3, gam, d1) in [('eta_c=31.6', mp.mpf('31.6'), mp.mpf('15.8'), 400, mp.mpf('6.8'), None),
                                        ('eta_c=20  ', mp.mpf(20), mp.mpf(10), 400, mp.mpf('6.8'), None)]:
    q = nu/(2*R0); l = 10
    delta1 = q*(etac**2+8); dI = 16*pi**2/(4*l**2)/(etac-l)**2
    out = []
    for extra in (0, 2*dl):
        dd = delta1 + dI + extra; c0 = mp.mpf(5)/4*dl if extra else 0
        rho = (1-dd)**0.25; sr = sq(1-dd)
        l1p = 3*sr/4 - mp.mpf(3)/4 - c0; l3p = 7*sr/4 - mp.mpf(3)/4 - c0
        leak = 2*(1-(2*rho/(1+rho**2))**1.5)
        g1 = (l3p - (l3p-l1p)*(mp.mpf('1.01')*leak))/(1+(dl if extra else 0))
        out.append(g1)
    # zone 2 net min over [etac-l, eta3]
    def net(e, extra):
        U = aa*e/4 - aa**2/4 - mp.mpf(3)/4; C = q*(aa**2*e**2/4 + 3*aa*e/4)
        return U - C - (dl*(mp.mpf(5)/4 + aa*e/4) if extra else 0)
    z2 = [min(net(etac + (eta3-etac)*mp.mpf(i)/400, ex) for i in range(401)) for ex in (0, 1)]
    z3 = [(gam-3)/4 - gam**2/(4*eta3**2) - q*(gam**2/4+gam/2) - (dl*(5+gam)/4 if ex else 0) for ex in (0, 1)]
    print('B2 %s: zone1 g1 %.4f -> %.4f ; zone2 net min %.2f -> %.2f ; zone3 %.4f -> %.4f ; gap_cap -> %.4f' %
          (lab, out[0], out[1], z2[0], z2[1], z3[0], z3[1], min(out[1], z2[1], z3[1])))
# ---------- B3: E0 (frozen-mode DtN defect), trace expansion via sympy ----------
et = sp.symbols('eta', real=True)
Ph = [sp.Function('P%d' % j)(et) for j in range(1)]
P = sp.Function('P')(et); Fo = sp.Function('F')(et)
p = et**2/4 - sp.Rational(1, 2)
psi = P - p*Fo
Mop = lambda u: sp.diff(u, et, 2) - et/2*sp.diff(u, et) + u/2
M2 = sp.expand(Mop(Mop(psi)).subs(sp.Derivative(Fo, et), P).doit())
M2 = sp.expand(M2.subs({sp.Derivative(Fo, (et, k)): sp.Derivative(P, (et, k-1)) for k in range(5, 1, -1)}).subs(sp.Derivative(Fo, et), P))
coef = {}
for j in range(5):
    dj = P if j == 0 else sp.Derivative(P, (et, j))
    coef['phi%d' % j] = sp.expand(M2).coeff(dj)
rest = sp.simplify(M2 - sum(coef['phi%d' % j]*(P if j == 0 else sp.Derivative(P, (et, j))) for j in range(5)))
coef['f'] = sp.simplify(rest/Fo)
E0c = {}
for k_, c_ in coef.items():
    fn = sp.lambdify(et, c_, 'mpmath')
    E0c[k_] = sq(2*mp.quad(lambda e: fn(e)**2*mp.exp(-e**2/4), [0, mp.inf]))
sc = {'phi%d' % j: sq(nu)*R0*(sq(nu*R0))**j for j in range(5)}; sc['f'] = sq(R0)
print('B3 E0: ||E0||_H <= e0 * sum_j c_j S_j ; c_j (per scaled sup) =', {k: mp.nstr(v, 4) for k, v in E0c.items()})
print('       in physical trace sups (t_wj = sup|d_y^j w|, t_u = sup|u\'|):',
      {k: mp.nstr(e0*E0c[k]*sc[k], 4) for k in E0c})
print('       enters B_nu at (nu/R0)^2 = %.1e' % ((nu/R0)**2))
# DtN mismatch n = w1_x(R0): weighted-sup fixed point, coefficient 1/(1 - e0*2.436)
tw = 1 + mp.mpf('0.5730')*sq(2*pi); fp = 1/(1-e0*tw)
supw = lambda h: max(abs(h(mp.mpf(i)/50))*mp.exp(-(mp.mpf(i)/50)**2/8) for i in range(0, 1001))
cpf = supw(lambda e: e**2/4-mp.mpf(1)/2); czf = supw(lambda e: e/2 - (e**2/4-mp.mpf(1)/2)/2); ceta = supw(lambda e: e/2)
# weighted sups (times G e^{eta^2/8}) of: Z phi0: .5 S_phi + czf S_f ; T phi0_tau: S_phitau + cpf S_ftau ; T phi0/2
Sphi = sq(nu)*R0; Sf = sq(R0); Sy = sq(nu*R0)
cn = sq(nu)/R0**2*fp*e0   # nu * nu^{-1/2} R0^{-2}
coef_n = {'t_w': cn*Sphi*(mp.mpf(0.5) + 1 + mp.mpf(0.5)), 't_wx': cn*Sphi*R0, 't_wy': cn*Sphi*Sy*ceta,
          't_u': cn*Sf*(czf + cpf*(mp.mpf(0.5)) + cpf/2), 't_ux': cn*Sf*R0*cpf, 't_uy': cn*Sf*Sy*ceta*cpf}
print('B3 E_int(DtN): nu*sup|n| <= ', {k: mp.nstr(v, 3) for k, v in coef_n.items()}, '(x trace sups), fp=%.3f' % fp)
# Biot-Savart back-reaction into r<R0: sup|u_ind| <= C_BS sup_tau ||phi1||_H
def Jf(x):
    d = lambda e: sq(x**2 + nu*x*e**2) - R0
    return 2*mp.quad(lambda e: mp.exp(-e**2/4)/d(e)**2, [0, 1, 5, 20, mp.inf])
mp.mp.dps = 20
CBS = mp.quad(lambda t: 4*t**3*(R0+t**4)**-0.5*sq(Jf(R0+t**4)), [mp.mpf('1e-4'), mp.mpf('0.03'), mp.mpf('0.2'), 1, 3, 10, mp.inf])/(2*pi)
CBS_lo = 4*mp.mpf('1e-4')*R0**-0.5*sq(pi/2/sq(nu/2)) /(2*pi)   # int_0^{1e-16} s^{-3/4} part, J<=pi/(2 sqrt(nu/2)) s^{-3/2}
CBS += CBS_lo
print('B3 E_int(BS): sup_{r<=R0}|u_ind| <= C_BS sup||phi1||_H, C_BS = %.4e ; x n0 = %.4e D' % (CBS, CBS*n0))
u0disc = 2*R0/(1+R0)**2 + 1/(3*R0**3) + nu/(1+R0)**2
print('B3 free part in disc: sup|u0| <= %.4e ||g|| (original W^-4 data weight)' % u0disc)
