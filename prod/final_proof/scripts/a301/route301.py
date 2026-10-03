# 301: (A) w_G obstruction (arb); (B) exact tail-energy identity for P = int_R^oo (s-s_R)^2 v'^2 (sympy);
#      (C) exact junction formula for <D v, H v>_tail (sympy, generic v); (D) crude-constant check of the Qhat level (arb).
import sympy as sp
from flint import arb, ctx
ctx.prec = 128
nu = arb(2)/65; lam0 = arb('0.98'); c = lam0 + arb(3)/4; R = arb(7)
print('(A) w_G: nu d_x^2 commutator per unit tau q(eta^4/16 + eta^2/2), q = nu/(2R0)')
for R0 in (200, 300, 400):
    q = nu/(2*R0); lo, hi = arb(1), arb(200)
    for _ in range(80):
        m = (lo+hi)/2; (lo, hi) = (m, hi) if (q*(m**4/16+m*m/2) < 1) else (lo, m)
    print('   R0 %d: q %s ; commutator = 1 (whole w_G gap) at eta* in [%s, %s]; = 0.03 at eta %s' % (R0, q.str(6), lo.str(6), hi.str(6), ((arb('0.03')*16/q)**(arb(1)/4)).str(5)))
# (B)
x, sR, l0, C = sp.symbols('eta s_R lambda0 c', positive=True)
s = sp.sqrt(x**2/16 - C); sig = s - sR; rho = sig**2
coef = sp.Rational(1, 2)*sp.diff(rho, x, 2) - sp.diff(s*rho, x) + (3*sp.diff(s, x) - l0)*rho
claim = -l0*sig**2 - 2*sR*sp.diff(s, x)*sig + sp.diff(s, x)**2 + sig*sp.diff(s, x, 2)
print('(B) P-identity coefficient: (1/2)rho\'\' - (s rho)\' + (3s\'-lam0)rho  ==  -lam0 sig^2 - 2 s_R s\' sig + s\'^2 + sig s\'\'  :', sp.simplify(coef - claim) == 0)
print('    s\'\' = ', sp.simplify(sp.diff(s, x, 2)), ' (< 0)')
# exact check of the P derivation on a concrete smooth v and tail eq p_tau = p'' + 2s p' + (3s'-lam0)p + s'' v (source-free), rho(R)=rho'(R)=0
v = sp.exp(-(x-9)**2/3)*(1+x/5); p = sp.diff(v, x)
vt = sp.diff(v, x, 2) + 2*s*sp.diff(v, x) + (sp.diff(s, x) - l0)*v
pt = sp.diff(vt, x)
lhs = rho*p*pt
rhs = -rho*sp.diff(p, x)**2 + coef*p**2 + rho*sp.diff(s, x, 2)*v*p
sub = {C: sp.Rational(173, 100), l0: sp.Rational(98, 100)}; Rn = 7; sRn = sp.sqrt(sp.Rational(49, 16) - sp.Rational(173, 100))
f = sp.lambdify(x, (lhs - rhs).subs(sub).subs(sR, sRn), 'mpmath')
import mpmath as mp; mp.mp.dps = 30
print('    int_R^oo [rho p p_tau - (-rho p\'^2 + coef p^2 + rho s\'\' v p)] d eta =', mp.nstr(mp.quad(f, [Rn, 12, 40]), 5), '(must be 0: IBP boundary terms vanish since rho(R)=rho\'(R)=0)')
# (C) <D v, H v>_tail, D = 2s d + s', H = -d^2 + lam0
Dv = 2*s*p + sp.diff(s, x)*v; Hv = -sp.diff(v, x, 2) + l0*v
form = sp.lambdify(x, (Dv*Hv).subs(sub), 'mpmath')
sv = lambda e: e.subs(sub).subs(x, Rn)
sR_, s1, s2 = [sv(sp.diff(s, x, k)) for k in range(3)]
bdry = sR_*sv(p)**2 - l0.subs(sub)*sR_*sv(v)**2 + s1*sv(v)*sv(p) - sp.Rational(1, 2)*s2*sv(v)**2
inner = mp.quad(sp.lambdify(x, (2*sp.diff(s, x)*p**2 - sp.Rational(1, 2)*sp.diff(s, x, 3)*v**2).subs(sub), 'mpmath'), [Rn, 12, 40])
print('(C) <Dv,Hv>_tail =', mp.nstr(mp.quad(form, [Rn, 12, 40]), 12), ' formula s_R v\'(R)^2 - lam0 s_R v(R)^2 + s\'_R v v\'(R) - s\'\'_R v(R)^2/2 + int(2s\'v\'^2 - s\'\'\'v^2/2) =', mp.nstr(sp.N(bdry) + inner, 12))
# (D) crude constants
sRa = (R*R/16 - c).sqrt(); s1a = R/(16*sRa); s2a = c/(16*sRa**3)
g = arb('0.97')
print('(D) s_R %s  s\'_R %s  |s\'\'_R| %s ; interior leak 4 sup s\' (1+3/(4g)) = %s vs dissipation rate 2g = %s -> crude Qhat level %s'
      % (sRa.str(5), s1a.str(5), s2a.str(4), (4*s1a*(1+3/(4*g))).str(5), (2*g).str(4), 'FAILS' if 4*s1a*(1+3/(4*g)) > 2*g else 'ok'))
