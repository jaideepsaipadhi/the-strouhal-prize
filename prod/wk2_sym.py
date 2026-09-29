# wk2_sym.py -- independent symbolic derivation of the wake hierarchy (orders 2,3,4)
# via a deficit stream function (no hand-derived quadratic forms). Runs in seconds.
import sympy as sp
s, et, a, m, nu, sw = sp.symbols('s eta a m nu sw', positive=True)  # s = sqrt(x); sw = switch for nu*u_xx
Ls = sp.log(s)          # ln x = 2 ln s
g = sp.exp(-et**2)
P1 = sp.sqrt(sp.pi)/2*sp.erf(et)                      # P1' = g
f2 = sp.exp(-2*et**2)/2 + sp.sqrt(sp.pi)/2*et*sp.erf(et)*g
F2 = (sp.sqrt(sp.pi/2)*sp.erf(sp.sqrt(2)*et) - sp.diff(f2, et) - 2*et*f2)/2
assert sp.simplify(sp.diff(F2, et) - f2) == 0
P3, Pi3, P4, Pi4 = [sp.Function(n)(et) for n in ('P3', 'Pi3', 'P4', 'Pi4')]
P3m, Pi3m = [sp.Function(n)(et) for n in ('P3m', 'Pi3m')]
b3, b3m = sp.symbols('beta3 beta3m')
# Psi with eps = Psi_y, v_eps = Psi_x ; Psi = sqrt(4 nu x) * sum a^n x^{-n/2} (P_n + ln x Pi_n)
X = s**2
lnx = 2*Ls
Psi = sp.sqrt(4*nu)*s*(a/s*P1 + a**2/s**2*F2 + a**3/s**3*(P3 + lnx*Pi3)
                       + a*m/s**3*(P3m + lnx*Pi3m) + a**4/s**4*(P4 + lnx*Pi4))
def dX(G): return sp.diff(G, s)/(2*s) - et/(2*s**2)*sp.diff(G, et)
def dy(G): return sp.diff(G, et)/(sp.sqrt(4*nu)*s)
Ue = 1 + m/X
Uep = -m/X**2
eps = dy(Psi)
u = Ue - eps
v = dX(Psi) - Uep*sp.sqrt(4*nu)*s*et   # v_y = -u_x  =>  v = Psi_x - Ue' y
R = u*dX(u) + v*dy(u) - Ue*Uep - nu*dy(dy(u)) - sw*nu*dX(dX(u))
R = sp.expand(R)
def coef(expr, pw, lg):
    c = sp.expand(expr*s**pw)
    c = c.subs(Ls, sp.Symbol('LL'))
    c = sp.expand(c)
    c = c.coeff(sp.Symbol('LL'), lg)
    return c
def leading(expr, pw):
    # terms with s^{-pw} exactly: substitute s->1/t, take t^pw coefficient
    t = sp.Symbol('t', positive=True)
    e = sp.expand(expr.subs(Ls, sp.Symbol('LL')).subs(s, 1/t))
    return sp.expand(e).coeff(t, pw)
LL = sp.Symbol('LL')
out = {}
for pw in (4, 5, 6):
    out[pw] = leading(R, pw)
    print('order s^-%d coefficients by monomial in a,m,nu:' % pw)
    print(sp.Poly(out[pw], a, m, sw).as_dict().keys())
import pickle
pickle.dump(out, open('/root/cyl/prod/wk2_sym.pkl', 'wb'))
# ---- order 2 check (s^-4, a^2): should be -(1/4)(f2''+2eta f2'+4f2) + (1/2)g^2 * ... up to sign
o4 = sp.expand(out[4])
c2 = o4.coeff(a, 2).subs({m: 0, sw: 0})
print('order2 residual (should be 0):', sp.simplify(c2))
# ---- order 3 (s^-5): a^3 part
o5 = sp.expand(out[5])
c3 = o5.coeff(a, 3).subs({m: 0, sw: 0})
c3 = sp.expand(c3)
c3L = c3.coeff(LL, 1); c3_0 = c3.coeff(LL, 0)
f3 = sp.diff(P3, et); ph3 = sp.diff(Pi3, et)
h = sp.diff(g, et, 2)
# expect log part = -(1/4) L3 phi3 ; test with phi3 = b3*h
print('order3 log part with Pi3=b3*g\' :', sp.simplify(c3L.subs(Pi3, b3*sp.diff(g, et)).doit()))
# non-log part: express as -(1/4)[f3''+2eta f3'+6f3] + b3 h - Q ; get S3 := -4Q
c30 = c3_0.subs(Pi3, b3*sp.diff(g, et)).doit()
lin = -sp.Rational(1, 4)*(sp.diff(f3, et, 2) + 2*et*sp.diff(f3, et) + 6*f3) + b3*h
Qrest = sp.simplify(sp.expand(c30 - lin))
print('order3 remainder (c30 - [-(1/4)L3 f3 + b3 h]) =', Qrest)
S3_wk0 = 6*f2*g - 2*F2*sp.diff(g, et)
print('check -4*? : c30-lin + ... ; (c30-lin) - (S3_wk0/4) =', sp.simplify(Qrest - S3_wk0/4))
print('                               (c30-lin) + (S3_wk0/4) =', sp.simplify(Qrest + S3_wk0/4))
# ---------------- part 2: order-3 source (a m) and streamwise-diffusion (a nu) pieces
c3m = sp.expand(o5.coeff(a, 1).coeff(m, 1).subs(sw, 0))
c3n = sp.expand(o5.coeff(a, 1).coeff(sw, 1).subs(m, 0))
gp = sp.diff(g, et)
tst = c3m.subs({P3m: -2*P1, Pi3m: sp.Rational(1, 4)*gp}).doit()
print('order3 a*m residual with f3m=-2g, phi3m=(1/4)g\'\' :', sp.simplify(tst))
# a*nu piece lives in the SAME Psi slot only if we add it; check forcing: residual with nothing added
print('order3 a*nu forcing (no correction added) / g:', sp.simplify(c3n/g))
print('  compare -(1/4)*L3(g4/16)... : want c3n + (1/4)L3(f) = 0 with f=g4/16 ->',
      sp.simplify(c3n + sp.Rational(1,4)*(sp.diff(sp.diff(g,et,4)/16,et,2)+2*et*sp.diff(sp.diff(g,et,4)/16,et)+6*sp.diff(g,et,4)/16)))
# solvability integrals for beta3 and int S3
H2 = 4*et**2 - 2
S3 = 6*f2*g - 2*F2*gp
I1 = sp.integrate(sp.expand(S3*H2), (et, -sp.oo, sp.oo))
I0 = sp.integrate(sp.expand(S3), (et, -sp.oo, sp.oo))
print('int S3 H2 =', sp.nsimplify(sp.simplify(I1)), sp.N(I1, 20), ' 2sqrt(pi/3)=', sp.N(2*sp.sqrt(sp.pi/3), 20))
print('int S3 /4 =', sp.simplify(I0/4), sp.N(I0/4, 20))
# order-4 forcing expression (a^4, m=0, sw=0) with P4=Pi4=0 ; log and non-log parts
o6 = sp.expand(out[6])
b3v = -1/(16*sp.sqrt(3))
c4 = sp.expand(o6.coeff(a, 4).subs({m: 0, sw: 0}))
c4 = c4.subs({P4: 0, Pi4: 0, Pi3: b3v*gp}).doit()
c4 = sp.expand(c4)
c4L = sp.simplify(c4.coeff(LL, 1)); c40 = sp.simplify(c4.coeff(LL, 0))
pickle.dump({'c4L': c4L, 'c40': c40, 'c3n': c3n}, open('/root/cyl/prod/wk2_sym4.pkl', 'wb'))
print('c4L =', c4L)
print('c40 =', c40)
# a^2 m order-4 piece with f3m, phi3m inserted
c4m = sp.expand(o6.coeff(a, 2).coeff(m, 1).subs(sw, 0))
c4m = sp.expand(c4m.subs({P3m: -2*P1, Pi3m: sp.Rational(1, 4)*gp}).doit())
c4mL = sp.simplify(c4m.coeff(LL, 1)); c4m0 = sp.simplify(c4m.coeff(LL, 0))
print('c4mL =', c4mL); print('c4m0 =', c4m0)
pickle.dump({'c4L': c4L, 'c40': c40, 'c4mL': c4mL, 'c4m0': c4m0}, open('/root/cyl/prod/wk2_sym4.pkl', 'wb'))
