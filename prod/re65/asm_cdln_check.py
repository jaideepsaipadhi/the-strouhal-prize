# asm-cd-lnR: exact symbolic check that psi = r^{-1/2}(1+k*sigma)^{-b}, nu*k*b = 1/2,
# is an L-supersolution (L = d1 - nu*Lap) for r >= r0, sigma = r - x1 in [0, 2r].
import sympy as s
r, sg = s.symbols('r sigma', positive=True)
def L(f, nu):
    fr, fs = s.diff(f, r), s.diff(f, sg)
    lap = s.diff(f, r, 2) + 2*s.diff(f, r, sg)*sg/r + s.diff(f, sg, 2)*2*sg/r + fr/r + fs/r
    return -nu*lap + fr*(r - sg)/r - fs*sg/r
# 1) validate the (r,sigma) calculus against Cartesian at random points
X, Y = s.symbols('X Y', real=True)
R_ = s.sqrt(X**2 + Y**2); S_ = R_ - X
nu = s.Rational(1, 25)
b = s.Symbol('b', positive=True)
f = r**s.Rational(-1, 2)*(1 + sg/(2*nu*b))**(-b)
fc = f.subs({r: R_, sg: S_}, simultaneous=True).subs(b, s.Rational(1, 7))
Lc = -nu*(s.diff(fc, X, 2) + s.diff(fc, Y, 2)) + s.diff(fc, X)
Lr = L(f, nu).subs(b, s.Rational(1, 7))
for (xx, yy) in [(3.1, 0.4), (-7, 2), (60, -5), (0.5, 9)]:
    rr = (xx**2+yy**2)**0.5
    print('calc check', float(Lc.subs({X: xx, Y: yy})), float(Lr.subs({r: rr, sg: rr-xx})))
# 2) exact expression: L(psi)/psi * r^2 * (1+k sigma)^2 as polynomial
for bv in [s.Rational(1, 2), s.Rational(1, 4), s.Rational(1, 8), s.Rational(1, 12)]:
    ff = f.subs(b, bv)
    k = 1/(2*nu*bv)
    P = s.expand(s.simplify(L(ff, nu)/ff*r**2*(1 + k*sg)**2))
    print('b =', bv, 'k =', k, ' P(r,sigma) =', P)
# 3) psi1 = (1+sigma)^(-1/2): exact L psi1 = (1/r)(1+s)^(-5/2)[nu/2+(1/2-nu)s+s^2/2] >= 0 for nu<1/2
nuS = s.Symbol('nu', positive=True)
g = (1 + sg)**s.Rational(-1, 2)
print('psi1 identity residual:', s.simplify(L(g, nuS) - (1/r)*(1+sg)**s.Rational(-5, 2)*(nuS/2 + (s.Rational(1, 2)-nuS)*sg + sg**2/2)))
