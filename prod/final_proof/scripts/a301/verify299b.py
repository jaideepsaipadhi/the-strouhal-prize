# 301 step 1b: second independent arb check of 299 with DIFFERENT test functions: k itself is a polynomial bump
# (1-t^2)^6 in eta (not e^{-m} x bump), odd-extended, flux fixed by a second bump.  k-variables, no transform:
#   true Q' (k_tau = Lk) = -<L^2 k,k>_w - X^2 ;  chain 2<k_tau,-Lk>_w = -2X^2 ;  C = true - chain.
# Includes a bump straddling the junction R = 7 and the w_G control (C = 0).  Half-line integrals.
import sympy as sp
from flint import arb, acb, ctx
ctx.prec = 128
lam0 = arb('0.98'); c = lam0 + arb(3)/4; R = arb(7)
Fm = lambda t: ((t/2)*(t*t - 16*c).sqrt() - 8*c*(t + (t*t - 16*c).sqrt()).log())/4
def integ(f, a, b): return acb.integral(lambda z, _: f(z), a, b, rel_tol=arb(2)**-70).real
x = sp.symbols('x')
def polys(e0, l):
    t = (x - sp.nsimplify(e0))/sp.nsimplify(l); k = sp.expand((1 - t**2)**6)
    L = lambda f: sp.expand(sp.diff(f, x, 2) + x/2*sp.diff(f, x) + f)
    Lk = L(k); return [[sp.Rational(a) for a in sp.Poly(p, x).all_coeffs()] for p in (k, Lk, L(Lk))]
def peval(cf, z):
    s = 0*z
    for a in cf: s = s*z + arb(int(a.p))/int(a.q)
    return s
wG = lambda z: (z*z/4).exp()
wcore = wG
wtail = lambda z: (2*(R*R/8 + (z*z - R*R)/8 - (Fm(z) - Fm(R)))).exp()
def quad(e0, l, gauss):
    ck, cL, cLL = polys(e0, l); a, b = arb(e0) - arb(l), arb(e0) + arb(l)
    pieces = [(a, b, wG)] if gauss else ([(a, R, wcore), (R, b, wtail)] if a < R < b else [(a, b, wtail if a >= R else wcore)])
    I = lambda f: sum(integ(lambda z: f(z)*wf(z), p, q) for p, q, wf in pieces)
    return dict(X2=I(lambda z: peval(cL, z)**2), Q=-I(lambda z: peval(cL, z)*peval(ck, z)),
                LL=I(lambda z: peval(cLL, z)*peval(ck, z)), fl=integ(lambda z: z*peval(ck, z), a, b))
def case(e0, e1, l, gauss=False):
    A, B = quad(e0, l, gauss), quad(e1, l, gauss); al = A['fl']/B['fl']
    X2 = A['X2'] + al*al*B['X2']; Q = A['Q'] + al*al*B['Q']; LL = A['LL'] + al*al*B['LL']
    Qp = -LL - X2; C = Qp + 2*X2
    print('%s k-bumps %g,%g l %g | X^2 %s Q %s | true Q\' %s | C/X^2 %s | true Q\'/X^2 %s | true Q\'/Q %s'
          % ('w_G ' if gauss else 'r8c ', e0, e1, l, X2.str(5), Q.str(5), Qp.str(5), (C/X2).str(6), (Qp/X2).str(5), (Qp/Q).str(5)), flush=True)
for e0, e1, l in [(6.5, 13, 1.5), (15, 30, 5), (50, 100, 25), (150, 300, 15)]:
    case(e0, e1, l)
case(3, 5, 1, True); case(10, 20, 3, True)
