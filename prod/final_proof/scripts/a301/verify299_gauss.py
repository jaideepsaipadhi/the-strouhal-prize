# 301 step 0: INDEPENDENT check of 299 (no H/D decomposition).  arb, prec 128.
# SANITY: same computation in the pure Gaussian weight w_G = e^{eta^2/4} (m = eta^2/8): must give (Q'+2X^2)/X^2 = 0.
# Work directly in k = e^{-m} v with the r8c tail weight w = e^{2m} (m' = eta/4 - sqrt(eta^2/16 - c)).
#   Q(k)   = -<Lk, k>_w,  X^2 = ||Lk||_w^2,
#   Q'(true, unperturbed flow k_tau = Lk) = d/dt Q(k + t Lk)|_0 = -<L(Lk), k>_w - ||Lk||_w^2,
#   chain (265 R1) claims Q' = 2<k_tau, -Lk>_w = -2 X^2.
# Conjugated operators are generated symbolically (sympy): e^m d(e^{-m}u) = u' - m'u, so no large exponentials appear.
import sympy as sp
from flint import arb, acb, ctx
ctx.prec = 128
eta, t0, l = sp.symbols('eta t0 l', real=True)
lam0 = sp.Rational(98, 100); c = lam0 + sp.Rational(3, 4)
mp = eta/4
D1 = lambda u: sp.diff(u, eta) - mp*u
Lc = lambda u: D1(D1(u)) + eta/2*D1(u) + u           # e^m L e^{-m}
tt = (eta - t0)/l; b = (1 - tt**2)**4
Lb = sp.simplify(Lc(b)); LLb = Lc(Lb)
fn = {'sqrt': lambda x: x.sqrt(), 'exp': lambda x: x.exp(), 'log': lambda x: x.log()}
def mk(expr):
    f = sp.lambdify((eta, t0, l), expr, modules=[fn])
    return f
fb, fLb, fLLb = mk(b), mk(Lb), mk(LLb)
R = arb(7); cA = arb('0.98') + arb(3)/4
Fm = lambda t: ((t/2)*(t*t - 16*cA).sqrt() - 8*cA*(t + (t*t - 16*cA).sqrt()).log())/4
mfun = lambda z: z*z/8
def integ(f, a, b_): return acb.integral(lambda z, _: f(z), a, b_, rel_tol=arb(2)**-60).real
def case(e0, e1, L):
    e0, e1, L = arb(e0), arb(e1), arb(L)
    fl = lambda e: integ(lambda z: z*(-mfun(z)).exp()*fb(z, e, L), e - L, e + L)
    al = fl(e0)/fl(e1)
    def q(e):
        X2 = integ(lambda z: fLb(z, e, L)**2, e - L, e + L)
        Q = -integ(lambda z: fLb(z, e, L)*fb(z, e, L), e - L, e + L)
        LL = integ(lambda z: fLLb(z, e, L)*fb(z, e, L), e - L, e + L)
        return X2, Q, LL
    a0, a1 = q(e0), q(e1)
    X2 = a0[0] + al*al*a1[0]; Q = a0[1] + al*al*a1[1]; LL = a0[2] + al*al*a1[2]
    Qp = -LL - X2
    print('bumps %s,%s l %s | X^2 %s | Q %s | Q\'true %s | Q\'/X^2 %s | Q\'/Q %s | (Q\'+2X^2)/X^2 %s'
          % (e0, e1, L, X2.str(6), Q.str(6), Qp.str(6), (Qp/X2).str(6), (Qp/Q).str(6), ((Qp + 2*X2)/X2).str(6)))
for e0, e1, L in [(12, 24, 3), (20, 28, 3)]:
    case(e0, e1, L)
