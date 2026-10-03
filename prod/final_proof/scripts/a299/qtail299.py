# 299 item 4: does the r8c outer-tail asymmetry of L in w admit <k_tau,-Lk>-commutator <= eps_Q * (Q or X^2)?  arb.
# Ground-state variables v = e^m k on eta > R (m' = eta/4 - s, s = sqrt(eta^2/16 - c)):
#   e^m L e^{-m} v = v'' + 2 s v' + (s' - lam0) v = -H v + D v,  H = -d^2 + lam0 (= r8c's U on the tail),  D = 2 s d + s'.
# Q = -<Lk,k>_w = int v'^2 + U v^2 ;  for v supported in the tail, Q' = 2 <v_tau, H v>  (exact; H symmetric, no boundary).
# Unperturbed flow (kappa = 1, N = 0): v_tau = (-H + D) v.  Chain (265 R1) asserts Q' = 2<k_tau,-Lk>_w = -2 X^2, X = ||Lk||_w.
# Test functions: v = b(eta0,l) - alpha b(eta1,l), b = (1-t^2)^4 bump, alpha fixed so the flux functional int eta e^{-m} v = 0.
from flint import arb, acb, ctx
ctx.prec = 128
lam0 = arb('0.98'); c = lam0 + arb(3)/4; R = arb(7)
def integ(f, a, b): return acb.integral(lambda z, _: f(z), a, b, rel_tol=arb(2)**-60).real
def bump(e0, l):
    def d(z, n):  # n-th derivative of (1-t^2)^4, t = (z-e0)/l
        t = (z-e0)/l; u = 1-t*t
        return [u**4, -8*t*u**3/l, (-8*u**3+48*t*t*u**2)/l**2][n]
    return d
Fm = lambda t: ((t/2)*(t*t - 16*c).sqrt() - 8*c*(t + (t*t - 16*c).sqrt()).log())/4
FR = Fm(R); mfun = lambda z: R*R/8 + (z*z-R*R)/8 - (Fm(z)-FR)      # m on the tail (m' = eta/4 - s)
def case(e0, e1, l):
    b0, b1 = bump(arb(e0), arb(l)), bump(arb(e1), arb(l))
    fl = lambda b, e: integ(lambda z: z*(-mfun(z)).exp()*b(z, 0), arb(e)-l, arb(e)+l)
    al = fl(b0, e0)/fl(b1, e1)
    def parts(b, e):
        def f(z, which):
            s = (z*z/16-c).sqrt(); sp = z/(16*s)
            v, v1, v2 = b(z, 0), b(z, 1), b(z, 2)
            Hv = -v2 + lam0*v; Dv = 2*s*v1 + sp*v; Lv = -Hv + Dv
            return {'X2': Lv*Lv, 'Y2': Hv*Hv, 'Q': v1*v1 + lam0*v*v, 'Qp': 2*Lv*Hv, 'D2': Dv*Dv, 'n2': v*v}[which]
        return {w: integ(lambda z: f(z, w), arb(e)-l, arb(e)+l) for w in ('X2', 'Y2', 'Q', 'Qp', 'D2', 'n2')}
    p0, p1 = parts(b0, e0), parts(b1, e1)          # disjoint supports: quadratic quantities add (alpha^2 on the second)
    T = {k: p0[k] + al*al*p1[k] for k in p0}
    C = T['Qp'] + 2*T['X2']                          # commutator = Q' - 2<k_tau,-Lk>_w
    print('bumps eta %g,%g l %g | X^2 %s Q %s | Q\' %s | chain claim -2X^2 %s | C/X^2 = %s | C/Q = %s | Q\'/X^2 = %s'
          % (e0, e1, l, T['X2'].str(6), T['Q'].str(6), T['Qp'].str(6), (-2*T['X2']).str(6), (C/T['X2']).str(6), (C/T['Q']).str(6), (T['Qp']/T['X2']).str(6)))
    return C/T['X2'], C/T['Q']
for e0, e1, l in [(12, 24, 3), (20, 40, 4), (40, 80, 8), (60, 120, 6), (100, 200, 10)]:
    case(e0, e1, l)
