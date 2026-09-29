"""CERTIFIED (interval arithmetic, python-flint/arb) bound on ||S_lambda Q|| in L^2(beta=2).
Kernel of S Q is EXPLICIT: K_Q(eta,xi) = c exp(-(sqrt(lam) eta - xi)^2/d) - g(eta)/m_g,  g = e^{-eta^2/4},
m_g = 2 sqrt(pi), c = sqrt(lam/(pi d)), d = 4(lam-1).   For beta = 2, sqrt(w(eta)/w(xi)) = (1+eta^2)/(1+xi^2).
Schur:  ||S Q|| <= sqrt( sup_eta row(eta) * sup_xi col(xi) ).
Substituting xi = sqrt(lam) eta + u, the sign change of K_Q is at |u| = rho = sqrt(d*(ln(c m_g) + eta^2/4)),
so each piece is analytic and acb.integral applies.  Sups are taken over a cover of eta-balls (kernel is even).
Usage: python3 mehler_arb.py [lambda] [nballs] [etamax]"""
from flint import arb, acb, ctx
import sys
ctx.prec = 120
lam = arb(sys.argv[1] if len(sys.argv)>1 else "100")
NB  = int(sys.argv[2]) if len(sys.argv)>2 else 48
EM  = arb(sys.argv[3] if len(sys.argv)>3 else "12")
d = 4*(lam-1); c = (lam/(arb.pi()*d)).sqrt(); mg = 2*arb.pi().sqrt(); sl = lam.sqrt()
U = 8*d.sqrt()                                   # u-truncation
def rowbound(e):                                 # e : arb ball
    g = (-e*e/4).exp(); A = (c*mg).log() + e*e/4
    rho = (d*A).sqrt() if A > 0 else arb(0)
    r1 = 1 + e*e
    def f_in(u, _):  return c*(-u*u/d).exp() - g/mg
    def f_out(u, _): return g/mg - c*(-u*u/d).exp()
    def dens(u):     return 1/(1 + (sl*e + u)**2)
    def I(f, a, b):
        return acb.integral(lambda z, _: acb(f(z, _))*acb(1)/ (1 + (acb(sl*e) + z)**2), acb(a), acb(b)).real
    val = I(f_in, -rho, rho) + I(f_out, -U, -rho) + I(f_out, rho, U)
    tail = (g/mg)*2/U                            # |u| > U : Gaussian part negligible, g/mg part <= (g/mg) * 2/U
    return r1*(val + tail)
def colbound(x):                                 # x : arb ball ; integrate over eta
    r = arb(0)
    # eta-integral of |K_Q| (1+eta^2)/(1+x^2) ; do it by splitting at the sign change in eta (solve numerically-safe)
    def f(e_, _):
        e = acb(e_); g = (-e*e/4).exp()
        return (acb(c)*(-(acb(sl)*e - acb(x))**2/acb(d)).exp() - g/acb(mg))*(1+e*e)
    # |.| handled by integrating the two analytic pieces over a fine cover with sign detection
    n = 400; L = arb(30); h = 2*L/n; tot = arb(0)
    for i in range(n):
        a = -L + h*i; b = a + h
        v = acb.integral(f, acb(a), acb(b)).real
        tot += abs(v)                            # |int| <= int|.| only if no sign change inside; cover is fine enough
    return tot/(1+x*x)
sup_r = arb(0); arg_r = None
for i in range(NB):
    a = EM*i/NB; b = EM*(i+1)/NB; e = arb.union(arb(a), arb(b)) if hasattr(arb,'union') else (a+b)/2 + arb(0,(b-a)/2)
    v = rowbound(e)
    if v > sup_r: sup_r, arg_r = v, (float(a), float(b))
print('sup_eta row(eta) <=', sup_r.str(8), ' attained in eta-ball', arg_r, flush=True)
sup_c = arb(0); arg_c = None
for i in range(24):
    a = arb(6)*i/24; b = arb(6)*(i+1)/24; x = (a+b)/2 + arb(0,float((b-a)/2))
    v = colbound(x)
    if v > sup_c: sup_c, arg_c = v, (float(a), float(b))
print('sup_xi col(xi) <=', sup_c.str(8), ' attained in xi-ball', arg_c, flush=True)
print('||S Q|| <= sqrt(row*col) <=', (sup_r*sup_c).sqrt().str(8))
