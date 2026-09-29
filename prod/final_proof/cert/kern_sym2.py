# Symbolic, cancellation-free form of grad E (2-D Oseen velocity tensor) for |z| >= r_min, with
# e^{x}K_nu(x) = sqrt(pi/(2x)) * [ sum_{k<L} a_k(nu) x^-k + th_nu a_L(nu) x^-L ],  th_nu in [0,1]
# (DLMF 10.40(ii): x>0, nu real, L >= nu - 1/2: remainder bounded by, and same sign as, first neglected term).
import sympy as sp, pickle
L = 6
z1, z2 = sp.symbols('z1 z2', real=True)
a = sp.Rational(65, 4)                    # a = 1/(2 nu), nu = 2/65
r_ = sp.sqrt(z1**2 + z2**2)
g = sp.exp(a*z1)*sp.besselk(0, a*r_)
lg = sp.log(r_)
def E_of(h, with_phi):
    E11 = (a*g/sp.pi if with_phi else 0) - sp.diff(h, z1); E12 = -sp.diff(h, z2); E22 = sp.diff(h, z1)
    return [sp.diff(E, v) for v in (z1, z2) for E in (E11, E12, E22)]
Eg = E_of(g/(2*sp.pi), True); El = E_of(lg/(2*sp.pi), False)
r, sig, rho, q, S, th0, th1 = sp.symbols('r sigma rho q S th0 th1', positive=True)
sn = sp.Symbol('sn', real=True)
K0, K1, K2, K3 = sp.symbols('K0 K1 K2 K3')
def ak(nu, k):
    p = sp.Integer(1)
    for j in range(1, k+1): p *= (4*nu**2 - (2*j-1)**2)
    return p/(sp.factorial(k)*8**k)
x = a*r
P = {nu: sum(ak(nu, k)/x**k for k in range(L)) + (th0 if nu == 0 else th1)*ak(nu, L)/x**L for nu in (0, 1)}
def conv(e):
    e = e.subs({sp.besselk(2, a*r_): sp.Symbol('K2'), sp.besselk(3, a*r_): sp.Symbol('K3')})
    e = e.replace(lambda t: isinstance(t, sp.besselk), lambda t: {0: K0, 1: K1, 2: K2, 3: K3}[int(t.args[0])])
    e = e.subs({K3: K1 + 4*K2/(a*r_)}).subs({K2: K0 + 2*K1/(a*r_)})
    # every Bessel term carries exp(a z1): e^{a z1} K_nu(a r) = q S P_nu  (q = e^{-a(r - z1)})
    e = sp.expand(e)
    e = e.subs({K0: sp.exp(-a*z1)*q*S*P[0], K1: sp.exp(-a*z1)*q*S*P[1]})
    rr_ = sp.Symbol('RR', positive=True)
    e = e.subs(sp.sqrt(z1**2 + z2**2), rr_)
    e = e.subs({z1: rr_*(1 - 2*sig**2), z2: rr_*sn})
    e = sp.expand(e)
    for _ in range(4): e = sp.expand(e.subs(sn**2, 4*sig**2 - 4*sig**4))
    e = e.subs(rr_, r)
    return sp.expand(e)
out = {'g': [conv(e) for e in Eg], 'l': [conv(e) for e in El]}
for k in ('g', 'l'):
    for i, e in enumerate(out[k]):
        bad = [t for t in e.free_symbols if t.name in ('z1', 'z2', 'K0', 'K1', 'K2', 'K3')]
        print(k, i, 'terms', len(sp.Add.make_args(e)), 'leftover', bad)
pickle.dump(out, open('kern_sym2.pkl', 'wb'))
