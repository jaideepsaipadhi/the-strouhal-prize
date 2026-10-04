# grad E in terms of Ez = e^{a z1}, K0 = K0(a r), K1 = K1(a r) (no series), angle polynomial in sigma, sn.
import sympy as sp, pickle
z1, z2 = sp.symbols('z1 z2', real=True); a = sp.Rational(65, 4); r_ = sp.sqrt(z1**2 + z2**2)
g = sp.exp(a*z1)*sp.besselk(0, a*r_); lg = sp.log(r_)
def E_of(h, phi):
    E11 = (a*g/sp.pi if phi else 0) - sp.diff(h, z1); E12 = -sp.diff(h, z2); E22 = sp.diff(h, z1)
    return [sp.diff(E, v) for v in (z1, z2) for E in (E11, E12, E22)]
tot = [x + y for x, y in zip(E_of(g/(2*sp.pi), True), E_of(lg/(2*sp.pi), False))]
r, sig, Ez, K0, K1, K2, K3 = sp.symbols('r sigma Ez K0 K1 K2 K3', positive=True); sn = sp.Symbol('sn', real=True); RR = sp.Symbol('RR', positive=True)
out = []
for e in tot:
    e = e.replace(lambda t: isinstance(t, sp.besselk), lambda t: {0: K0, 1: K1, 2: K2, 3: K3}[int(t.args[0])])
    e = e.subs(sp.exp(a*z1), Ez).subs(sp.sqrt(z1**2 + z2**2), RR)
    e = e.subs({K3: K1 + 4*K2/(a*RR)}).subs({K2: K0 + 2*K1/(a*RR)})
    e = sp.expand(e.subs({z1: RR*(1 - 2*sig**2), z2: RR*sn}))
    for _ in range(4): e = sp.expand(e.subs(sn**2, 4*sig**2 - 4*sig**4))
    e = sp.expand(e.subs(RR, r))
    assert not (e.free_symbols & {z1, z2}), e.free_symbols
    out.append(e)
pickle.dump(out, open('kern_exact.pkl', 'wb')); print([len(sp.Add.make_args(e)) for e in out])
