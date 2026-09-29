# Small-r form: K0(ar) = R0 - ln(ar/2) - gamma,  K1(ar) = P1/(a r)  (P1 = x K1(x) in (0,1], decreasing),
# Ez = e^{a z1} = 1 + Em1.  Singular 1/r^2 terms cancel symbolically; multiply by nu*r.
import sympy as sp, pickle
ex = pickle.load(open('kern_exact.pkl', 'rb'))
r, sig, Ez, K0, K1 = sp.symbols('r sigma Ez K0 K1', positive=True); sn = sp.Symbol('sn', real=True)
R0, P1, Em1, Lr, U, V, M = sp.symbols('R0 P1 Em1 Lr U V M', real=True)       # Lr = log(a r / 2) + gamma
a = sp.Rational(65, 4); nu = sp.Rational(2, 65)
out = []
for e in ex:
    x = e.subs({K0: R0 - Lr, K1: P1/(a*r), Ez: 1 + Em1})
    x = sp.expand(nu*r*x)
    x = sp.expand(x.subs({Em1: r*U, P1: 1 + r*V}))
    x = sp.expand(x.subs(Lr, M/r))
    pw = sorted({t.as_powers_dict().get(r, 0) for t in sp.Add.make_args(x)})
    print(len(sp.Add.make_args(x)), 'r powers', pw)
    out.append(x)
pickle.dump(out, open('kern_small.pkl', 'wb'))
