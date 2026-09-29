# 22_CERTS2 §1: exact 1-D profile of the self-similar heat-Leray kernel gradient.
# k_ij(xi) = delta_ij e^{-rho^2/4}/(4 pi) - d_i d_j Psi,  Psi'(rho) = (1 - e^{-rho^2/4})/(2 pi rho)   (nu t = 1)
# h(rho) := |grad k((rho,0))|_F  (rotation invariant).  Each component = A(rho) + B(rho) E, E = e^{-rho^2/4},
# A, B Laurent polynomials in rho (exact rationals / pi).  Output: kern_h.pkl = list of (A, B) per component,
# plus the same for d/drho of each component.
import sympy as sp, pickle
x, y = sp.symbols('x y', real=True); rho = sp.Symbol('rho', positive=True); Es = sp.Symbol('E')
r = sp.sqrt(x**2 + y**2); E = sp.exp(-r**2/4)
Gam = E/(4*sp.pi); f = (1 - E)/(2*sp.pi*r)
dPsi = [x*f/r, y*f/r]; X = [x, y]
K = [[(Gam if i == j else 0) - sp.diff(dPsi[j], X[i]) for j in range(2)] for i in range(2)]
gK = [sp.diff(K[i][j], X[k]) for i in range(2) for j in range(2) for k in range(2)]
def split(e):
    e = sp.expand(sp.simplify(e.subs({y: 0}).subs(x, rho)))
    e = sp.expand(e.subs(sp.exp(-rho**2/4), Es))
    p = sp.Poly(e, Es)
    assert p.degree() <= 1, p
    return sp.expand(p.coeff_monomial(1)), sp.expand(p.coeff_monomial(Es))
comps = [split(c) for c in gK]
dcomps = []
for A, B in comps:  # d/drho (A + B E) = A' + (B' - rho B/2) E
    dcomps.append((sp.expand(sp.diff(A, rho)), sp.expand(sp.diff(B, rho) - rho*B/2)))
for i, (A, B) in enumerate(comps): print(i, 'A =', A, '   B =', B)
pickle.dump({'c': comps, 'd': dcomps}, open('kern_h.pkl', 'wb'))
