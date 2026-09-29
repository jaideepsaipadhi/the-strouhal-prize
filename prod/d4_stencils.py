"""D4 -- EXPLICIT TRUNCATION CONSTANTS OF EVERY STENCIL IN omann.assemble (symbolic Taylor, no numerics).
Each entry: (discrete) - (continuum) = C * step^2 * (named derivative) + O(step^3). With D2's MMS these are
the ONLY sources of the discretisation defect besides the outer-row term (D17, certified) and the Fourier
truncation of the spectral outer-row operators (Dth, D2th, Lam), which is sum_{|m|>Nt/2} of the data's
Fourier tail."""
import sympy as sp
h, x, p, a = sp.symbols('h x phi a', real=True)
f = sp.Function('f')
S = lambda e, n=5: sp.series(e, h, 0, n).removeO()

print("RADIAL (xi) stencils, step h:")
e = S((f(x+h) - 2*f(x) + f(x-h))/h**2 - f(x).diff(x, 2)); print("  central 2nd diff  :", sp.simplify(e.coeff(h, 2)), "* h^2")
e = S((f(x+h) - f(x-h))/(2*h) - f(x).diff(x)); print("  central 1st diff  :", sp.simplify(e.coeff(h, 2)), "* h^2")
e = S((3*f(x) - 4*f(x-h) + f(x-2*h))/(2*h) - f(x).diff(x)); print("  one-sided (outer) :", sp.simplify(e.coeff(h, 2)), "* h^2")

# Woods, log-radial: psi(0)=psi'(0)=0, s := psi'' (at theta fixed); om r^2 = -(psi'' + psi_thth)
print("\nWOODS wall row, om_0 + (1/2)e^{2h} om_1 + 3 psi_1/h^2 (om_j r_j^2 = -(psi_xixi + psi_thth)):")
s0, s1, s2, s3, T2 = sp.symbols('s0 s1 s2 s3 T2')   # psi''(0), psi'''(0), psi''''(0), psi^(5)(0); T2 = d^2/dxi^2 psi_thth at wall
psi = lambda y: s0*y**2/2 + s1*y**3/6 + s2*y**4/24 + s3*y**5/120
pss = lambda y: sp.diff(psi(sp.Symbol('y')), sp.Symbol('y'), 2).subs(sp.Symbol('y'), y)
om0 = -s0
om1r2 = -(pss(h) + T2*h**2/2)                 # psi_thth(h) = T2 h^2/2 + ...  (psi_thth(0)=d psi_thth(0)=0)
woods = sp.expand(om0 + sp.Rational(1, 2)*om1r2 + 3*psi(h)/h**2)
print("  defect =", sp.collect(S(woods, 4), h), "   [s2 = d^2/dxi^2 psi_xixi at wall]")

print("\nANGULAR (wake-mapped th = phi - a sin phi), step d = dphi:")
d = sp.Symbol('d', positive=True)
th = lambda q: q - a*sp.sin(q); gp = lambda q: 1 - a*sp.cos(q)
F = sp.Function('F')
Fth = lambda q: F(th(q))
lap = (1/(gp(p)*d**2))*((Fth(p+d) - Fth(p))/gp(p + d/2) - (Fth(p) - Fth(p-d))/gp(p - d/2))
cont = sp.Subs(sp.Derivative(F(sp.Symbol('u')), sp.Symbol('u'), 2), sp.Symbol('u'), th(p)).doit()
e = sp.series(lap, d, 0, 3).removeO()
c2 = sp.simplify(e.coeff(d, 2))
print("  conservative d_thth: leading d^2 coefficient =")
print("   ", sp.simplify(c2))
e1 = sp.series((Fth(p+d) - Fth(p-d))/(2*d*gp(p)), d, 0, 3).removeO()
print("  central d_th:        leading d^2 coefficient =")
print("   ", sp.simplify(e1.coeff(d, 2)))
