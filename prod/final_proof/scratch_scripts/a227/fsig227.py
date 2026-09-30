"""fsig227.py -- 227 §1: arb constants for the f_sigma column (G-profile norms, mu bounds, eps M f_sigma, sups).
H = L^2(e^{eta^2/4} d eta), G = e^{-eta^2/4}, T0 h = G h - G' int_0^eta h."""
from flint import arb, acb, ctx
ctx.prec = 160
pi = arb.pi(); spi = pi.sqrt(); e0 = arb('0.1550518')
def H2(f, L=40):  # ||f||_H^2 on [-L, L] (integrand even, Gaussian; tail < e^{-L^2/8} poly, added as ball)
    v = 2*acb.integral(lambda z, _: (z*z/4).exp()*f(z)*f(z), 0, L, rel_tol=arb(2)**-80).real
    return v + arb(0, arb(10)**-60)
G = lambda z: (-(z*z)/4).exp()
T0G = lambda z: G(z)**2 + z/2*G(z)*spi*(z/2).erf()           # G*G - G' * sqrt(pi) erf(eta/2)
nG, nG2, nT0G = H2(G).sqrt(), H2(lambda z: G(z)**2).sqrt(), H2(T0G).sqrt()
k = 2*nG2/(2*spi)                                            # |mu| <= eps k ||f||_H   (mu = 2 eps int G f / 2 sqrt pi)
g3 = lambda s2: abs((arb(3)/2 - s2/4)*s2.sqrt()/2)*(-s2/4).exp()   # |G'''| = |eta(3/2 - eta^2/4)/2| G  -> crit pts eta^2 = 6 -+ 2 sqrt6
supG = [arb(1), 1/(2*arb(1).exp()).sqrt(), arb(1)/2, max([g3(6 - 2*arb(6).sqrt()), g3(6 + 2*arb(6).sqrt())], key=lambda x: x.upper())]
u = lambda v: '%.5f' % float(arb(v.upper()).mid())
print('||G||_H', u(nG), ' ||G^2||_H', u(nG2), ' ||T0 G||_H', u(nT0G), ' k', u(k))
print('sup|G^(j)|, j=0..3:', ', '.join(u(s) for s in supG))
# eps M (mu G) = eps (mu' T0G - mu G^2):  per unit ||f||, window: eps0^2 k [ ||T0G|| (r_tau + 1/2) + ||G^2|| ]
for rt in (1, 2, 4):
    print('  ||eps M(mu G)||_J / (eps0^2 ||f||_J) with ||f_tau||/||f|| = %d: %s ; x eps0^2 = %s' % (rt, u(k*(nT0G*(rt+arb(1)/2) + nG2)), u(e0**2*k*(nT0G*(rt+arb(1)/2) + nG2))))
# phi-leak (already in a): eps0^2 l/(1-eps0 C_L~), l = leakc lT1/(1-eps0 Tb)
l = arb('1.44721')*arb('0.941947')/(1 - e0*arb('1.675109'))
print('leak term in a (agrp_phi): eps0^2 l/(1-eps0 C_L~) =', u(e0**2*l/(1 - e0*arb('1.3463'))))
