# A5: arb enclosure of ||L T0 phi0||_H / ||phi0||_H ; A4/A3: rigorous-ish slice constants for W^-4 data
from flint import arb, acb
import sympy as sp
e=sp.symbols('e',real=True)
G=sp.exp(-e**2/4); T=G**2+e/2*G*sp.sqrt(sp.pi)*sp.erf(e/2)   # = G^2 - sqrt(pi) G' erf(e/2)
LT=sp.simplify(sp.diff(T,e,2)+e/2*sp.diff(T,e)+T/2)
f=sp.lambdify(e,LT**2*sp.exp(e**2/4),modules=[{'exp':lambda z:z.exp(),'erf':lambda z:z.erf(),'sqrt':lambda z:z.sqrt(),'pi':acb.pi()}])
I=acb.integral(lambda z,a: f(z), 0, 40).real*2 + arb(0,arb(10)**-30)
nphi=(2*arb.pi().sqrt()).sqrt()
print('A5 ||L T0 phi0||/||phi0|| in', I.sqrt()/nphi)
