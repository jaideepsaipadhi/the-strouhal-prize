# asm-T-analytic: evaluates the closed-form 1-D Gaussian integrals in ASM_T_ANALYTIC.md (~20 s, mpmath 25 digits, NOT interval)
import sympy as sp
from mpmath import mp, quad, inf, sqrt, pi, e, mpf
mp.dps = 25
x = sp.symbols('x', real=True)
G = sp.exp(-x**2/4); Phi = sp.sqrt(sp.pi)*(1+sp.erf(x/2)); nG2 = 2*sp.sqrt(sp.pi)
v = (G**2 + x/2*G*Phi)/sp.sqrt(nG2)                     # v = T e0
f = lambda ex: sp.lambdify(x, ex, 'mpmath')
I = lambda ex: quad(f(ex), [-inf, -3, 0, 3, inf])
t2 = I(v**2/G); iv = I(v)
Dv = I(sp.diff(v, x)**2/G) - t2/2 + iv**2/(2*sqrt(pi))/2
negLt = -(sp.diff(v, x, 2) + x/2*sp.diff(v, x) + v/2) + sp.Float(str(iv), 25)/(2*nG2)*G
beta = sqrt(I((G*negLt)**2/G)/2)
vf = f(v); Gf = f(G)
tail = lambda s0: quad(lambda s: s/2*vf(s), [s0, inf])
b2 = quad(lambda s: (Gf(s)*vf(s)+Gf(s)*tail(s))**2/Gf(s), [-inf, -4, 0, 4, inf]) - t2**2
Tn = sqrt((1+t2+sqrt((t2-1)**2+4*b2))/2)
s = mpf('0.17'); alpha = max(max((1+s)*(n-1)**2/mpf(n)**2+(1+1/s)*(n-1)/(e*mpf(n)**2) for n in range(2, 4000)), 1+s+(1+1/s)/(e*4000))
CT = sqrt((2*Dv+alpha+sqrt((2*Dv-alpha)**2+8*beta**2))/2)
print('t2', t2, '(2pi/3+sqrt3 =', 2*pi/3+sqrt(3), ')  b2', b2, '  ||T|| <=', Tn)
print('Dv', Dv, '(1+pi/3 =', 1+pi/3, ')  beta', beta, '  alpha', alpha, '  C_T <=', CT)
A = 1.52/sqrt(4*pi*0.0431); print('A', A, ' threshold R0 >', (2*A*CT)**2)
