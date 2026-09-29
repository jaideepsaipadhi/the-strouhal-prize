# asm-ct-analytic: evaluates the 1-D Gaussian integrals in ASM_CT.md and the 3x3 bound matrices (~2 s).
from mpmath import mp, quad, exp, erf, sqrt, pi, inf, matrix, diag, eig
mp.dps = 25
G = lambda x: exp(-x**2/4); IG = lambda x: sqrt(pi)*(1+erf(x/2)); w = lambda x: exp(x**2/4)
p1 = lambda x: -x/2*G(x); Q = lambda f: quad(f, [-inf, 0, inf])
def perp(f, drop1=False):   # ||(I-P0[-P1])f||_H
    n = Q(lambda x: f(x)**2*w(x)) - Q(f)**2/(2*sqrt(pi))
    if drop1: n -= Q(lambda x: f(x)*p1(x)*w(x))**2/sqrt(pi)
    return sqrt(n)
G3 = Q(lambda x: G(x)**3); AG = Q(lambda x: G(x)*(x**2-1)*IG(x)**2/4); Acc = Q(lambda x: G(x)**3*(x**2-1)/4)
va = lambda x: G(x)**2*(x**2-1)*IG(x); vc = lambda x: G(x)**3*(x**2-1)
sup = 2*exp(-1.5)  # sup G^2 (eta^2-1)
# ||T||
N = matrix(3, 3); N[0,0] = G3+2*AG; N[1,1] = Q(lambda x: G(x)*p1(x)**2)+2*Acc; N[2,2] = 1+sup/2
N[0,2] = N[2,0] = perp(lambda x: G(x)**3, True)+perp(va)/2
N[1,2] = N[2,1] = perp(lambda x: G(x)**2*p1(x), True)+perp(vc)/2
S = diag([1/sqrt(2*sqrt(pi)), 1/sqrt(sqrt(pi)), 1]); print('||T|| <=', sqrt(max(eig(S*N*S)[0])))
# C_T
beta = perp(lambda x: G(x)**2); gam = perp(lambda x: sqrt(2)*G(x)**2-G(x)**3); zc2 = G3/4
M = matrix(3, 3); M[0,0] = AG+2*sqrt(pi)-G3; M[1,1] = zc2+Acc; M[2,2] = 1+sup/4+beta**2/(2*sqrt(pi))
M[0,2] = M[2,0] = perp(va)/4+gam; M[1,2] = M[2,1] = sqrt(zc2)+perp(vc)/4
S = diag([1/sqrt(sqrt(pi)), 1/sqrt(sqrt(pi)/2), 1]); print('C_T <=', sqrt(max(eig(S*M*S)[0])))
