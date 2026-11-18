# check: Re<(L T + Z)h,h>_w == -int h'^2 + int (3/4 - eta^2/4) h^2 + int (3/8 - 3 eta^2/16) f^2   (f = d^{-1}h), for random flux-free odd h
import numpy as np
exec(open('numrange.py').read().split('idx = list')[0])
eta = x*s2; deta = (x[1]-x[0])*s2
def Lop(u):
    up = np.gradient(u, deta); upp = np.gradient(up, deta); return upp + (eta/2)*up + u
rng = np.random.default_rng(3); worst = 0
for t in range(50):
    ks = list(range(3, 30, 2)); co = rng.standard_normal(len(ks))/np.arange(1, len(ks)+1)
    h = sum(c*phi[k] for c, k in zip(co, ks)); f = dinv(h)
    lhs = s2*ip(Lop(Tt(h)) + Tt(h)/2 - Gt(h), h)
    hp = np.gradient(h, deta)
    rhs = -np.trapezoid(hp**2, eta) + np.trapezoid((0.75 - eta**2/4)*h**2, eta) + np.trapezoid((3/8 - 3*eta**2/16)*f**2, eta)
    worst = max(worst, abs(lhs-rhs)/abs(lhs))
print("max rel diff identity:", worst)
