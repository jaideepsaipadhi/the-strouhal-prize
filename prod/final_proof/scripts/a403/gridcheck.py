# independent grid check (no Galerkin truncation of T): Re<(L T + Z)h,h>_w vs <-L h,h>_w for random flux-free odd h
import numpy as np
exec(open('numrange.py').read().split('idx = list')[0])   # reuse grid, phi, ops (NN from argv default)
deta = (x[1]-x[0])*s2; eta = x*s2
def Lop(u):
    up = np.gradient(u, deta); upp = np.gradient(up, deta); return upp + (eta/2)*up + u
rng = np.random.default_rng(1); worst = -1e9
for t in range(300):
    nmax = rng.choice([7, 15, 25, 35])
    co = rng.standard_normal(len(range(3, nmax+1, 2)))*np.exp(-0.05*np.arange(len(range(3, nmax+1, 2)))*rng.random())
    hfun = sum(cc*phi[k] for cc, k in zip(co, range(3, nmax+1, 2)))
    Mh = Lop(Tt(hfun)) + Tt(hfun)/2 - Gt(hfun)
    num = ip(Mh, hfun); den = -ip(Lop(hfun), hfun)
    worst = max(worst, num/den)
print("max over 300 random flux-free h of Re<Mh,h>/<Lam h,h> =", worst)
