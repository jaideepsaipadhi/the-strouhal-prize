"""Jacobian-vs-finite-difference consistency -- the test that caught the prototype's problems."""
import numpy as np, sys
sys.path.insert(0,'/root/cyl/prod'); from grid import Grid; from residual import resid, jvp, WA
g=Grid(Rn=50.,E=6,J=16,Nphi=4*12+2,a=WA); M=12; nm=2*M+1; K=1; nu=2/60.; Om=0.45
rng=np.random.default_rng(3)
mk=lambda s: [ (rng.standard_normal((g.NR,nm))+1j*rng.standard_normal((g.NR,nm)))*s for _ in range(K+1)]
P,O = mk(0.05), mk(0.05)
dP,dO = mk(1.0), mk(1.0); dOm = 0.7
def flat(R): return np.concatenate([np.concatenate([a.ravel(),b.ravel()]) for a,b in R])
J = flat(jvp(g,M,P,O,Om,dP,dO,dOm,K,nu))
print(' eps        ||FD - J|| / ||J||')
for eps in (1e-3,1e-4,1e-5,1e-6):
    Pp=[P[k]+eps*dP[k] for k in range(K+1)]; Op=[O[k]+eps*dO[k] for k in range(K+1)]
    Pm=[P[k]-eps*dP[k] for k in range(K+1)]; Om_=[O[k]-eps*dO[k] for k in range(K+1)]
    FD=(flat(resid(g,M,Pp,Op,Om+eps*dOm,K,nu,None))-flat(resid(g,M,Pm,Om_,Om-eps*dOm,K,nu,None)))/(2*eps)
    print(f' {eps:.0e}     {np.abs(FD-J).max()/np.abs(J).max():.3e}')
