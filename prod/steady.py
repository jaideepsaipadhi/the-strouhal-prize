"""Steady Navier-Stokes past the cylinder on the production discretisation, by Newton with continuation in Re.
At K = 0 there is no harmonic coupling, so the Jacobian IS the D0 block and each Newton step is one direct solve.
Initial guess: potential flow psi = (r - 1/r) sin(theta), om = 0 (no-slip is NOT satisfied; Newton fixes it).
Usage: python3 steady.py Rn E J M
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys, time
sys.path.insert(0,'/root/cyl/prod')
from grid import Grid; from block import poisson_block; from residual import resid, jvp, WA
from d0full import assemble_D0; from equil import ruiz; from glue import outer_psi_coeffs
Rn=float(sys.argv[1]); E=int(sys.argv[2]); J=int(sys.argv[3]); M=int(sys.argv[4])
g=Grid(Rn=Rn,E=E,J=J,Nphi=4*M+2,a=WA); nm=2*M+1; NR=g.NR; n=NR*nm
N=g.Nphi; phi=2*np.pi*np.arange(N)/N; th=phi-g.a*np.sin(phi)
coef=lambda f:(lambda C: np.array([C[m%N] for m in range(-M,M+1)]))(np.fft.fft(f)/N)
OD=outer_psi_coeffs(g,M)
PSI=[np.outer(g.r-1.0/g.r, coef(np.sin(th))).astype(complex)]
OM=[np.zeros((NR,nm),dtype=complex)]
def flat(R): return np.concatenate([np.concatenate([a.ravel(),b.ravel()]) for a,b in R])
for Re in (2.,5.,10.,20.,40.,60.):
    nu=2.0/Re
    for it in range(12):
        F=flat(resid(g,M,PSI,OM,0.0,0,nu,None,OD)); nF=np.abs(F).max()
        if nF<1e-11: break
        D=assemble_D0(g,M,PSI[0],OM[0],0,0.0,nu,W=min(12,M))
        Ae,r_,c_=ruiz(D); lu=spla.splu(Ae.tocsc())
        dx=-(c_*lu.solve(r_*F))
        best=None
        for al in (1.0,0.5,0.25,0.125):
            P2=[PSI[0]+al*dx[:n].reshape(NR,nm)]; O2=[OM[0]+al*dx[n:].reshape(NR,nm)]
            nn=np.abs(flat(resid(g,M,P2,O2,0.0,0,nu,None,OD))).max()
            if best is None or nn<best[1]: best=(al,nn,P2,O2)
            if nn<nF: break
        al,nn,P2,O2=best; PSI,OM=P2,O2
    print(f'Re={Re:5.0f}  |F|_inf = {nn:.3e}  iters {it+1}  |om|_max = {np.abs(OM[0]).max():.4f}', flush=True)
np.save(f'/root/cyl/prod/steady_{int(Rn)}_{E}_{J}_{M}.npy', np.array([PSI[0],OM[0]]))
print('saved')
