"""Polish a saved steady solution to full convergence at its target Re.
Fixes the premature-stagnation bug: the break now requires BOTH slow improvement AND being near the floor.
Usage: python3 polish.py steadyP_50_11_24_59.npz [Re]
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grid import Grid; from residual import resid; from d0full2 import assemble_D0, WA
from equil import ruiz; from glue import outer_psi_coeffs; from symmetry import embed, project, sym_project
f = np.load(sys.argv[1])
Rn=float(f['Rn']); E=int(f['E']); J=int(f['J']); M=int(f['M'])
Re = float(sys.argv[2]) if len(sys.argv)>2 else float(f['Re']); nu=2.0/Re
g = Grid(Rn=Rn,E=E,J=J,Nphi=4*M+2,a=WA); nm=2*M+1; NR=g.NR; n=NR*nm
OD = outer_psi_coeffs(g,M)
PSI=[sym_project(f['psi'],0)]; OM=[sym_project(f['om'],0)]
S_,_ = embed(0,M,NR); P_,_ = project(0,M,NR)
S2 = sp.block_diag([S_,S_]).tocsr(); P2 = sp.block_diag([P_,P_]).tocsr()
flat = lambda R: np.concatenate([np.concatenate([a.ravel(),b.ravel()]) for a,b in R])
print(f'polishing {sys.argv[1]} at Re={Re}  (loaded |om|max={np.abs(OM[0]).max():.4f})', flush=True)
prev=1e30; nn=None
for it in range(30):
    t0=time.time(); F=flat(resid(g,M,PSI,OM,0.0,0,nu,None,OD)); nF=np.abs(F).max()
    print(f'  it={it:2d} |F|={nF:.4e}  ({time.time()-t0:.0f}s)', flush=True)
    if nF < 1e-13: break
    # CORRECTED stagnation test: slow improvement AND already near the double-precision floor
    if it > 2 and nF > 0.5*prev and nF < 1e-8:
        print('  at the floor, stopping', flush=True); break
    prev = nF
    D = assemble_D0(g,M,PSI[0],OM[0],0,0.0,nu,W=min(16,M))
    Dr = (P2 @ D @ S2).tocsc(); Ae,r_,c_ = ruiz(Dr); lu = spla.splu(Ae.tocsc())
    dx = S2 @ (-(c_*lu.solve(r_*(P2 @ F))))
    best=None
    for al in (1.0,0.5,0.25,0.125,0.0625):
        P2n=[PSI[0]+al*dx[:n].reshape(NR,nm)]; O2n=[OM[0]+al*dx[n:].reshape(NR,nm)]
        v=np.abs(flat(resid(g,M,P2n,O2n,0.0,0,nu,None,OD))).max()
        if best is None or v<best[1]: best=(al,v,P2n,O2n)
        if v<nF: break
    al,nn,PSI,OM = best
np.savez(sys.argv[1].replace('.npz','_polished.npz'), psi=PSI[0], om=OM[0], Rn=Rn,E=E,J=J,M=M,Re=Re)
print(f'DONE |F|={nn:.4e} |om|max={np.abs(OM[0]).max():.4f} -> {sys.argv[1].replace(".npz","_polished.npz")}')
