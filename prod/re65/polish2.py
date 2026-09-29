"""Polish a steady solution with INEXACT NEWTON: exact matrix-free Jacobian (jvp) in GMRES, preconditioned by the
cheap W-truncated D0. This is the right structure -- W truncation is harmless in a PRECONDITIONER but fatal in the
Jacobian itself (it degrades Newton to linear convergence), and W = M makes D0 unfactorable (nnz/row 175 -> 3300).
Usage: python3 polish2.py steadyP_*.npz [Re] [W]
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grid import Grid; from residual import resid, jvp; from d0full2 import assemble_D0
from grid import WA
from equil import ruiz; from glue import outer_psi_coeffs; from symmetry import embed, project, sym_project
f=np.load(sys.argv[1])
Rn=float(f['Rn']);E=int(f['E']);J=int(f['J']);M=int(f['M'])
Re=float(sys.argv[2]) if len(sys.argv)>2 else float(f['Re']); nu=2.0/Re
if 'a' in d.files and abs(float(d['a'])-WA) > 1e-12:
    raise SydemExit('wake-map mismatch: file was built with a=%g, this run has WMAP=%g'
                     % (float(d['a']), WA))

W =int(sys.argv[3]) if len(sys.argv)>3 else 16
g=Grid(Rn=Rn,E=E,J=J,Nphi=4*M+2,a=WA); nm=2*M+1; NR=g.NR; n=NR*nm
OD=outer_psi_coeffs(g,M)
PSI=[sym_project(f['psi'],0)]; OM=[sym_project(f['om'],0)]
S_,nr_=embed(0,M,NR); P_,_=project(0,M,NR)
S2=sp.block_diag([S_,S_]).tocsr(); P2=sp.block_diag([P_,P_]).tocsr()
flat=lambda R: np.concatenate([np.concatenate([a.ravel(),b.ravel()]) for a,b in R])
print(f'polish2: R_n={Rn} E={E} J={J} M={M} Re={Re} W={W}  reduced dim {S2.shape[1]}', flush=True)
prev=1e30
for it in range(20):
    t0=time.time()
    F=flat(resid(g,M,PSI,OM,0.0,0,nu,None,OD)); nF=np.abs(F).max()
    print(f'  it={it:2d} |F|={nF:.4e}', end='', flush=True)
    if nF<1e-13 or (it>2 and nF>0.5*prev and nF<1e-8):
        print('  (converged/floor)'); break
    prev=nF
    D=assemble_D0(g,M,PSI[0],OM[0],0,0.0,nu,W=W)
    Dr=(P2@D@S2).tocsc(); Ae,r_,c_=ruiz(Dr); lu=spla.splu(Ae.tocsc())
    def prec(z): return c_*lu.solve(r_*np.ravel(z).astype(complex))
    def Av(z):
        zz=S2@np.ravel(z).astype(complex)
        dP=[zz[:n].reshape(NR,nm)]; dO=[zz[n:].reshape(NR,nm)]
        R=jvp(g,M,PSI,OM,0.0,dP,dO,0.0,0,nu)
        return P2@np.concatenate([R[0][0].ravel(),R[0][1].ravel()])
    N2=S2.shape[1]
    Aop=spla.LinearOperator((N2,N2),matvec=Av,dtype=complex)
    Mop=spla.LinearOperator((N2,N2),matvec=lambda z: prec(z),dtype=complex)
    cnt=[0]
    dxr,info=spla.gmres(Aop,-(P2@F),M=Mop,rtol=1e-10,restart=80,maxiter=6,
                        callback=lambda r_: cnt.__setitem__(0,cnt[0]+1))
    dx=S2@dxr
    best=None
    for al in (1.0,0.5,0.25,0.125):
        P2n=[PSI[0]+al*dx[:n].reshape(NR,nm)]; O2n=[OM[0]+al*dx[n:].reshape(NR,nm)]
        v=np.abs(flat(resid(g,M,P2n,O2n,0.0,0,nu,None,OD))).max()
        if best is None or v<best[1]: best=(al,v,P2n,O2n)
        if v<nF: break
    al,nn,PSI,OM=best
    print(f'   gmres its {cnt[0]} info {info}  alpha {al}  ({time.time()-t0:.0f}s)', flush=True)
np.savez(sys.argv[1].replace('.npz','_polished.npz'),psi=PSI[0],om=OM[0],Rn=Rn,E=E,J=J,M=M,Re=Re,a=WA)
print(f'DONE |F|={nF:.4e} |om|max={np.abs(OM[0]).max():.4f}')
