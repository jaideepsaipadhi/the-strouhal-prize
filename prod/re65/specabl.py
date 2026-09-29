"""WHICH BOUNDARY ROW MANUFACTURES THE UNSTABLE MODE? Grid-converged but R_n-dependent means a
boundary row, not the discretisation. Ablate one row at a time and watch the leading eigenvalue."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, steadyom, hopfom, omann
def lead(Nr,Nt,Rn,Re,mode,k=16,sh=0.0+0.40j):
    a,psi,om,D,_=steadyom.solve(Nr,Nt,Rn,Re,verbose=False)
    r,T=a.r,a.T
    U1=(steadyom.dth(psi,a.dth)/r[:,None])*np.cos(T)-(-steadyom.dr_(psi,a.dr))*np.sin(T)
    U2=(steadyom.dth(psi,a.dth)/r[:,None])*np.sin(T)+(-steadyom.dr_(psi,a.dr))*np.cos(T)
    a.lam_e=0.0; a.symbol()
    if mode=='nogate': a.chi=np.ones(Nt)
    J=a.assemble(U1,U2,steadyom.dr_(om,a.dr),steadyom.dth(om,a.dth)).tolil()
    n=a.n
    if mode=='om_dirichlet':
        for j in range(Nt):
            i=a.O(Nr-1,j); J.rows[i]=[i]; J.data[i]=[1.0]
    if mode=='psi_dirichlet':
        for j in range(Nt):
            i=a.P(Nr-1,j); J.rows[i]=[i]; J.data[i]=[1.0]
    v,_=spla.eigs(J.tocsc(),k=k,M=hopfom.Bmat(a),sigma=sh,which='LM')
    v=v[v.imag>0]; v=v[np.argsort(-v.real)]
    return v[:3]
Re=46.0
for Rn in (8.0,16.0):
    Nr=121 if Rn==8.0 else 241
    print("  R_n=%.0f, Re=%g"%(Rn,Re),flush=True)
    for mode in ('production','nogate','om_dirichlet','psi_dirichlet'):
        try:
            v=lead(Nr,64 if Rn==8.0 else 96,Rn,Re,mode)
            print("    %-14s  "%mode + "   ".join("%+.5f%+.5fi(St%.4f)"%(z.real,z.imag,abs(z.imag)/np.pi) for z in v),flush=True)
        except Exception as e:
            print("    %-14s  FAILED %s"%(mode,repr(e)[:60]),flush=True)
