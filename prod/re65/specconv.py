"""WHICH EIGENVALUES ARE GRID-CONVERGED? A physical mode converges as (Nr,Nt) refine at FIXED R_n;
a mode manufactured by an under-resolved boundary layer or by the DtN/gate rows MOVES.
No selection rule anywhere -- print the leading spectrum and let convergence decide."""
import numpy as np, scipy.sparse.linalg as spla, steadyom, hopfom
def spec(Nr,Nt,Rn,Re,k=16,sh=0.0+0.40j):
    a,psi,om,D,_=steadyom.solve(Nr,Nt,Rn,Re,verbose=False)
    r,T=a.r,a.T
    U1=(steadyom.dth(psi,a.dth)/r[:,None])*np.cos(T)-(-steadyom.dr_(psi,a.dr))*np.sin(T)
    U2=(steadyom.dth(psi,a.dth)/r[:,None])*np.sin(T)+(-steadyom.dr_(psi,a.dr))*np.cos(T)
    a.lam_e=0.0; a.symbol()
    J=a.assemble(U1,U2,steadyom.dr_(om,a.dr),steadyom.dth(om,a.dth)).tocsc()
    v,_=spla.eigs(J,k=k,M=hopfom.Bmat(a),sigma=sh,which='LM')
    v=v[v.imag>0]                      # real operator -> conjugate pairs; keep the upper half
    return v[np.argsort(-v.real)], D
Re=46.0; Rn=8.0
for Nr,Nt in ((91,48),(121,64),(181,96),(241,128)):
    v,D=spec(Nr,Nt,Rn,Re)
    print("  Nr=%4d Nt=%4d  lam*dr=%.3f  C_D=%.4f"%(Nr,Nt,(Re/4)*(Rn-1)/(Nr-1),D),flush=True)
    for z in v[:5]:
        print("      sigma=%+10.6f   Omega=%+9.6f   St=%.4f"%(z.real,z.imag,abs(z.imag)/np.pi),flush=True)
