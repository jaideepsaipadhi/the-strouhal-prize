import numpy as np, sys, time
from lin import *
Om=0.44; nu=2/65.
S24=spec_core.Spec(24,25,3); xs=np.load('/tmp/sm/orbit65v5_seed_N24_K3.npy')
def reduce(S, A):
    n=S.Nx*S.Np; Np=S.Np
    i_all=np.arange(n).reshape(S.Nx,Np)
    I=i_all[1:-1].ravel(); W=i_all[0]
    # psi = P om_int  (G rows with psi cols, all psi-bdry rows Dirichlet)
    Gpp=A[:n,:n]; Gpo=A[:n,n:]
    P=-np.linalg.solve(Gpp,Gpo[:,I])
    C=A[n+W][:, :n]@P                           # psi_xi(0) = C om_int
    Fp=A[n:,:n]; Fo=A[n:,n:]
    Aii=(Fp[I]@P + Fo[np.ix_(I,I)]); Aiw=Fo[np.ix_(I,W)]
    return Aii, Aiw, C
def modes(S, base, k=0):
    Sb=spec_core.Spec(S.N,S.N+1,3); xb=spec_core.prolong(S24,xs,Sb); p,o,*_=Sb.unpack(xb)
    PW=(p.mean(0).ravel(), o.mean(0).ravel()) if base=='real' else ((0*p[0].ravel(),0*o[0].ravel()) if base=='zero' else None)
    A=linop(S,0,Om,nu,PW=PW)
    Aii,Aiw,C=reduce(S,A)
    CA=C@Aiw
    M=Aii - Aiw@np.linalg.solve(CA, C@Aii)
    lam,V=np.linalg.eig(M)
    keep=np.abs(lam)>1e-8*np.abs(lam).max()
    lam=lam[keep]; V=V[:,keep]
    full=np.zeros((S.Nx,S.Np,len(lam)),complex); full[1:-1]=V.reshape(S.Nx-2,S.Np,-1)
    sv=np.linalg.svd(CA,compute_uv=False)
    return lam,np.abs(full),sv
if __name__=="__main__":
  base=sys.argv[1]; warp=sys.argv[2]=='1'; Ns=[int(a) for a in sys.argv[3:]]
  for N in Ns:
    t0=time.time(); S=mkS(N,warp=warp)
    lam,om,sv=modes(S,base)
    mx=om.max((0,1)); loc=om[1:5].max((0,1))/mx
    print("N=%d base=%s warp=%d (%.0fs) n=%d max Re=%.4f  cond(C Aiw)=%.1e"%(N,base,warp,time.time()-t0,len(lam),lam.real.max(),sv[0]/sv[-1]))
    sel=np.nonzero(loc>0.8)[0]
    print("  wall-localised (peak in nodes 1-4): %d; least damped:"%len(sel))
    for j in sorted(sel,key=lambda j:-lam[j].real)[:6]:
        pk=np.unravel_index(np.argmax(om[:,:,j]),om.shape[:2]); print("     Re %+.4e  Im/Om %8.3f  peak i=%d th=%.3f"%(lam[j].real,lam[j].imag/Om,pk[0],S.theta[pk[0],pk[1]]))
    o_=np.argsort(-lam.real)[:6]
    print("  least damped overall:", " ".join("(%+.3f,%.2f,loc%.2f)"%(lam[j].real,lam[j].imag/Om,loc[j]) for j in o_),flush=True)
