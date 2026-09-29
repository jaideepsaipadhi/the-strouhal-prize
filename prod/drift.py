"""WHERE IS THE h-DRIFT IN ||M^{-1}||_X?  Block-resolved, because the max row sum mixes four maps:
       psi <- psi-eqn ,  psi <- om-eqn ,  om <- psi-eqn ,  om <- om-eqn.
THE CONTINUUM FACTS, which say the answer must be one specific block:
  * om <- om-eqn: (nu Lap - lam_e)^{-1} is L^inf -> L^inf BOUNDED, norm <= 1/|lam_e| = 2.17 at Om=0.46
    (contraction semigroup / maximum principle). CANNOT diverge.
  * psi <- om: Delta psi = -om gains two derivatives. CANNOT diverge.
  * om <- psi-eqn: this is the only CALDERON-ZYGMUND direction -- second derivatives of a potential from
    sup data, where Schauder FAILS at C^0 and the bound is only log(1/h). IF THE DRIFT IS HERE IT IS A
    NORM CHOICE, NOT THE OPERATOR, and the certificate must move the om component to C^alpha or measure
    the psi-equation source in an integral norm.
So this run DISCRIMINATES a real divergence from a mis-specified norm."""
import numpy as np, steadyom, landau
print("%-13s %-8s  %-11s %-11s %-11s %-11s %-11s"%("grid","dxi","psi<-psi","psi<-om","om<-psi","om<-om","GLOBAL"),flush=True)
prev=None
for Nr,Nt in ((42,34),(60,48)):
    a,psi,om,D,h = steadyom.solve(Nr,Nt,32.0,58.0,verbose=False,amap=0.80)
    M = landau.Aop(a,psi,om,0.46j).tocsc(); n=M.shape[0]
    W = landau.Wgt(a); R=a.R
    d = np.concatenate([(W/R).ravel(),(W*R).ravel(),[1.0]])
    Aw = (d[:,None]*np.linalg.inv(M.toarray()))/d[None,:]
    N=a.n; blocks=[]
    for ri,ci in ((slice(0,N),slice(0,N)),(slice(0,N),slice(N,2*N)),
                  (slice(N,2*N),slice(0,N)),(slice(N,2*N),slice(N,2*N))):
        blocks.append(float(np.max(np.sum(np.abs(Aw[ri,ci]),axis=1))))
    g=float(np.max(np.sum(np.abs(Aw),axis=1)))
    r = "" if prev is None else "   ratios: "+" ".join("%.3f"%(x/y) for x,y in zip(blocks+[g],prev))
    print("Nr=%3d Nt=%3d  %.5f  %.4e %.4e %.4e %.4e %.4e"%(Nr,Nt,a.dxi,*blocks,g),flush=True)
    if r: print(r,flush=True)
    prev=blocks+[g]
print("\n  h ratio = 1.440 ;  a block at ~1.44 diverges like 1/h, at ~1.0 is CONVERGED, ~1.1 is the log",flush=True)
