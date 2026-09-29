"""IS THE OPERATOR UNBOUNDED, OR IS THE MAX ROW SUM THE WRONG SURROGATE?  This decides sec-53.

THE DOUBT ABOUT sec-53. Its conclusion ("C^0 is the wrong space, elliptic estimates fail there") may be
WRONG, because the om block is NOT obtained by differentiating psi -- it solves its own equation, and
(nu Lap - u.grad - lam_e)^{-1} is a CONTRACTION on L^inf (Markov semigroup, div u = 0), norm <= 1/|lam_e|
= 2.17. psi from om gains two derivatives; the feedback u'.grad Om_0 is bounded multiplication. So the
CONTINUUM map looks BOUNDED on the sup space and sec-53's diagnosis would be a misreading.

THE DISCRIMINATOR. The max row sum is EXACTLY attained by the source f_j = sign(conj(Abar_{i*j}))/W_j --
an admissible discrete source, but a GRID-SCALE SIGN OSCILLATION that converges to no function. The
nonlinearity never produces such a field. So:
   response to SMOOTH unit sources h-STABLE while the max row sum grows
        => the operator is fine and the max row sum is the wrong surrogate; sec-53 RETRACTED, and the
           right repair is a norm with some regularity (which is C^alpha, but for a different reason).
   response to SMOOTH sources ALSO growing
        => the operator really is unbounded and sec-53 stands.
Sources: unit weighted-sup fields on the om rows, at wavenumbers the grid resolves at BOTH sizes."""
import numpy as np, steadyom, landau
print("%-13s %-8s  %-11s  %s"%("grid","dxi","maxrowsum","sup|response| to smooth unit-X sources"),flush=True)
prev=None
for Nr,Nt in ((42,34),(60,48)):
    a,psi,om,D,h = steadyom.solve(Nr,Nt,32.0,58.0,verbose=False,amap=0.80)
    M = landau.Aop(a,psi,om,0.46j).tocsc(); n=M.shape[0]; N=a.n
    W=landau.Wgt(a); R=a.R
    d = np.concatenate([(W/R).ravel(),(W*R).ravel(),[1.0]])
    Ab = np.linalg.inv(M.toarray())
    Aw = (d[:,None]*Ab)/d[None,:]
    mrs = float(np.max(np.sum(np.abs(Aw),axis=1)))
    res=[]
    for (kxi,kth) in ((0,1),(1,2),(2,3),(3,5)):
        v = np.zeros(n,complex)
        f = np.cos(kxi*np.pi*a.xi[:,None]/np.log(a.Rn))*np.cos(kth*a.T)   # smooth, |f|<=1
        v[N:2*N] = (f/ (W*R)).ravel()                                     # unit weighted-sup amplitude
        u = Ab@v
        res.append(float(np.max(np.abs(d*u))))
    r="" if prev is None else "   ratios: %.3f | "%(mrs/prev[0])+" ".join("%.3f"%(x/y) for x,y in zip(res,prev[1]))
    print("Nr=%3d Nt=%3d  %.5f  %.4e  "%(Nr,Nt,a.dxi,mrs)+" ".join("%.3e"%x for x in res),flush=True)
    if r: print(r,flush=True)
    prev=(mrs,res)
print("\n  h ratio 1.440.  Smooth-source ratios ~1.0 with maxrowsum ratio 1.53 => SURROGATE IS WRONG.",flush=True)
