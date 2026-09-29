"""IS THE 1/h DRIFT THE om-WEIGHT CHOICE?  certx used u ~ om*ell with ell = r. But a vorticity
perturbation supported on ONE CELL induces velocity ~ om * (cell width), not om * r -- so ell = r
overstates the om block by r/(r dxi) = 1/dxi, which is EXACTLY the observed ~1/h growth.
TEST: rerun the same weighted norm with ell_om = r*dxi (the local radial cell width on the log grid).
If the drift vanishes the norm was mis-specified, not the operator."""
import numpy as np, steadyom, landau
print("%-14s %-10s   ell=r        ell=r*dxi" % ("grid","dxi"), flush=True)
prev=[None,None]
for Nr,Nt in ((42,34),(60,48)):
    a,psi,om,D,h = steadyom.solve(Nr,Nt,32.0,58.0,verbose=False,amap=0.80)
    M = landau.Aop(a,psi,om,0.46j).tocsc()
    W = landau.Wgt(a); R=a.R
    Ab = np.linalg.inv(M.toarray()); out=[]
    for ell in (R, R*a.dxi):
        d = np.concatenate([(W/R).ravel(),(W*ell).ravel(),[1.0]])
        out.append(float(np.max(np.sum(np.abs((d[:,None]*Ab)/d[None,:]),axis=1))))
    r1 = "" if prev[0] is None else "  (x%.3f)"%(out[0]/prev[0])
    r2 = "" if prev[1] is None else "  (x%.3f)"%(out[1]/prev[1])
    print("Nr=%3d Nt=%3d  %.5f   %.4e%s   %.4e%s"%(Nr,Nt,a.dxi,out[0],r1,out[1],r2), flush=True)
    prev=out
print("\n  h ratio between the two rows = %.3f ; sqrt(N) ratio = 1.420"%(0.0845/0.0587), flush=True)
