"""WHERE DOES ||M^{-1}||_X's sqrt(N) DRIFT LIVE?  4470 (n=2857) -> 6852 (n=5761) is ratio 1.53 on a
factor 2.02 in n -- the sec-17 sqrt(N) signature again. Split the max row sum by ROW CLASS: the wall rows
and the outer rows are ALGEBRAIC CONSTRAINTS with h-dependent scaling (Woods ~1/h^2, one-sided d_xi ~1/h),
the interior rows are the differential operator. If the drift is confined to the constraint rows it is a
NORMALISATION artefact and removable; if it is in the interior rows it is real and the norm is not an
operator norm."""
import os, numpy as np, steadyom, landau
for Nr,Nt in ((42,34),(60,48)):
    a,psi,om,D,h = steadyom.solve(Nr,Nt,32.0,58.0,verbose=False,amap=0.80)
    M = landau.Aop(a,psi,om,0.46j).tocsc(); n=M.shape[0]
    W = landau.Wgt(a); R=a.R
    d = np.concatenate([(W/R).ravel(),(W*R).ravel(),[1.0]])
    Ab = np.linalg.inv(M.toarray()); Aw = (d[:,None]*Ab)/d[None,:]
    rs = np.sum(np.abs(Aw),axis=1)
    cls = np.zeros(n,int)                       # 0 interior, 1 wall, 2 outer, 3 drag
    for j in range(Nt):
        cls[a.P(0,j)]=1; cls[a.O(0,j)]=1; cls[a.P(Nr-1,j)]=2; cls[a.O(Nr-1,j)]=2
    cls[2*a.n]=3
    print("Nr=%d Nt=%d n=%d  dxi=%.4f" % (Nr,Nt,n,a.dxi), flush=True)
    for c,name in ((0,"interior"),(1,"wall    "),(2,"outer   "),(3,"drag    ")):
        m = cls==c
        if m.sum(): print("   %s rows: max row sum = %.4e   (count %d)"%(name,rs[m].max(),m.sum()),flush=True)
    print("   GLOBAL max = %.4e at row class %d\n"%(rs.max(),cls[int(np.argmax(rs))]),flush=True)
