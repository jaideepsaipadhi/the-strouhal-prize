"""THE PRESCRIPTION, AND THE TEST OF IT.

WHY THE MAX ROW SUM MUST BE TAKEN ON A *POINTWISE* DISCRETISATION. For -u''=f in 1D,
(L_h^{-1})_ij = h * G(x_i,x_j) EXACTLY -- the cell measure appears by itself, but ONLY because L_h is the
POINTWISE operator. Scale equation row i by c_i and the inverse's COLUMN j is multiplied by c_j, so the
weighted max row sum stops approximating sup_x W(x) INT |G(x,y)| W(y)^{-1} dy and converges to nothing.

omann's rows are NOT pointwise, by design and for good reasons:
   interior psi row  = r^2 (Lap psi + om)      <- the log-grid equilibration of sec-42
   interior om  row  = pointwise               <- already right
   Woods wall om row ~ 3/h^2 ,  outer rows ~ 3/(2h) ,  psi wall row ~ 1
So the four blocks enter with FOUR DIFFERENT scalings, two of them h-DEPENDENT. That is enough to explain
a drift with no divergence anywhere in the continuum.

THE FIX: undo it. Abar_pointwise = Abar * D_c with c_i = r_i^2 on interior psi rows, 1 on interior om
rows, and M_ii on every boundary/drag row (a BC carries a trace, not a volume source, so its natural
normalisation is a unit diagonal). This changes NO solution -- it is a left-preconditioner of M -- and it
is the only scaling in which the max row sum has a continuum limit to converge to."""
import numpy as np, steadyom, landau
print("%-13s %-8s  %-12s %-12s"%("grid","dxi","AS-CODED","POINTWISE"),flush=True)
prev=None
for Nr,Nt in ((42,34),(60,48)):
    a,psi,om,D,h = steadyom.solve(Nr,Nt,32.0,58.0,verbose=False,amap=0.80)
    M = landau.Aop(a,psi,om,0.46j).tocsc(); n=M.shape[0]; N=a.n
    W=landau.Wgt(a); R=a.R
    d = np.concatenate([(W/R).ravel(),(W*R).ravel(),[1.0]])
    Ab = np.linalg.inv(M.toarray())
    dg = np.abs(M.diagonal())
    c = np.ones(n)
    rr = (R**2).ravel()
    for i in range(a.Nr):
        for j in range(a.Nt):
            if 0 < i < a.Nr-1:
                c[a.P(i,j)] = rr[a.P(i,j)]        # interior psi row carries r^2
            else:
                c[a.P(i,j)] = dg[a.P(i,j)]; c[a.O(i,j)] = dg[a.O(i,j)]
    c[2*N] = dg[2*N]
    c[c == 0] = 1.0
    A0 = (d[:,None]*Ab)/d[None,:]
    A1 = (d[:,None]*(Ab*c[None,:]))/d[None,:]
    v0=float(np.max(np.sum(np.abs(A0),axis=1))); v1=float(np.max(np.sum(np.abs(A1),axis=1)))
    r="" if prev is None else "   ratios:  %.3f        %.3f"%(v0/prev[0],v1/prev[1])
    print("Nr=%3d Nt=%3d  %.5f  %.4e   %.4e"%(Nr,Nt,a.dxi,v0,v1),flush=True)
    if r: print(r,flush=True)
    prev=(v0,v1)
print("\n  h ratio = 1.440.  POINTWISE column at ~1.0 => the norm CONVERGES and the drift was the scaling.",flush=True)
