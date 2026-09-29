# 132: single discrete box, k=64, centre (100,0), ref B real mean flow; rows of S B0 and S B1 (weighted sup). float, IND.
import sys,time,numpy as np
sys.path.insert(0,'.')
import ek1_ops as eo, wknp_ops as wo
k=64; nu,Om=eo.nu,eo.Om; a=1/(2*nu); q=np.sqrt(a*a+1j*k*Om/nu); Q=abs(q); ell=1/(q.real-a)
h=1/(3*Q); Lx=max(40/Q,10*ell); up=6/Q; Yb=15/Q; t=time.time()
g=wo.Grid(100-up,up+Lx,h,Yb,int(round(2*Yb/h)),2*Yb/int(round(2*Yb/h))); print('grid',g.nx,g.ny,time.time()-t,flush=True)
Ko=eo.KopS(g,k,'B'); print('LU',Ko.N,time.time()-t,flush=True)
W,x,y=eo.Wdof(g); tm=(x>=100)&(x<=100+max(2*ell,5/Q))&(np.abs(y)<=Yb/3); tgt=np.nonzero(tm)[0]; print('nt',len(tgt),flush=True)
Bs={'B0':Ko.B,'B1':eo.build_Bj(g,1)}; print('B',time.time()-t,flush=True)
r=eo.sup_rows(Ko,Bs,tgt,W); print('rows',time.time()-t,{n:(v[0].max(),v[1].max()) for n,v in r.items()},flush=True)
