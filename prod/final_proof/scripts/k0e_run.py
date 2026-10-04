# 124: k=0 exterior about the steady wake, SIGNED operator norms (float, IND).
# python k0e_run.py R1 L ref [res=1] [F=1.39] [sup=0]
# Reuses 113's MAC/Leray machinery (wknp_ops) at k=0. Norms reported:
#  K1   = ||K||_{L^2_div}   == ||curl K||_{Hdot^{-1}}  (vorticity in divergence form, keeps sign cancellation)
#  K1w  = best ||D K D^{-1}|| over x-power weights  (weighted L^2 / weighted Hdot^{-1})
#  K2,K3= ||K^m||^{1/m};  rho = power estimate
#  sup  = sampled rows of || W (S B) W^{-1} ||_{l^inf->l^inf}  (signed kernel, 12's W weight; lower bound on this matrix norm)
import sys, time, json, numpy as np
sys.path.insert(0, __file__.rsplit('/',1)[0])
import wknp_ops as W
R1=float(sys.argv[1]); L=float(sys.argv[2]); ref=sys.argv[3]
res=float(sys.argv[4]) if len(sys.argv)>4 else 1.0
F=float(sys.argv[5]) if len(sys.argv)>5 else 1.39
dosup=int(sys.argv[6]) if len(sys.argv)>6 else 0
W.F=F; W.A=F/np.sqrt(4*np.pi*W.nu)
hx=(float(sys.argv[8]) if len(sys.argv)>8 else min(1.0, L/300))/res
wscan=int(sys.argv[7]) if len(sys.argv)>7 else 1
Y=max(15., 4*np.sqrt(4*W.nu*(R1+L))); hy0=0.1/res*max(1,np.sqrt(R1/100)); ny=int(44*res)
t0=time.time(); g=W.Grid(R1,L,hx,Y,ny,hy0)
Ko=W.Kop(g,0,ref)
out=dict(R1=R1,L=L,ref=ref,res=res,F=F,nx=g.nx,ny=ny,Y=Y,n=Ko.n)
out['rho']=Ko.rho(); out['K1']=Ko.norm(1)
out['K2']=Ko.norm(2,tol=1e-3)**0.5
out['K3']=Ko.norm(3,tol=1e-3)**(1/3)
best=(out['K1'],1.,0.,0.)
for a in ((-0.5,0.,0.5) if wscan else ()):
  for b in (-0.5,0.,0.5):
    for t in (0.3,1.,3.):
      Ko.set_w((g.X1.ravel()/R1)**a, t*(g.X2.ravel()/R1)**b); v=Ko.norm(1,tol=1e-3)
      if v<best[0]: best=(v,t,a,b)
out['K1w'],out['theta'],out['alpha'],out['beta']=best
Ko.set_w(np.ones(g.n1),np.ones(g.n2))
if dosup:
  # rows of S B: row i = (B^T S^T e_i)^T ; S^T via SH (real problem -> conj irrelevant)
  Wt=np.r_[np.sqrt((1+np.hypot(g.X1,g.Y1))*(1+np.hypot(g.X1,g.Y1)-g.X1)).ravel(),
           np.sqrt((1+np.hypot(g.X2,g.Y2))*(1+np.hypot(g.X2,g.Y2)-g.X2)).ravel()]
  rows=[]; j0=g.ny//2
  for fx in (0.02,0.1,0.3,0.6,0.9):
    i=int(fx*(g.nx-1)); 
    for dj in (0,3,8):
      rows.append(i*g.ny+min(j0+dj,g.ny-1))          # u1 rows
      rows.append(g.n1+i*(g.ny-1)+min(j0+dj,g.ny-2))   # u2 rows
  best=0; arg=None
  for rI in rows:
    e=np.zeros(Ko.n); e[rI]=1.0
    row=Ko.B.T@Ko.SH(e)    # d(SBu)_i/du
    v=float(Wt[rI]*np.sum(np.abs(row)/Wt)); 
    if v>best: best,arg=v,int(rI)
  out['supW']=best; out['sup_row']=arg
out['sec']=round(time.time()-t0,1)
print(json.dumps(out)); sys.stdout.flush()
