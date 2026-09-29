# 113 driver: python wknp_run.py R1 k ref [res=1] [Lfac=1] [full=1]  -> json line + log (float, IND)
import sys, time, json, numpy as np
sys.path.insert(0, __file__.rsplit('/',1)[0])
from wknp_ops import *
R1=float(sys.argv[1]); k=int(sys.argv[2]); ref=sys.argv[3]
res=float(sys.argv[4]) if len(sys.argv)>4 else 1.0
Lfac=float(sys.argv[5]) if len(sys.argv)>5 else 1.0
full=int(sys.argv[6]) if len(sys.argv)>6 else 1
th=1j*(np.sqrt(1+4j*nu*k*Om)-1)/(2*nu); ell=1/th.imag; lam=2*np.pi/(k*Om)
L=Lfac*min(300., max(3*ell, 25*lam, 20.))
hx=max(L/(320*Lfac), min(lam/14, 1.0))/res
if len(sys.argv)>7: L=float(sys.argv[7]); hx=min(lam/14,1.0)/res   # explicit window (large-k resolution fix)
Y=max(15., 4*np.sqrt(4*nu*(R1+L))); hy0=min(0.25, max(0.1, 0.1*np.sqrt(8/k)))/res
ny=int(44*res)
t0=time.time(); g=Grid(R1,L,hx,Y,ny,hy0)
Ko=Kop(g,k,ref); out=dict(R1=R1,k=k,ref=ref,res=res,L=L,hx=g.hx,nx=g.nx,ny=ny,Y=Y,hy0=hy0,hymax=float(g.hy.max()),n=Ko.n)
out['rho']=Ko.rho(); out['K1']=Ko.norm(1)
if full>=1:
    out['K2']=Ko.norm(2,tol=1e-3)**0.5
if full>=2:
    out['K3']=Ko.norm(3,tol=1e-3)**(1/3)
if full>=3:
    best=(out['K1'],1.0,0.0)
    for beta in (-0.5,0.0,0.5):
        for t in (0.3,3.0):
            a,b=np.ones(g.n1),t*(g.X2.ravel()/R1)**beta; Ko.set_w(a,b); v=Ko.norm(1,tol=1e-3)
            if v<best[0]: best=(v,t,beta)
    # refine theta at best beta
    t=best[1]; beta=best[2]
    for f in (0.5,2.0):
        Ko.set_w(np.ones(g.n1),t*f*(g.X2.ravel()/R1)**beta); v=Ko.norm(1,tol=1e-3)
        if v<best[0]: best=(v,t*f,beta)
    out['DKD']=best[0]; out['theta']=best[1]; out['beta']=best[2]
out['sec']=round(time.time()-t0,1)
print(json.dumps(out)); sys.stdout.flush()
