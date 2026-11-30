import numpy as np, sys, os
os.environ['PH']='1'; os.environ['WB']='1'
exec(open('tneum.py').read().split("rng=np.random")[0])
Mx=spl.LinearOperator((N,N),matvec=lambda v:v+T(v),dtype=complex); Mh=spl.LinearOperator((N,N),matvec=lambda v:v+Th(v),dtype=complex)
i2=np.where(Xg.ravel()<=x[0]+1e-9)[0]; h=x[1]-x[0]; w0=Wt[i2]   # data measured in W-L2 on the cut line (per unit length * column width)
def Op(a):
  f=np.zeros(N,complex); f[i2]=(a/w0)/h; u,_=spl.gmres(Mx,Wt*FA.solve(f),rtol=1e-9,restart=200,maxiter=50); return u   # weighted omega
def Oph(z):
  u,_=spl.gmres(Mh,z,rtol=1e-9,restart=200,maxiter=50); g=FAh.solve(Wt*u); return (g[i2]/w0)/h
rng=np.random.default_rng(9); v=rng.standard_normal(len(i2))+0j; v/=np.linalg.norm(v)
for it in range(10): u=Oph(Op(v)); s=np.linalg.norm(u); v=u/s
print('k=%d cut %g: ||inflow column (W-L2, one cell wide) -> omega_F (W-L2)|| ~ %.2f'%(k,R0,np.sqrt(s)))
