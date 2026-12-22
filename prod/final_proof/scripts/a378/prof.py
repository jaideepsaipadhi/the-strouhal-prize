import os,sys,time; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np,gal_jac as gj
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x']
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None)
c,Om=gc.unpack_x(x,S);K=(c.shape[0]-1)//2;c0=np.zeros_like(c);c0[K]=c[K];yv=R.red(gc.pack_x(c0,Om,S));R.build_pc(yv)
v=np.random.default_rng(0).standard_normal(R.N)
a,_=gc.unpack_x(R.full(v),S);m=np.zeros(a.shape[0],bool);m[K+5]=m[K-5]=True;a[~m]=0;v=R.red(gc.pack_x(a,0.0,S))
T=lambda f,n=3:(f(),[(time.time(),f(),time.time()) for _ in range(n)])
for name,f in [('pc',lambda:R.pc_apply(v)),('Jv',lambda:R.Jv(yv,v))]:
    f();t=time.time();[f() for _ in range(2)];print(name,'%.2fs'%((time.time()-t)/2),flush=True)
