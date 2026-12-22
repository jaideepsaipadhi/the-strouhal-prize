import os,sys; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np,time,resource,scipy.sparse.linalg as spl
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x']
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None)
c,Om=gc.unpack_x(x,S);K=(c.shape[0]-1)//2;c0=np.zeros_like(c);c0[K]=c[K];yv=R.red(gc.pack_x(c0,Om,S))
R.build_pc(yv)
for ks in [[int(t)] for t in os.environ['KTEST'].split(',')]:
  def restrict(v):
      a,w=gc.unpack_x(R.full(v),S);m=np.zeros(a.shape[0],bool)
      for k in ks: m[K+k]=m[K-k]=True
      a[~m]=0;return R.red(gc.pack_x(a,0.0,S))
  b=restrict(np.random.default_rng(0).standard_normal(R.N));b/=np.linalg.norm(b);it=[0]
  A=spl.LinearOperator((R.N,R.N),matvec=lambda u:R.Jv(yv,R.pc_apply(u)),dtype=float)
  t=time.time();u,info=spl.gmres(A,b,rtol=1e-8,restart=30,maxiter=1,callback=lambda r:it.__setitem__(0,it[0]+1),callback_type='pr_norm')
  print(os.environ.get('TAG'),'J0 k=%s its'%ks,it[0],'true rel %.2e'%np.linalg.norm(A@u-b),'%.0fs'%(time.time()-t),flush=True)
  