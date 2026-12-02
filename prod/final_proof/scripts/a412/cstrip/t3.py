import sys,time; sys.path.insert(0,'/home/claude/work'); sys.path.insert(0,'/home/claude/work/cstrip')
import numpy as np; from stripbase import make; from lstrip import LStrip
S=make(x0=36.,x1=100.,Y=12.,h=0.25); Rs=np.hypot(S.X,S.Yg); m=(Rs>46).astype(float)
L=LStrip(S,cons=True,bsmask=m,ownmask=m); print(S.X.shape)
for NV in (1,8):
  Z=np.ascontiguousarray(np.random.randn(NV,*S.X.shape)); UE=np.zeros_like(Z); t=time.time()
  for s in range(20): L.step(Z,0.1*s,0.05,UE,UE)
  print(NV,'%.2f ms per step per vector'%((time.time()-t)/20/NV*1e3))
S.cons=True; S.bsmask=m; S.ownmask=m; z=Z[0].copy(); t=time.time()
for s in range(20): z=S.step(z,0.1*s,0.05,uext=(UE[0],UE[0]))
print('python %.2f ms'%((time.time()-t)/20*1e3))
