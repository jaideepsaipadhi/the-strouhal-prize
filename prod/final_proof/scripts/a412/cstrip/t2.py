import sys; sys.path.insert(0,'/home/claude/work'); sys.path.insert(0,'/home/claude/work/cstrip')
import numpy as np; from stripbase import make; from lstrip import LStrip
S=make(x0=36.,x1=100.,Y=12.,h=0.25); rng=np.random.default_rng(1)
Rs=np.hypot(S.X,S.Yg); bm=(Rs>46).astype(float); om=(Rs>46).astype(float)
NV=3; Z=np.exp(-((S.X-50)**2+S.Yg**2)/9)[None]*rng.standard_normal((NV,1,1))+0.1*rng.standard_normal((NV,)+S.X.shape)*np.exp(-((S.X-60)**2)/50)
UE=0.01*rng.standard_normal((NV,)+S.X.shape); VE=0.01*rng.standard_normal((NV,)+S.X.shape)
for cons in (False,True):
  S.cons=cons; S.bsmask=bm; S.ownmask=om
  L=LStrip(S,cons=cons,bsmask=bm,ownmask=om); Zc=np.ascontiguousarray(Z.copy()); t=0.3
  Zp=[z.copy() for z in Z]; lp=np.zeros(NV)
  for s_ in range(4):
    lc=L.step(Zc,t,0.05,UE,VE)
    for v in range(NV): Zp[v]=S.step(Zp[v],t,0.05,uext=(UE[v],VE[v])); lp[v]=getattr(S,'steplost',0)
    t+=0.05
  print('cons',cons,'rel diff',max(np.linalg.norm(Zc[v]-Zp[v])/np.linalg.norm(Zp[v]) for v in range(NV)),'lost',lc,lp)
