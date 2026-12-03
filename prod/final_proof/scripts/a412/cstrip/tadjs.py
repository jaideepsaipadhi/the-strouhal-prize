import numpy as np, sys, ctypes as C
sys.path.insert(0,'/home/claude/work'); sys.path.insert(0,'/home/claude/work/cstrip')
from stripbase import make; import lstrip; from lstrip import LStrip, _L, _p
S=make(x0=36.,x1=100.,Y=12.,h=0.25); Rs=np.hypot(S.X,S.Yg); RO=48.; RC=RO-2.
oc=Rs>RC; INm=np.zeros_like(Rs,bool); INm[1:-1,1:-1]=True; OWN=INm&oc
LS=LStrip(S,cons=True,bsmask=oc.astype(float),ownmask=OWN.astype(float)); N=S.X.size
_L.ls_stepT.argtypes=[lstrip.P,C.c_long,C.c_double,C.c_double,lstrip.P,lstrip.P,lstrip.P]
rng=np.random.default_rng(0); NV=2; t,dt=3.3,0.1
z=rng.standard_normal((NV,)+S.X.shape); ue=rng.standard_normal((NV,N)); ve=rng.standard_normal((NV,N))
zb=rng.standard_normal((NV,N)); lb=rng.standard_normal(NV)
Z=z.copy(); lost=LS.step(Z,t,dt,ue,ve)
a=(Z.reshape(NV,N)*zb).sum()+(lost*lb).sum()
ZB=np.ascontiguousarray(zb.copy()); UB=np.zeros((NV,N)); VB=np.zeros((NV,N))
_L.ls_stepT(_p(ZB),NV,t,dt,_p(UB),_p(VB),_p(np.ascontiguousarray(lb)))
b=(z.reshape(NV,N)*ZB).sum()+(ue*UB).sum()+(ve*VB).sum()
print(a,b,abs(a-b)/abs(a))
# separate pieces
for nm,(x,y) in {'z':(z,ZB),'ue':(ue,UB),'ve':(ve,VB)}.items(): pass
