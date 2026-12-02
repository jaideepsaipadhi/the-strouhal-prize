import numpy as np, ctypes as C
_L=C.CDLL('/home/claude/work/cstrip/libstrip.so'); P=C.POINTER(C.c_double)
_L.ls_init.argtypes=[C.c_long,C.c_long,C.c_long,C.c_double,C.c_double,C.c_double,C.c_int,P,P,P]
_L.ls_step.argtypes=[P,C.c_long,C.c_double,C.c_double,P,P,P]
def _p(a): return None if a is None else a.ctypes.data_as(P)
class LStrip:
  def __init__(s,S,cons=False,bsmask=None,ownmask=None):
    s.S=S; N=S.X.size; K=len(S.wb)-1; B=np.zeros((K+1,10,N))
    for k in range(K+1):
      wx,wy=S.grad(S.wb[k].real); wxi,wyi=S.grad(S.wb[k].imag) if k else (0*wx,0*wy)
      for c,a in enumerate([S.Uk[k],S.Vk[k],wx+1j*wxi,wy+1j*wyi,S.wb[k]]):
        a=np.asarray(a,complex).ravel(); B[k,2*c]=a.real; B[k,2*c+1]=a.imag
    s.B=np.ascontiguousarray(B); s.bm=None if bsmask is None else np.ascontiguousarray(bsmask,float).ravel(); s.om=None if ownmask is None else np.ascontiguousarray(ownmask,float).ravel()
    _L.ls_init(S.nx,S.ny,K,S.h,S.Om,0.04,int(cons),_p(s.B),_p(s.bm),_p(s.om)); s.N=N
  def step(s,Z,t,dt,UE=None,VE=None):   # Z: (NV,nx,ny) float, modified in place; returns lost (NV,)
    NV=Z.shape[0]; lost=np.zeros(NV)
    UE=None if UE is None else np.ascontiguousarray(UE,float); VE=None if VE is None else np.ascontiguousarray(VE,float)
    _L.ls_step(_p(Z),NV,t,dt,_p(UE),_p(VE),_p(lost)); return lost
