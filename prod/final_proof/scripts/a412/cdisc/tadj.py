# 727: check <S x, y> = <x, S^T y> for the linear part of one disc SDC step
import numpy as np, os, sys, time, ctypes as C
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from ldisc import LDisc
f='/tmp/c48U.bin'; cv='/tmp/cv48Ud1.bin'; h=np.fromfile(f,np.int64,10); nb,NM,NST=h[0],h[2]+1,h[7]
D=LDisc(f,dict(CVEC=cv,OSEEN='48')); D._step_api(); D.tables(NST+1,NST+1)
P=C.POINTER(C.c_double); D.L.disc_stepT.argtypes=[C.c_long,P,P]
rng=np.random.default_rng(1); st=int(sys.argv[1]) if len(sys.argv)>1 else 7
def S(x): D.begin(x); D.set(x); D.step(st); return D.get()
def ST(y):
  r=np.ascontiguousarray(y.real.ravel()); i=np.ascontiguousarray(y.imag.ravel()); D.L.disc_stepT(st,r.ctypes.data_as(P),i.ctypes.data_as(P)); return (r+1j*i).reshape(nb,NM)
ip=lambda a,b: np.real(np.vdot(a,b))
z0=S(np.zeros((nb,NM),complex)); print('affine part',np.abs(z0).max())
for k in range(3):
  x=rng.standard_normal((nb,NM))+1j*rng.standard_normal((nb,NM)); y=rng.standard_normal((nb,NM))+1j*rng.standard_normal((nb,NM))
  if k==2: x/=(1+np.arange(nb))[:,None]**2; y/=(1+np.arange(NM))[None,:]**2
  a=ip(S(x)-z0,y); t=time.time(); b=ip(x,ST(y)); print('%.12e %.12e rel %.1e  (%.1fs)'%(a,b,abs(a-b)/abs(a),time.time()-t))
