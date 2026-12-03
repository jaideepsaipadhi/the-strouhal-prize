import numpy as np, os, sys, ctypes as C
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from ldisc import LDisc
f='/tmp/c48U.bin'; cv='/tmp/cv48Ud1.bin'; h=np.fromfile(f,np.int64,10); nb,NM,NST=h[0],h[2]+1,h[7]
D=LDisc(f,dict(CVEC=cv,OSEEN='48')); D._step_api(); D.tables(NST+1,NST+1)
P=C.POINTER(C.c_double); D.L.disc_adjtest.argtypes=[C.c_int,C.c_int,C.c_double,C.c_double,P,P,P]
def op(k,tr,x,t=0.7,d=0.05):
  r=np.ascontiguousarray(x.real.ravel()); i=np.ascontiguousarray(x.imag.ravel()); o=np.zeros(2*nb*NM)
  D.L.disc_adjtest(k,tr,t,d,r.ctypes.data_as(P),i.ctypes.data_as(P),o.ctypes.data_as(P)); return (o[:nb*NM]+1j*o[nb*NM:]).reshape(nb,NM)
rng=np.random.default_rng(2); ip=lambda a,b: np.real(np.vdot(a,b))
tau=None
for k,d in [(0,0),(1,0),(2,float(sys.argv[1]) if len(sys.argv)>1 else 0.05)]:
  for mm in [None,0,1,5]:
    x=rng.standard_normal((nb,NM))+1j*rng.standard_normal((nb,NM)); y=rng.standard_normal((nb,NM))+1j*rng.standard_normal((nb,NM))
    if mm is not None: x[:,np.arange(NM)!=mm]=0; y[:,np.arange(NM)!=mm]=0
    a=ip(op(k,0,x,d=d),y); b=ip(x,op(k,1,y,d=d)); print(k,mm,'%.6e %.6e rel %.1e'%(a,b,abs(a-b)/max(abs(a),1e-300)))
