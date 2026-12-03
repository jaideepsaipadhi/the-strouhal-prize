# 728: dot test of the disc step adjoint including boundary-data tables Q (NAB x NM), G (NGB)
import numpy as np, os, sys, ctypes as C
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from ldisc import LDisc
f='/tmp/c48U.bin'; cv='/tmp/cv48Ud1.bin'; h=np.fromfile(f,np.int64,10); nb,NM,NST=h[0],h[2]+1,h[7]
D=LDisc(f,dict(CVEC=cv,OSEEN='48')); D._step_api(); NT=NST+1; D.tables(NT,NT)
P=C.POINTER(C.c_double); L=D.L; L.disc_stepT.argtypes=[C.c_long,P,P]; L.disc_dacc.argtypes=[C.c_int]; L.disc_dget.argtypes=[P,P]
rng=np.random.default_rng(3); st=int(sys.argv[1]) if len(sys.argv)>1 else 11; ip=lambda a,b: np.real(np.vdot(a,b))
cr=lambda *s: rng.standard_normal(s)+1j*rng.standard_normal(s)
x=cr(nb,NM); Q=cr(NT,NM); Q[:,0]=0; G=cr(NT); y=cr(nb,NM)
for j in range(NT): D.setq(j,Q[j]); D.setg(j,G[j])
D.begin(x); D.set(x); D.step(st); a=ip(D.get(),y)
L.disc_dacc(1); r=np.ascontiguousarray(y.real.ravel()); i=np.ascontiguousarray(y.imag.ravel()); L.disc_stepT(st,r.ctypes.data_as(P),i.ctypes.data_as(P))
qb=np.zeros(2*NT*NM); gb=np.zeros(2*NT); L.disc_dget(qb.ctypes.data_as(P),gb.ctypes.data_as(P))
Qb=(qb[0::2]+1j*qb[1::2]).reshape(NT,NM); Gb=gb[0::2]+1j*gb[1::2]; xb=(r+1j*i).reshape(nb,NM)
b=ip(x,xb)+ip(Q,Qb)+ip(G,Gb); print('%.12e %.12e rel %.1e'%(a,b,abs(a-b)/abs(a)))
print('data parts: Q %.4e  G %.4e  nonzero Q rows'%(ip(Q,Qb),ip(G,Gb)),np.nonzero(abs(Qb).sum(1))[0])
