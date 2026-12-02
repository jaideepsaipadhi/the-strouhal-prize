import numpy as np, os, sys, ctypes as C
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from ldisc import LDisc, P
f='/tmp/c48U.bin'; cv='/tmp/cv48Ud1.bin'; h=np.fromfile(f,np.int64,10); nb,NM,NST,M=h[0],h[2]+1,h[7],h[5]; ny=nb*NM; H=0.1
D=LDisc(f,dict(CVEC=cv,OSEEN='48')); D._step_api(); D.tables(NST+1,NST+1)
L=D.L; L.disc_F.argtypes=[P,P,C.c_double,P]; L.disc_nodes.argtypes=[P]; L.disc_tau.argtypes=[P]
tau=np.zeros(M); L.disc_tau(tau.ctypes.data_as(P)); print('tau',tau)
def F(y,t):
  r=np.ascontiguousarray(y.real.ravel()); i=np.ascontiguousarray(y.imag.ravel()); o=np.zeros(2*ny); L.disc_F(r.ctypes.data_as(P),i.ctypes.data_as(P),t,o.ctypes.data_as(P)); return o[:ny]+1j*o[ny:]
L.disc_setK.argtypes=[C.c_long]; L.disc_setK(int(os.environ.get('KS','3')))
Y0=np.load(os.environ.get('Y0F','/tmp/tv_smooth.npy')); D.begin(Y0)
for st in range(int(os.environ.get('NS','40'))):
  y0=D.get().ravel().copy(); D.step(st); nd=np.zeros(M*2*ny); L.disc_nodes(nd.ctypes.data_as(P)); Wn=[nd[m*2*ny:m*2*ny+ny]+1j*nd[m*2*ny+ny:(m+1)*2*ny] for m in range(M)]
  # collocation polynomial through (tau_m, W_m) (include y0 at tau=0 if tau[0]>0)
  if st in (8,16,30):
    Fn=[F(Wn[m],(st+tau[m])*H) for m in range(M)]; out=[]
    from numpy.polynomial import polynomial as Pn
    for sx in (0.1,0.25,0.5,0.75,0.9):
      l=np.zeros(M); il=np.zeros(M)
      for j in range(M):
        c=np.array([1.0])
        for k in range(M):
          if k!=j: c=Pn.polymul(c,np.array([-tau[k],1.0]))/(tau[j]-tau[k])
        l[j]=Pn.polyval(sx,c); il[j]=Pn.polyval(sx,Pn.polyint(c))
      p=y0+H*sum(il[j]*Fn[j] for j in range(M)); dp=sum(l[j]*Fn[j] for j in range(M)); d=dp-F(p,(st+sx)*H)
      dd=d.reshape(nb,NM); out+= [np.linalg.norm(dd)/np.linalg.norm(p), np.linalg.norm(dd[:,:5])/np.linalg.norm(p)]
    nodeerr=np.linalg.norm(y0+H*sum(Fn[j]*Pn.polyval(1.0,Pn.polyint(np.array([1.0]))) for j in [])-Wn[-1]) if False else 0
    print('step %d  |d|/|v| [all, m<=4] at s=.1,.25,.5,.75,.9: %s   |v| %.3e'%(st,' '.join('%.1e'%x for x in out),np.linalg.norm(Wn[-1])),flush=True)
