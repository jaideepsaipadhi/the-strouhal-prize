import numpy as np, os, sys, ctypes as C
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from ldisc import LDisc, P
f='/tmp/c48U.bin'; cv='/tmp/cv48Ud1.bin'; h=np.fromfile(f,np.int64,10); nb,NM,NST,M=h[0],h[2]+1,h[7],h[5]; ny=nb*NM; H=float(os.environ.get('SDC_H','0.1'))
M=int(np.fromfile(os.environ['SDC_FILE'],np.int64,1)[0]) if 'SDC_FILE' in os.environ else M
EV=dict(CVEC=cv,OSEEN='48'); EV.update({k:os.environ[k] for k in ('SDC_FILE','SDC_H') if k in os.environ}); D=LDisc(f,EV); D._step_api(); D.tables(NST+1,NST+1)
L=D.L; L.disc_Fe.argtypes=[P,P,C.c_double,P]; L.disc_filt.argtypes=[P,P,C.c_double,P]; L.disc_norms.argtypes=[P,P,P]; L.disc_F.argtypes=[P,P,C.c_double,P]; L.disc_nodes.argtypes=[P]; L.disc_tau.argtypes=[P]
tau=np.zeros(M); L.disc_tau(tau.ctypes.data_as(P)); print('tau',tau)
def NR(x):
  r=np.ascontiguousarray(x.real.ravel()); i=np.ascontiguousarray(x.imag.ravel()); o=np.zeros(3); L.disc_norms(r.ctypes.data_as(P),i.ctypes.data_as(P),o.ctypes.data_as(P)); return o
def FL(x,tau_):
  r=np.ascontiguousarray(x.real.ravel()); i=np.ascontiguousarray(x.imag.ravel()); o=np.zeros(2*ny); L.disc_filt(r.ctypes.data_as(P),i.ctypes.data_as(P),tau_,o.ctypes.data_as(P)); return o[:ny]+1j*o[ny:]
def FE(y,t):
  r=np.ascontiguousarray(y.real.ravel()); i=np.ascontiguousarray(y.imag.ravel()); o=np.zeros(2*ny); L.disc_Fe(r.ctypes.data_as(P),i.ctypes.data_as(P),t,o.ctypes.data_as(P)); return o[:ny]+1j*o[ny:]
def F(y,t):
  r=np.ascontiguousarray(y.real.ravel()); i=np.ascontiguousarray(y.imag.ravel()); o=np.zeros(2*ny); L.disc_F(r.ctypes.data_as(P),i.ctypes.data_as(P),t,o.ctypes.data_as(P)); return o[:ny]+1j*o[ny:]
L.disc_setK.argtypes=[C.c_long]; L.disc_setK(int(os.environ.get('KS','3')))
Y0=np.load(os.environ.get('Y0F','/tmp/tv_smooth.npy')); D.begin(Y0)
for st in range(int(os.environ.get('NS','40'))):
  y0=D.get().ravel().copy(); D.step(st); nd=np.zeros(M*2*ny); L.disc_nodes(nd.ctypes.data_as(P)); Wn=[nd[m*2*ny:m*2*ny+ny]+1j*nd[m*2*ny+ny:(m+1)*2*ny] for m in range(M)]
  # collocation polynomial through (tau_m, W_m) (include y0 at tau=0 if tau[0]>0)
  if abs(st*H-0.8)<1e-9 or abs(st*H-1.6)<1e-9 or abs(st*H-3.0)<1e-9:
    Fn=[F(Wn[m],(st+tau[m])*H) for m in range(M)]; out=[]
    from numpy.polynomial import polynomial as Pn
    def dfun(sx):
      l=np.zeros(M); il=np.zeros(M); J0=1 if os.environ.get('RADAU') else 0
      for j in range(J0,M):
        c=np.array([1.0])
        for k in range(J0,M):
          if k!=j: c=Pn.polymul(c,np.array([-tau[k],1.0]))/(tau[j]-tau[k])
        l[j]=Pn.polyval(sx,c); il[j]=Pn.polyval(sx,Pn.polyint(c))
      p=y0+H*sum(il[j]*Fn[j] for j in range(M)); dp=sum(l[j]*Fn[j] for j in range(M)); return dp-F(p,(st+sx)*H),p
    tt=float(os.environ.get('TAUF','0.25')); ds=0.02
    for sx in (0.25,0.75):
      d,p=dfun(sx); g=FL(d,tt); gp=FL(dfun(sx+ds)[0],tt); gm=FL(dfun(sx-ds)[0],tt); gdot=(gp-gm)/(2*ds*H)
      Bg=FE(g,(st+sx)*H); E=np.sqrt(NR(p)[0])
      out+=[np.sqrt(abs(NR(d)[2]))/E, np.sqrt(abs(NR(g)[0]))/E, np.sqrt(abs(NR(gdot)[2]))/E, np.sqrt(abs(NR(Bg)[2]))/E]
    nodeerr=np.linalg.norm(y0+H*sum(Fn[j]*Pn.polyval(1.0,Pn.polyint(np.array([1.0]))) for j in [])-Wn[-1]) if False else 0
    print('step %d  |d|/|v| [d Vd, g E, gdot Vd, Bg Vd] at s=.25,.75: %s   |v| %.3e'%(st,' '.join('%.1e'%x for x in out),np.linalg.norm(Wn[-1])),flush=True)
