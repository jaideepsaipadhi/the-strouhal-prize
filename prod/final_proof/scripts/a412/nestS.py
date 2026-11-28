import numpy as np,subprocess,os
f='/tmp/c48S.bin'; h=np.fromfile(f,np.int64,10); nb,nq,MM,NTG,KO,M,K,NST,ND,KB=h; NM=MM+1; RO=48.; nu=0.04; lam=1/(2*nu); H=0.1
d=np.memmap(f,np.float64,'r'); o=10+3+M+3*M*M+ND; ri=np.array(d[o:o+nq]); rq=1/ri; o+=nq; Bd=[np.array(d[o+k*nq*nb:o+(k+1)*nq*nb]).reshape(nq,nb) for k in range(4)]
CV=open('/tmp/cv48Sd1.bin','rb'); piv=np.fromfile(CV,np.int64,NM); SV=np.fromfile(CV,np.float64,NM*nb).reshape(NM,nb)
YS=np.load('/tmp/phallS.npy'); mv=np.arange(NM)
oo=np.argsort(rq); last=oo[-16:]; x=rq[last]; a,b=x.min(),x.max(); c=(a+b)/2; hw=(b-a)/2+1e-9; V=np.polynomial.legendre.legvander((x-c)/hw,15); Vi=np.linalg.inv(V)
s0=(RO-c)/hw
def endv(F,dd): # F (16, NM)
  C=Vi@F; out=[]
  for mm in range(F.shape[1]): L=np.polynomial.legendre.Legendre(C[:,mm]); out.append((L.deriv(dd) if dd else L)(s0)/hw**dd)
  return np.array(out)
def omega(y):
  P0=Bd[0]@y; P1=Bd[1]@y; P2=Bd[2]@y; return -(P2+P1*ri[:,None]-(mv**2)[None,:]*P0*ri[:,None]**2)
NTH=512; th=2*np.pi*np.arange(NTH)/NTH; cm=np.where(mv==0,1,2)
def ring(cf): return np.real((cm[:,None]*cf[:,None]*np.exp(1j*mv[:,None]*th[None,:])).sum(0))
Q=np.zeros((NST+1,NM),complex); G=np.zeros((NST+1,NM),complex); GA=np.zeros(NST+1,complex)
OM=[omega(YS[n]) for n in range(NST+1)]
for n in range(NST+1):
  y=YS[n]; Q[n,1:]=np.array([y[piv[m],m]-SV[m]@y[:,m] for m in range(1,NM)]); GA[n]=y[piv[0],0]
  w0=endv(OM[n][last],0); w1=endv(OM[n][last],1); nn=min(n+1,NST); pp=max(n-1,0); wt=(endv(OM[nn][last],0)-endv(OM[pp][last],0))/((nn-pp)*H)
  g=ring(w1)-(lam*(np.cos(th)-1)*ring(w0)-ring(wt)); G[n]=np.fft.fft(g)[:NM]/NTH
G[:,0]=0
def wr(fn,A):
  with open(fn,'wb') as fh: np.array([A.shape[0]],np.int64).tofile(fh); np.c_[A.real.ravel(),A.imag.ravel()].ravel().tofile(fh)
wr('/tmp/nqS.bin',Q); wr('/tmp/ngS.bin',G); wr('/tmp/ngaS.bin',GA)
E='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/integ9c'
for tag,env in (('A',dict(ABC='/tmp/nqS.bin',GBC='/tmp/ngaS.bin')),('AB',dict(ABC='/tmp/nqS.bin',GBC='/tmp/ngaS.bin',BBC='/tmp/ngS.bin'))):
  subprocess.run([E,f,'/tmp/nS_%s.bin'%tag],env=dict(os.environ,CVEC='/tmp/cv48Sd1.bin',OSEEN='48',**env),capture_output=True)
print('max |G|',abs(G).max(),' |Q|',abs(Q).max())
