# phase-mode defect of a final state file vs phase48 (velocity norm by region)
import numpy as np,sys
f=__import__('os').environ.get('EXF','/tmp/c48P.bin'); h=np.fromfile(f,np.int64,10); nb,nq,MM,NTG,KO,M,K,NST,ND,KB=h; NM=MM+1
d=np.memmap(f,np.float64,'r'); o0=10+3+M+3*M*M+ND; rq=1/np.array(d[o0:o0+nq]); o=o0+nq
B0=np.array(d[o:o+nq*nb]).reshape(nq,nb); B1=np.array(d[o+nq*nb:o+2*nq*nb]).reshape(nq,nb)
oo=np.argsort(rq); wq=np.zeros(nq); wq[oo]=np.gradient(rq[oo])*rq[oo]; mv=np.arange(NM); cm=np.where(mv==0,1,2)
y=np.load(__import__('os').environ.get('PH','/tmp/phase48.npy'))
def vel(v): return (1j*mv[None,:]*(B0@v))/rq[:,None], -(B1@v)
for fn in sys.argv[1:]:
  w=np.fromfile(fn).reshape(-1,2,nb,NM)[-1]; Y=w[0]+1j*w[1]; a=vel(Y-y); b=vel(y); out=[]
  for R in (10,20,30,40,48.1):
    s=rq<R; E=lambda u: np.sqrt(((abs(u[0][s])**2+abs(u[1][s])**2)*wq[s,None]*cm[None,:]).sum()); out.append(E(a)/E(b))
  # best-fit multiplier on r<20: <Phi v, v>/<v,v>
  s=rq<20; ip=lambda p,q: ((np.conj(p[0][s])*q[0][s]+np.conj(p[1][s])*q[1][s])*wq[s,None]*cm).sum()
  vy=vel(Y); print(fn,'defect r<10,20,30,40,48:',np.round(out,4),' Rayleigh mu(r<20) %.4f'%abs(ip(b,vy)/ip(b,b)))
