import numpy as np
def load(R):
  f='/tmp/c%d.bin'%R; h=np.fromfile(f,np.int64,10); nb,nq,MM,NTG,KO,M,K,NST,ND,KB=h; NM=MM+1
  d=np.memmap(f,np.float64,'r'); o=(10*8+8*(3+M+3*M*M+ND))//8; ri=np.array(d[o:o+nq]); o+=nq
  B0=np.array(d[o:o+nq*nb]).reshape(nq,nb); o+=nq*nb; B1=np.array(d[o:o+nq*nb]).reshape(nq,nb)
  w=np.fromfile('/tmp/c%dW.bin'%R).reshape(M,2,nb*NM)[-1]; y=(w[0]+1j*w[1]).reshape(nb,NM)
  rq=1/ri; ur=(1j*np.arange(NM)[None,:]*(B0@y))*ri[:,None]; ut=-(B1@y)
  return rq,ur,ut
r1,a1,b1=load(36); r2,a2,b2=load(48)
rg=np.linspace(1.05,20,400)
from scipy.interpolate import interp1d
def on(rq,F): o=np.argsort(rq); return interp1d(rq[o],F[o],axis=0)(rg)
du=on(r1,a1)-on(r2,a2); dt=on(r1,b1)-on(r2,b2); u0=on(r2,a2); t0=on(r2,b2)
w=rg[:,None]*np.gradient(rg)[:,None]
e=(w*(abs(du)**2+abs(dt)**2)).sum(0); tot=(w*(abs(u0)**2+abs(t0)**2)).sum()
print('relative velocity difference on r<20 (RO36 vs RO48): %.2e'%np.sqrt(e.sum()/tot))
print('share by m:',' '.join('m%d:%.2f'%(m,e[m]/e.sum()) for m in range(8)),' m>=8: %.2f'%(e[8:].sum()/e.sum()))
