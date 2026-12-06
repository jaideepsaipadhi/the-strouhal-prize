# 790a: space-time vorticity residual harmonics R_{k,m}(r) of the orbit at the disc quadrature radii in r<5 and r>40
import os, sys, numpy as np, time
for _k,_v in dict(GAL_R='48',GAL_BC_G='/tmp/g48_M176.npz',GAL_BC_M0='DTN',GAL_RE='50',NTH='256').items(): os.environ.setdefault(_k,_v)
os.environ.setdefault('ORB','/tmp/R48M176/orbit.npz'); os.environ.setdefault('SIZE','6,10,176,10,G8:2:24:3,Z8.0:96')
src=open('yest48h.py').read(); pre=src.split('rows = []')[0]
g0={'__file__':os.path.abspath('yest48h.py'),'__name__':'x'}; exec(pre,g0)
fields_at=g0['fields_at']; timeser=g0['timeser']; Om=g0['Om']; tt=g0['tt']; NTT=len(tt); NTH=g0['NTH']; nu=0.04
f='/tmp/c48U.bin'; h=np.fromfile(f,np.int64,10); nb,nq=h[0],h[1]; M_,ND=h[5],h[8]; d=np.memmap(f,np.float64,'r'); ri=np.array(d[10+3+M_+3*M_*M_+ND:10+3+M_+3*M_*M_+ND+nq]); rq=1/ri
idx=np.flatnonzero((rq<float(os.environ.get('RLO','5')))|(rq>float(os.environ.get('RHI','40'))))
print('radii',len(idx),'NTT',NTT,'Om',Om,flush=True); out=np.zeros((len(idx),NTT,NTH),complex); t0=time.time()
for ii,i in enumerate(idx):
  r=rq[i]; F=fields_at(r)
  dZt=sum((1j*k*Om*F[k][0])[None,:]*np.exp(1j*k*Om*tt)[:,None] for k in F).real
  res=dZt+timeser(F,1)*timeser(F,3)+timeser(F,2)*timeser(F,4)-nu*timeser(F,5)
  out[ii]=np.fft.fft(np.fft.fft(res,axis=0)/NTT,axis=1)/NTH
  if ii%20==0: print(ii,'r=%.2f |res|rms %.2e  %.0fs'%(r,np.sqrt((res**2).mean()),time.time()-t0),flush=True)
np.savez('/tmp/resw.npz',idx=idx,R=out,Om=Om,NTT=NTT)
