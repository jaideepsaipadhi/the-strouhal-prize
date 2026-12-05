# 758a: time derivative of the disc orbit state at t=0 in the disc (libdisc) basis, from orbit psi harmonics.
import numpy as np
o=np.load('/tmp/orbps.npz'); ps=o['ps'][0]; rq=o['rq']; mv=o['mv']; KG=int(o['KG']); Om=float(o['Om'])
f='/tmp/c48U.bin'; h=np.fromfile(f,np.int64,10); nb,nq,MM=h[0],h[1],h[2]; NM=MM+1; M_,ND=h[5],h[8]; d=np.memmap(f,np.float64,'r')
o_=10+3+M_+3*M_*M_+ND; ri=np.array(d[o_:o_+nq]); o_+=nq; Bd=[np.array(d[o_+k*nq*nb:o_+(k+1)*nq*nb]).reshape(nq,nb) for k in range(3)]
print('rq vs 1/ri max rel diff',np.max(abs(rq-1/ri)/rq))
cv=open('/tmp/cv48Ud1.bin','rb'); PIV=np.fromfile(cv,np.int64,NM); SV=np.fromfile(cv,np.float64,NM*nb).reshape(NM,nb)
ks=np.arange(-KG,KG+1)
Yd=np.zeros((nb,NM),complex); Y0=np.zeros((nb,NM),complex); rel=[]
for m in range(NM):
  j=np.flatnonzero(mv==m)[0]
  pd=(1j*ks*Om)[:,None]*ps[:,j,:]; tgt=pd.sum(0); tgt0=ps[:,j,:].sum(0) if m>0 else (ps[:,j,:].sum(0)-ps[KG,j,:])
  p=PIV[m]; idx=np.r_[0:p,p+1:nb]; Pm=np.zeros((nb,nb-1)); Pm[idx,np.arange(nb-1)]=1; Pm[p,:]=SV[m][idx]
  A=Bd[0]@Pm
  for T,Ydst in ((tgt,Yd),(tgt0,Y0)):
    c,*_=np.linalg.lstsq(A,T,rcond=None); Ydst[:,m]=Pm@c
  rel.append(np.linalg.norm(Bd[0]@Yd[:,m]-tgt)/max(np.linalg.norm(tgt),1e-300))
print('psi-fit rel residual per m (0..8):',np.round(rel[:9],4),' max',max(rel))
np.save('/tmp/ydot0.npy',Yd); np.save('/tmp/yorb0.npy',Y0); print('|Ydot| per m 0..5',np.round(np.linalg.norm(Yd,axis=0)[:6],4))
