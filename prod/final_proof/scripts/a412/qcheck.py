import numpy as np,sys,os
from stripbase import make
RO=48.; Qe=None
n=np.fromfile('/tmp/nqS.bin',np.int64,1)[0]; a=np.fromfile('/tmp/nqS.bin')[1:].reshape(n,-1,2); Qe=a[0,:,0]+1j*a[0,:,1]
CV=open('/tmp/cv48Sd1.bin','rb'); NM=161; nb=345; CV.seek(8*NM+8*2*NM*nb); v0p=np.fromfile(CV,np.float64,1)[0]
for Y,x1 in ((12,200),(24,200),(24,400),(32,400)):
  S=make(x0=36.,x1=x1,Y=Y,h=0.25); Rs=np.hypot(S.X,S.Yg); Ts=np.arctan2(S.Yg,S.X); o=Rs>RO
  z0=sum(2*np.real(1j*k*S.Om*S.wb[k]) for k in range(1,len(S.wb)))
  m=np.arange(1,6)[:,None]; pind=((RO/Rs[o])**m*np.exp(-1j*m*Ts[o])/(2*m)*z0[o]).sum(1)*S.h**2/(2*np.pi)
  print('Y=%d x1=%d  q m1..5'%(Y,x1),np.round(2*pind/v0p,4),flush=True)
print('exact               ',np.round(Qe[1:6],4))
S=make(x0=36.,x1=400,Y=24,h=0.25); Rs=np.hypot(S.X,S.Yg); Ts=np.arctan2(S.Yg,S.X)
z0=sum(2*np.real(1j*k*S.Om*S.wb[k]) for k in range(1,len(S.wb)))
for hf in (0.25,0.5,1.0):
  S2=make(x0=36.,x1=200,Y=12,h=hf) if hf!=0.25 else S
  R2=np.hypot(S2.X,S2.Yg); T2=np.arctan2(S2.Yg,S2.X); z2=sum(2*np.real(1j*k*S2.Om*S2.wb[k]) for k in range(1,len(S2.wb)))
  for wt in ('sharp','frac'):
    W=(R2>RO).astype(float) if wt=='sharp' else np.clip((R2-RO)/S2.h+0.5,0,1)
    m=np.arange(1,4)[:,None]; o=W>0; p=((RO/R2[o])**m*np.exp(-1j*m*T2[o])/(2*m)*(W*z2)[o]).sum(1)*S2.h**2/(2*np.pi)
    print('h=%.2f %s q m1..3'%(hf,wt),np.round(2*p/v0p,4),flush=True)
