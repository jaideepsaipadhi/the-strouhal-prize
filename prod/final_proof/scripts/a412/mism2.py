import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
import nkmf as K
nY=2*F.nY; h=K.Rp(np.load('/tmp/v1raw.npy')); h[nY:]=0; h/=np.linalg.norm(Dm(h)[:nY]); c=np.zeros(K_.n-nY)
for it in range(14):
  F.MISM.clear(); y=F.Emv(np.r_[h[:nY],c]); cn=y[nY:]; dc=np.linalg.norm(cn-c)/(np.linalg.norm(cn)+1e-30); c=cn
  A=np.array(F.MISM); last=A[A[:,1]==A[:,1].max()]; d=last[:,2]-last[:,3]
  print('sweep %d dc %.1e  mismatch rel %.3e  |u1D| %.3e'%(it,dc,np.sqrt((d**2).mean()/(last[:,3]**2).mean()),np.sqrt((last[:,3]**2).mean())),flush=True)
  if dc<1e-4: break
