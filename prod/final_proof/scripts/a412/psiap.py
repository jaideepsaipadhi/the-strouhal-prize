# apply Psi' (records slaved) to Y vector in file IN -> OUT (raw coords)
import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
nY=2*F.nY; h=np.load(os.environ['IN']); c=np.zeros(K_.n-nY)
for it in range(25):
  y=F.Emv(np.r_[h,c]); cn=y[nY:]; dc=np.linalg.norm(cn-c)/(np.linalg.norm(cn)+1e-30); c=cn
  if dc<1e-4: break
np.save(os.environ['OUT'],y[:nY]); print('psi done',it)
