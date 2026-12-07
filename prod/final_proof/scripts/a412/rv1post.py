import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
acc,tot=np.load('/tmp/rv1.npy',allow_pickle=True)
try: pk=F.packY(acc)
except Exception: pk=F.packY(acc.T)
rD=np.linalg.norm(Dm(np.r_[pk,np.zeros(K_.n-len(pk))])[:len(pk)]); print('|r|_raw %.3e  |r|_D %.3e  v1.r %.3e  rel %.2e  alpha_r(sig1=600) %.3f'%(np.linalg.norm(pk),rD,tot,abs(tot)/rD,600*abs(tot)/rD))
