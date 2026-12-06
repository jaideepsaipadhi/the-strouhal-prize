# 793b: ||(I-M)^{-1} x||/||x|| for random x via Neumann partial sums (M = D QE D^-1, NK norm), tracks convergence
import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
x=Dm(K_.Q(np.random.default_rng(int(os.environ.get('SEED','5'))).standard_normal(K_.n))); x/=np.linalg.norm(x)
y=x.copy(); t=x.copy()
for k in range(1,int(os.environ.get('KN','45'))):
  t=M(t); y+=t; print('k %d  |M^k x| %.3e  |partial sum| %.4f'%(k,np.linalg.norm(t),np.linalg.norm(y)),flush=True)
np.save('/tmp/bneu_y.npy',y)
