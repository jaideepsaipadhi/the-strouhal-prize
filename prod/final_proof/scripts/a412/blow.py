# 793: lower bounds on b = ||(I - QEQ)^{-1}|| in the NK norm: ||x|| / ||(I - M)x||, M = D QE D^-1, for candidate x
import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
cands={'nkw top (752)':np.load('/tmp/nkw_x.npy')}
V=np.load('/tmp/floqd2_vecs.npy')
for j in range(0,8,2): cands['band vec %d'%j]=Dm(K_.Rp(np.real(V[:,j])))
cands['random']=Dm(K_.Q(np.random.default_rng(5).standard_normal(K_.n)))
for tag,x in cands.items():
  x=x/np.linalg.norm(x); r=x-M(x); print('%-16s ||x||/||(I-M)x|| = %.2f'%(tag,1/np.linalg.norm(r)),flush=True)
