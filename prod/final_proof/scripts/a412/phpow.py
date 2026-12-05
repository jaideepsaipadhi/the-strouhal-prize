# 755b: deflate everything EXCEPT the phase vectors; power-iterate; a genuine mu=1 shows up as ratio -> 1.
import numpy as np, nkmf as K_
F=K_.F; F.DC.tables(F.NT,F.NT)
B=np.c_[K_.Vr.real,K_.Vr.imag]; B=np.array([K_.Rp(B[:,j]) for j in range(B.shape[1])]).T
U,s,_=np.linalg.svd(B,full_matrices=False); U=U[:,s>1e-8*s[0]]; print('basis w/o phase',U.shape[1],flush=True)
Q=lambda x: K_.Rp(x-U@(U.T@x))
x=Q(np.load('/tmp/phase_v.npy')) if __import__('os').environ.get('START')=='ph' else Q(np.random.default_rng(2).standard_normal(K_.n)); x/=np.linalg.norm(x); prev=None
for k in range(1,26):
  y=Q(F.Emv(x)); r=np.linalg.norm(y); ray=x@y
  print('k %d ratio %.5f rayleigh %.5f'%(k,r,ray),flush=True); prev=x; x=y/r
np.save('/tmp/phpow_x.npy',x)
