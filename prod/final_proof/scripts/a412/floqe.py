# 760c: with the smooth strip base (WSMOOTH=1): top multipliers of E deflated by the non-phase slow modes only.
import numpy as np, os, time
import nkmf as K_
from scipy.sparse.linalg import LinearOperator, eigs, ArpackNoConvergence
F=K_.F; F.DC.tables(F.NT,F.NT)
B=np.c_[K_.Vr.real,K_.Vr.imag]; B=np.array([K_.Rp(B[:,j]) for j in range(B.shape[1])]).T
U,s,_=np.linalg.svd(B,full_matrices=False); U=U[:,s>1e-8*s[0]]; Q=lambda x: K_.Rp(x-U@(U.T@x)); print('basis',U.shape[1],flush=True)
cnt=[0]; t0=time.time()
def mv(x):
  cnt[0]+=1; y=Q(F.Emv(Q(x)))
  if cnt[0]%5==0: print('  matvec %d %.0fs'%(cnt[0],time.time()-t0),flush=True)
  return y
op=LinearOperator((K_.n,K_.n),matvec=mv,dtype=float)
try: vals,vecs=eigs(op,k=6,which='LM',ncv=20,tol=1e-4,v0=Q(np.random.default_rng(9).standard_normal(K_.n)),maxiter=5)
except ArpackNoConvergence as e: vals,vecs=e.eigenvalues,e.eigenvectors; print('partial',len(vals))
print('multipliers',vals,'|.|',abs(vals),flush=True); np.save('/tmp/floqe_vals.npy',vals); np.save('/tmp/floqe_vecs.npy',vecs)
