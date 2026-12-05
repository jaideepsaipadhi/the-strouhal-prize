# 765: top multipliers of the restricted E with the Kelvin-circulation feedback (GK -> m=0 edge u_theta) cut (NOGK=1)
import numpy as np, os, time
import nkmf as K_
from scipy.sparse.linalg import LinearOperator, eigs, ArpackNoConvergence
F=K_.F; F.DC.tables(F.NT,F.NT); cnt=[0]; t0=time.time()
def mv(x):
  cnt[0]+=1; y=K_.Rp(F.Emv(K_.Rp(x)))
  if cnt[0]%5==0: print('  matvec %d %.0fs'%(cnt[0],time.time()-t0),flush=True)
  return y
op=LinearOperator((K_.n,K_.n),matvec=mv,dtype=float)
try: vals,vecs=eigs(op,k=8,which='LM',ncv=24,tol=1e-4,v0=K_.Rp(np.random.default_rng(4).standard_normal(K_.n)),maxiter=5)
except ArpackNoConvergence as e: vals,vecs=e.eigenvalues,e.eigenvectors; print('partial',len(vals))
o=np.argsort(-abs(vals)); vals=vals[o]; print('multipliers',vals,'\n|.|',abs(vals),flush=True); np.save(''+os.environ.get('OUT','/tmp/floqg')+'_vals.npy',vals); np.save(''+os.environ.get('OUT','/tmp/floqg')+'_vecs.npy',vecs[:,o])
