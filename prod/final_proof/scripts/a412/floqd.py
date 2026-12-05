# 753: second Arnoldi pass on the DEFLATED map QEQ (Q from nkmf, orthogonal, real-field) to resolve the 0.6-0.81 band.
import numpy as np, os, time
import nkmf as K_
from scipy.sparse.linalg import LinearOperator, eigs
F=K_.F; F.DC.tables(F.NT,F.NT); cnt=[0]; t0=time.time()
def mv(x):
  cnt[0]+=1; y=K_.Q(F.Emv(K_.Q(x)))
  if cnt[0]%5==0: print('  matvec %d %.0fs'%(cnt[0],time.time()-t0),flush=True)
  return y
op=LinearOperator((K_.n,K_.n),matvec=mv,dtype=float)
v0=K_.Q(np.random.default_rng(7).standard_normal(K_.n))
k=int(os.environ.get('NEV','14'))
from scipy.sparse.linalg import ArpackNoConvergence
try: vals,vecs=eigs(op,k=k,which='LM',ncv=int(os.environ.get('NCV','36')),tol=1e-4,v0=v0,maxiter=int(os.environ.get('MAXIT','6')))
except ArpackNoConvergence as e: vals,vecs=e.eigenvalues,e.eigenvectors; print('partial: %d converged'%len(vals),flush=True)
o=np.argsort(-abs(vals)); vals,vecs=vals[o],vecs[:,o]
print('deflated-map multipliers |mu|:',np.array2string(abs(vals),precision=4)); print(vals)
np.save('/tmp/floqd2_vals.npy',vals); np.save('/tmp/floqd2_vecs.npy',vecs); print('matvecs',cnt[0],flush=True)
