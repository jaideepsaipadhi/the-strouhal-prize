# 746: left Floquet vectors of the extended map: Arnoldi on E^T
import numpy as np, sys, os, time
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); sys.argv=['x']; import floqc as F
from scipy.sparse.linalg import LinearOperator, eigs
F.DC.tables(F.NT,F.NT); n=337592; cnt=[0]; t0=time.time()
def mv(w):
  cnt[0]+=1
  if cnt[0]%5==0: print('  matvec %d %.0fs'%(cnt[0],time.time()-t0),flush=True)
  return F.EmvT(w)
vals,vecs=eigs(LinearOperator((n,n),matvec=mv,dtype=float),k=20,which='LM',ncv=45,tol=1e-6)
o=np.argsort(-abs(vals)); np.save('/tmp/floqcT_vals.npy',vals[o]); np.save('/tmp/floqcT_vecs.npy',vecs[:,o])
print('|mu| (adjoint):',np.array2string(abs(vals[o]),precision=4)); print('(%d matvecs %.0fs)'%(cnt[0],time.time()-t0))
