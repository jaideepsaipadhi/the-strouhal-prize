import os, numpy as np; os.environ['IT']='0'
import sys; sys.argv=['x']; import nkmf as K
rng=np.random.default_rng(0); x=K.Rp(rng.standard_normal(K.n))
p=K.Pi(x); print('idempotent err',np.linalg.norm(K.Pi(p)-p)/np.linalg.norm(p),' |Pi x|/|x|',np.linalg.norm(p)/np.linalg.norm(x))
for j in range(K.VV.shape[1]): v=K.VV[:,j]; print(j, np.round(K.mu[K.keep[j]] if j<len(K.keep) else 1,4),'Pi v err %.1e'%(np.linalg.norm(K.Pi(np.real(v))-np.real(v))/np.linalg.norm(np.real(v))))
