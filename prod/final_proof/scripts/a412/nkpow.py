# 749: transient vs asymptotic behaviour of the deflated map: track ||(QE)^k x|| per block for k=1..K on random x.
import numpy as np, os, time
import nkmf as K_
F=K_.F; F.DC.tables(F.NT,F.NT)
nY2=2*F.nY; offs=[('Y',0,nY2)]; o=nY2
for k,sh,cx in F.KEYS:
  m=int(np.prod(sh))*(2 if cx else 1); offs.append((k,o,o+m)); o+=m
rng=np.random.default_rng(int(os.environ.get('SEED','1'))); x=K_.Q(rng.standard_normal(K_.n)); x/=np.linalg.norm(x)
t0=time.time()
for k in range(1,int(os.environ.get('KMAX','30'))+1):
  x=K_.Q(F.Emv(x)); nr=np.linalg.norm(x)
  print('k=%2d |x|=%.3e  '%(k,nr)+' '.join('%s=%.2e'%(nm,np.linalg.norm(x[a:b])) for nm,a,b in offs)+'  (%.0fs)'%(time.time()-t0),flush=True)
