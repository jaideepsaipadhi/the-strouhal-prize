# 768: growth rate of ||E^k x|| (restricted space) -- detects an unstable multiplier without Arnoldi
import numpy as np, os, time, nkmf as K_
F=K_.F; F.DC.tables(F.NT,F.NT)
x=K_.Rp(np.random.default_rng(11).standard_normal(K_.n)); x/=np.linalg.norm(x); L=0.0; t0=time.time()
for k in range(1,int(os.environ.get('KMAX','16'))+1):
  x=K_.Rp(F.Emv(x)); r=np.linalg.norm(x); L+=np.log(r); x/=r
  print('k %2d step ratio %.4f  geo-mean %.4f  (%.0fs)'%(k,r,np.exp(L/k),time.time()-t0),flush=True)
np.save('/tmp/pg_x.npy',x)
