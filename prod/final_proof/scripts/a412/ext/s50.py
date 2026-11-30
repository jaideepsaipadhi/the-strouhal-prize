import numpy as np, sys, time; sys.path.insert(0,'.')
import gal_dtn_k1 as g
R,nu,Om,M=48.,0.04,0.38316,40
for D in [1.36]:
  for k in [1,2,3]:
    t=time.time()
    wd=g.K1Wake(R,nu,D,Om,k); w0=g.K1Wake(R,nu,D,Om,k,deficit=False)
    E,F,th,chi=wd.ring_maps(M); S=wd.source_Q(M)@E; S0=w0.source_Q(M)@E
    n=lambda A: np.linalg.norm(A,2)
    print('k=%d eps0=%.3f ||S_def||=%.4g ||S_free||=%.4g ||diff||=%.4g  rel %.1f%%  (%.0fs)'%(k,getattr(wd,'eps0',np.nan),n(S),n(S0),n(S-S0),100*n(S-S0)/n(S0),time.time()-t),flush=True)
