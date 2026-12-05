# 755: does a clean mu=1 (phase) mode survive in the restricted space?
import numpy as np, nkmf as K_
F=K_.F; F.DC.tables(F.NT,F.NT)
B=np.c_[K_.Vp.real,K_.Vp.imag]; B=np.array([K_.Rp(B[:,j]) for j in range(B.shape[1])]).T
U,s,_=np.linalg.svd(B,full_matrices=False); U=U[:,s>1e-6*s[0]]; print('restricted phase span dim',U.shape[1],'sv',s,flush=True)
EU=np.array([K_.Rp(F.Emv(U[:,j])) for j in range(U.shape[1])]).T
# best mu=1 combo: min ||(EU-U)c|| / ||Uc||
A=EU-U; w,V=np.linalg.eigh(A.T@A); print('min ||Ev-v||/||v|| over span:',np.sqrt(w),flush=True)
c=V[:,0]; v=U@c; Ev=EU@c; print('Rayleigh mu',v@Ev/(v@v))
o=2*F.nY; print('block share of best v: Y %.2e z0 %.2e rest %.2e'%(np.linalg.norm(v[:o]),np.linalg.norm(v[o:o+F.N]),np.linalg.norm(v[o+F.N:])))
np.save('/tmp/phase_v.npy',v)
