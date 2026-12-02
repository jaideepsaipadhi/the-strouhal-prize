import numpy as np, scipy.sparse as sp
src=open('/tmp/cpl_imex5.py').read().split("NT=int(os.environ.get('NT'")[0]
exec(src)
cn=np.load('/tmp/cn20.npy'); Bz=np.load('/tmp/strip_gal_base.npz'); Kh=10
# harmonic vectors of the orbit state [c, w, psi]
Vh={}
for k in range(-Kh,Kh+1):
  c=cn[Kh+k].ravel(); w=Bz['z'][Kh+k].ravel(); psi=-LapF.solve(w.astype(complex))  # crude psi; algebraic rows fix it
  Vh[k]=np.concatenate([c,w,psi])
Bq={q:Abig(0.0,{q}) for q in range(-Kh,Kh+1)}
Mb=Mbig.tocsr()
def blocks(r):
  return np.linalg.norm(r[:Nd][diff[:Nd]]),np.linalg.norm(r[Nd:Nd+Ns][diff[Nd:Nd+Ns]]),np.linalg.norm(r[alg])
for k in (1,2):
  P={kk:1j*kk*Om*Vh[kk] for kk in Vh}             # phase vector harmonics
  r=1j*k*Om*(Mb@P[k])+sum(Bq[q]@P[k-q] for q in Bq if (k-q) in P)
  ref=1j*k*Om*(Mb@P[k]); 
  print('k=%d residual disc %.2e strip %.2e alg %.2e | scale disc %.2e strip %.2e'%((k,)+blocks(r)+blocks(ref)[:2]))
