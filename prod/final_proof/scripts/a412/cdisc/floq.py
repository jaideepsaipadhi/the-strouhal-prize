# 743: leading Floquet multipliers of the disc-only period map S (zero exterior data), filled coordinates, ARPACK
import numpy as np, sys, os, time
sys.argv=['mT.py','0','164']; __file__=os.path.join(os.path.dirname(os.path.abspath(__file__)),'mT.py')
exec(open(__file__).read().split("cnt=[0]")[0])
from scipy.sparse.linalg import LinearOperator, eigs
def Sx(x):  # x complex filled coords (NM*(nb-1)); S is real-linear -> use real embedding
  return PfT(fwd(Pf(x)))*0  # placeholder
def Sr(xr):
  Y=fwd(Pf(xr)); idx=[np.r_[0:PIV[m],PIV[m]+1:nb] for m in range(NM)]
  Z=np.stack([Y[idx[m],m] for m in range(NM)]).ravel(); return np.r_[Z.real,Z.imag]
k=int(os.environ.get('KF','24')); t0=time.time()
op=LinearOperator((2*nr,2*nr),matvec=Sr,dtype=float)
vals,vecs=eigs(op,k=k,which='LM',ncv=int(os.environ.get('NCV','60')),tol=1e-6)
o=np.argsort(-abs(vals)); vals=vals[o]; np.save('/tmp/floqvals.npy',vals); np.save('/tmp/floqvecs.npy',vecs[:,o])
print('|mu|:',np.array2string(abs(vals),precision=4)); print('(%.0fs)'%(time.time()-t0))
