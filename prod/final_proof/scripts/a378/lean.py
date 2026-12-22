import os,sys,time; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np,scipy.sparse as sp
S='6,10,176,10,G8:2:24:3,Z8.0:96'
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None)
rng=np.random.default_rng(0);y=rng.standard_normal(R.N);x=rng.standard_normal(len(R.full(y)))
print('adjoint full/red: <full y,x> %.12e  <y,red x> %.12e'%(R.full(y)@x,y@R.red(x)),flush=True)
os.environ['RED_ORTH_BLOCKS']='1';R2=Reduced(S,r_d=8.0,M_in=24,n=16,s=1.2,m0=8,log=lambda m:None)
off=np.concatenate([[0],np.cumsum(R.dims)]);off2=np.concatenate([[0],np.cumsum(R2.dims)])
rows,cols,vals=[],[],[]
for j in range(R.n):
    B=R.Q[j].T@R2.Q[j]                          # fine_j x coarse_j
    r_,c_=np.nonzero(np.abs(B)>1e-15);rows.append(off[j]+r_);cols.append(off2[j]+c_);vals.append(B[r_,c_])
rows.append([R.N-1]);cols.append([R2.N-1]);vals.append([1.0])
E=sp.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(R.N,R2.N))
z=rng.standard_normal(R2.N);a=R.red(R2.full(z));b=E@z;print('E check rel %.2e  nnz %d'%(np.linalg.norm(a-b)/np.linalg.norm(a),E.nnz),flush=True)
w=rng.standard_normal(R.N);a=R2.red(R.full(w));b=E.T@w;print('E^T check rel %.2e'%(np.linalg.norm(a-b)/np.linalg.norm(a)),flush=True)
sp.save_npz('/tmp/gam/Jc3/E.npz',E)
