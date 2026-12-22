import os,sys,glob; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN',RED_ORTH_BLOCKS='1'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np,scipy.sparse as sp,gal_jac as gj,gal_fourier as gf,h1gram
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x'];c_,_=gc.unpack_x(x,S);gc.set_phase_ref(S,c_)
R2=Reduced(S,r_d=8.0,M_in=24,n=16,s=1.2,m0=8,log=lambda m:None);y2=R2.red(x);H2=h1gram.H1Gram(R2)
cidx=np.load('/tmp/gam/Jc3/cidx.npy');nc=len(cidx)
dt=[('r','<i4'),('c','<i4'),('v','<f8')];a=np.concatenate([np.fromfile(f,dtype=dt) for f in glob.glob('/tmp/gam/JcG/p*.bin')])
A=sp.coo_matrix((a['v'],(a['r'],a['c'])),shape=(nc+1,nc+1)).tolil()
e=np.zeros(R2.N);e[-1]=1;xf_=gj.jac_action(R2.full(y2),R2.full(e),S);X=gf.pack(R2.C.zone.unpack(np.asarray(xf_[:-1],float)),-1);col=R2._proj(H2.Gx(X),xf_[-1])
A[:nc,nc]=col[cidx][:,None];A[nc,nc]=col[-1]
J3=sp.load_npz('/tmp/gam/Jc3/Jc.npz').tocsr();A[nc,:nc]=J3[nc,:nc]
sp.save_npz('/tmp/gam/JcG/Jc.npz',A.tocsc());print('JcG assembled',A.nnz,flush=True)
