import os,sys; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN',RED_ORTH_BLOCKS='1'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np
S='6,10,176,10,G8:2:24:3,Z8.0:96'
R2=Reduced(S,r_d=8.0,M_in=24,n=16,s=1.2,m0=8,log=lambda m:None)
cd=np.concatenate([np.full(d,j) for j,d in enumerate(R2.dims)]);cidx=np.load('/tmp/gam/Jc3/cidx.npy');np.save('/tmp/gam/Jc3/cdof.npy',cd[cidx])
print('trace_idx',R2.C.basis.trace_idx,'coarse cols at trace dofs',np.isin(cd[cidx],R2.C.basis.trace_idx).sum())
