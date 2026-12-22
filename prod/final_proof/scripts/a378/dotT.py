import os,sys; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np,redT
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x'];c_,Om_=gc.unpack_x(x,S);gc.set_phase_ref(S,c_)
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None);c0=np.zeros_like(c_);K=R.K;c0[K]=c_[K];R.build_pc(R.red(gc.pack_x(c0,Om_,S)))
rng=np.random.default_rng(1);u=rng.standard_normal(R.N);v=rng.standard_normal(R.N)
a=v@R.pc_apply(u);b=redT.pcT(R,v)@u;print('PC dot test %.10e %.10e rel %.2e'%(a,b,abs(a-b)/abs(a)),flush=True)
yv=R.red(x);a=v@R.Jv(yv,u);b=redT.JredT(R,R.full(yv),v,S)@u;print('J dot test %.10e %.10e rel %.2e'%(a,b,abs(a-b)/abs(a)),flush=True)
