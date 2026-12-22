"""874: does a streamwise exponential weight e^{-beta x} tame the transient amplification of I - PJ?
Ratio ||Bv||_w / ||v||_w on the top H1 singular vector v (P alone), density |u|^2 + |omega|^2."""
import os,sys,time; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x'];c_,Om_=gc.unpack_x(x,S);gc.set_phase_ref(S,c_)
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None);K=R.K
c0=np.zeros_like(c_);c0[K]=c_[K];R.build_pc(R.red(gc.pack_x(c0,Om_,S)));yv=R.red(x)
import h1gram;HG=h1gram.H1Gram(R);y0=R.red(gc.pack_x(c0,Om_,S))
def restrict(v):
    a,w=gc.unpack_x(R.full(v),S);m=np.zeros(a.shape[0],bool);m[K+1]=m[K-1]=True;a[~m]=0;return R.red(gc.pack_x(a,0.0,S))
B=lambda v:restrict(v-R.pc_apply(R.Jv(y0,v)))
BT=lambda w:restrict(w-redT.JredT(R,R.full(y0),redT.pcT(R,w),S))
import redT
v=restrict(np.load('/tmp/gam/z1G_v.npy'));v/=np.sqrt(v@HG.G_red(v));t=time.time()
for it in range(4):
    bv=B(v);Gbv=HG.G_red(bv);print('J0 k=1 power %d  ratio %.4e  %.0fs'%(it,np.sqrt(bv@Gbv),time.time()-t),flush=True)
    w,_=HG.solve(restrict(BT(Gbv)),tol=1e-6);v=restrict(w);v/=np.sqrt(v@HG.G_red(v))
np.save('/tmp/gam/z1G_v_newP.npy',v)
