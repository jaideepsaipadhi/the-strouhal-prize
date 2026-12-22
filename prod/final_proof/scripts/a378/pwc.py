"""874: does a streamwise exponential weight e^{-beta x} tame the transient amplification of I - PJ?
Ratio ||Bv||_w / ||v||_w on the top H1 singular vector v (P alone), density |u|^2 + |omega|^2."""
import os,sys,time; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x'];c_,Om_=gc.unpack_x(x,S);gc.set_phase_ref(S,c_)
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=print);K=R.K
c0=np.zeros_like(c_);c0[K]=c_[K];R.build_pc(R.red(gc.pack_x(c0,Om_,S)));yv=R.red(x)
import h1gram;HG=h1gram.H1Gram(R);y0=R.red(gc.pack_x(c0,Om_,S))
KR=int(os.environ.get("KR","2"))
def restrict(v):
    a,w=gc.unpack_x(R.full(v),S);m=np.zeros(a.shape[0],bool);m[K]=m[K+1]=m[K-1]=m[K+2]=m[K-2]=True;a[~m]=0;return R.red(gc.pack_x(a,0.0,S))
B=lambda v:restrict(v-R.pc_apply(R.Jv(yv,v)))
BT=lambda w:restrict(w-redT.JredT(R,R.full(yv),redT.pcT(R,w),S))
import redT
KR=int(os.environ.get('KR','2'));v=restrict(np.load(os.environ['V0']) if os.environ.get('V0') else np.random.default_rng(0).standard_normal(R.N));v/=np.sqrt(v@HG.G_red(v));t=time.time()
for it in range(4):
    bv=B(v);Gbv=HG.G_red(bv);print('J(true) k<=2 [%d] power %d ratio %.4e  %.0fs'%(KR,it,np.sqrt(bv@Gbv),time.time()-t),flush=True)
    w,_=HG.solve(restrict(BT(Gbv)),tol=1e-6);v=restrict(w);v/=np.sqrt(v@HG.G_red(v))
np.save('/tmp/gam/pwc_v.npy',v)
