import os,sys; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import h1gram
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x'];c_,Om_=gc.unpack_x(x,S);gc.set_phase_ref(S,c_)
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None);K=R.K
c0=np.zeros_like(c_);c0[K]=c_[K];y0=R.red(gc.pack_x(c0,Om_,S));R.build_pc(y0);HG=h1gram.H1Gram(R)
h1=lambda u:np.sqrt(abs(u@HG.G_red(u)))
def rk(u,k_):
    a,w=gc.unpack_x(R.full(u),S);m=np.zeros(a.shape[0],bool);m[K+k_]=m[K-k_]=True;a[~m]=0;return R.red(gc.pack_x(a,0.0,S))
print("RK",R.K,flush=True);KR=int(os.environ["KR"]);u=rk(np.random.default_rng(0).standard_normal(R.N),KR);u/=h1(u);print(os.environ.get('TAG'),'%.3e'%h1(rk(u-R.pc_apply(R.Jv(y0,u)),KR)),flush=True)
