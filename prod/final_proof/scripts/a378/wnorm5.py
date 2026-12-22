"""874: does a streamwise exponential weight e^{-beta x} tame the transient amplification of I - PJ?
Ratio ||Bv||_w / ||v||_w on the top H1 singular vector v (P alone), density |u|^2 + |omega|^2."""
import os,sys,time; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x'];c_,Om_=gc.unpack_x(x,S);gc.set_phase_ref(S,c_)
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None);K=R.K
c0=np.zeros_like(c_);c0[K]=c_[K];R.build_pc(R.red(gc.pack_x(c0,Om_,S)));yv=R.red(x)
v=np.load('/tmp/gam/z1G_v_newP.npy');Bv=v-R.pc_apply(R.Jv(yv,v))
y0=R.red(gc.pack_x(c0,Om_,S));Bv0=v-R.pc_apply(R.Jv(y0,v))
gc.PHASE_REF.clear() if hasattr(gc.PHASE_REF,'clear') else None
C=R.C;rq,wq=C.rq,C.wq;M=C.M;th=2*np.pi*np.arange(2*M+1)/(2*M+1);Sy=np.exp(1j*np.outer(th,np.arange(-M,M+1)))
def dens(y):
    c,_=gc.unpack_x(R.full(y),S);ur,ut,z,_=C.fields(c,rq);d=np.zeros((len(th),len(rq)))
    for k in range(2*K+1): d+=np.abs(Sy@ur[k])**2+np.abs(Sy@ut[k])**2+np.abs(Sy@z[k])**2
    return d
dv,dB,dB0=dens(v),dens(Bv),dens(Bv0);X=np.outer(np.cos(th),rq);W=2*np.pi*wq*rq/len(th)
for beta in [0]:
    wt=np.exp(-2*beta*X);n=lambda d:np.sqrt(np.sum(wt*d*W[None,:]))
    print('true J: %.3e   J0 (mean only): %.3e'%(n(dB)/n(dv),n(dB0)/n(dv)),flush=True)
    rr=rq;print('Bv0 energy by r-band',[round(float((dB0[:,(rr>=a)&(rr<b)]*W[None,(rr>=a)&(rr<b)]).sum()/(dB0*W[None,:]).sum()),3) for a,b in [(1,2),(2,4),(4,8),(8,16),(16,48)]],flush=True)
    c5,_=gc.unpack_x(R.full(v),S);mm5=np.sum(np.abs(c5)**2,axis=(0,2));Mh=(len(mm5)-1)//2;print('v |m| bands',[round(float((mm5[Mh+a:Mh+b].sum()+mm5[Mh-b+1:Mh-a+1].sum())/mm5.sum()),3) for a,b in [(0,3),(3,10),(10,40),(40,100),(100,177)]]);d5=np.sum(np.abs(c5)**2,axis=(0,1));print('v top dofs',np.argsort(-d5)[:8])
    print('v energy by r-band',[round(float((dv[:,(rr>=a)&(rr<b)]*W[None,(rr>=a)&(rr<b)]).sum()/(dv*W[None,:]).sum()),3) for a,b in [(1,2),(2,4),(4,8),(8,16),(16,48)]],flush=True)
