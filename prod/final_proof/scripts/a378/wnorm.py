"""874: does a streamwise exponential weight e^{-beta x} tame the transient amplification of I - PJ?
Ratio ||Bv||_w / ||v||_w on the top H1 singular vector v (P alone), density |u|^2 + |omega|^2."""
import os,sys,time; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x'];c_,Om_=gc.unpack_x(x,S);gc.set_phase_ref(S,c_)
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None);K=R.K
c0=np.zeros_like(c_);c0[K]=c_[K];R.build_pc(R.red(gc.pack_x(c0,Om_,S)));yv=R.red(x)
v=np.load('/tmp/gam/z1G_v.npy');Bv=v-R.pc_apply(R.Jv(yv,v))
C=R.C;rq,wq=C.rq,C.wq;M=C.M;th=2*np.pi*np.arange(2*M+1)/(2*M+1);Sy=np.exp(1j*np.outer(th,np.arange(-M,M+1)))
def dens(y):
    c,_=gc.unpack_x(R.full(y),S);ur,ut,z,_=C.fields(c,rq);d=np.zeros((len(th),len(rq)))
    for k in range(2*K+1): d+=np.abs(Sy@ur[k])**2+np.abs(Sy@ut[k])**2+np.abs(Sy@z[k])**2
    return d
dv,dB=dens(v),dens(Bv);X=np.outer(np.cos(th),rq);W=2*np.pi*wq*rq/len(th)
for beta in [-0.02,-0.05,-0.1,-0.2]:
    wt=np.exp(-2*beta*X);n=lambda d:np.sqrt(np.sum(wt*d*W[None,:]))
    print('beta %.2f  ||Bv||_w/||v||_w = %.3e'%(beta,n(dB)/n(dv)),flush=True)
