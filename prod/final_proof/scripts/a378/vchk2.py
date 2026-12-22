import os,sys; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x'];c_,Om_=gc.unpack_x(x,S);gc.set_phase_ref(S,c_)
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None);K=R.K
v=np.load('/tmp/gam/pwc_v.npy');a,w=gc.unpack_x(R.full(v),S);print('per-k |c| of v',[float('%.2e'%np.linalg.norm(a[K+k])) for k in range(0,4)])
A=a[K];E=np.abs(A)**2;e=E.sum(0);i=np.argsort(-e)[:8];print('k0 dofs',i,(e[i]/e.sum()).round(3))
em=E.sum(1);M=(len(em)-1)//2;ms=np.arange(-M,M+1);print('k0 m-dist',[round(em[(abs(ms)>=lo)&(abs(ms)<hi)].sum()/em.sum(),3) for lo,hi in [(0,1),(1,4),(4,16),(16,96),(96,999)]])
d=np.abs(c_[K+1]).ravel();dt=np.abs(a[K+1]).ravel();print('k1 overlap with dtheta orbit:',abs(np.vdot(a[K+1].ravel(),1j*c_[K+1].ravel()))/np.linalg.norm(a[K+1])/np.linalg.norm(c_[K+1]))
