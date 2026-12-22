import os,sys; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x'];c_,Om_=gc.unpack_x(x,S);gc.set_phase_ref(S,c_)
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None);K=R.K
v=np.load('/tmp/gam/pw2_v_k0.npy');print('|v|',np.linalg.norm(v),'v[-1]',v[-1])
a,w=gc.unpack_x(R.full(v),S);print('per-k |c|',[float('%.2e'%np.linalg.norm(a[K+k])) for k in range(-K,K+1)])
