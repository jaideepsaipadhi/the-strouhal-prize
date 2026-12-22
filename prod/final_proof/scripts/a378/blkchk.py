import os,sys; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x'];c_,Om_=gc.unpack_x(x,S);gc.set_phase_ref(S,c_)
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None);K=R.K;KR=int(os.environ.get('KR','2'))
c0=np.zeros_like(c_);c0[K]=c_[K];y0=R.red(gc.pack_x(c0,Om_,S));R.build_pc(y0)
A11,A12,A21,A22=R._blk[KR];ii,oo=R.ii,R.oo
v=np.load(os.environ['V0']) if os.environ.get('V0') else None
if v is None:
    rng=np.random.default_rng(1);a,_=gc.unpack_x(R.full(rng.standard_normal(R.N)),S);m=np.zeros(a.shape[0],bool);m[K+KR]=m[K-KR]=True;a[~m]=0;v=R.red(gc.pack_x(a,0.0,S))
a,_=gc.unpack_x(R.full(v),S);nm,n=a.shape[1],a.shape[2]
z=R.Wm.conj().T@a[K+KR].reshape(-1)
jv,_=gc.unpack_x(R.full(R.Jv(y0,v)),S);t=R.Wm.conj().T@jv[K+KR].reshape(-1)
Az=np.empty_like(z);Az[ii]=A11@z[ii]+A12@z[oo];Az[oo]=A21@z[ii]+A22@z[oo]
d=Az-t;print('rel |Az-W^H J v|',np.linalg.norm(d)/np.linalg.norm(t),'|z|',np.linalg.norm(z),'|t|',np.linalg.norm(t),'|Az|',np.linalg.norm(Az),'|A11 zi|',np.linalg.norm(A11@z[ii]),'|A12 zo|',np.linalg.norm(A12@z[oo]))
cd=np.concatenate([np.full(Wj.shape[1],j) for j,Wj in enumerate(R.W)])
for nmz,idx in [('inner',ii),('outer',oo)]:
    e=np.zeros(n);np.add.at(e,cd[idx],np.abs(d[idx])**2);j=np.argsort(-e)[:8];print(nmz,'defect by dof',j,(e[j]/(np.abs(d)**2).sum()).round(3))
import glob,scipy.sparse as sp
dt=[('r','<i4'),('c','<i4'),('v','<c8')];ra=None
Araw=sp.load_npz('/tmp/gam/probe/A11_%02d.npz'%KR)
Az2=Az.copy();Az2[ii]=Araw@z[ii]+A12@z[oo];print('raw A11: rel',np.linalg.norm(Az2-t)/np.linalg.norm(t))
d2=Az2-t;dd=d2[ii];print('inner defect frac',np.linalg.norm(dd)/np.linalg.norm(d2))
np.savez('/tmp/gam/blk%d.npz'%KR,z=z,t=t,ii=ii,oo=oo)
