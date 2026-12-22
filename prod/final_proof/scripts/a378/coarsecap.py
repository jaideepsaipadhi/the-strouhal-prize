"""866: do the slow (near-zero / Re<0) Ritz directions of A*J live in a coarse reduced space?"""
import os,sys; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np
S='6,10,176,10,G8:2:24:3,Z8.0:96'
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None)
H=np.load('/tmp/gam/arnJ.npz')['H'];m=H.shape[1];ev,Y=np.linalg.eig(H[:m,:m]);V=np.load('/tmp/gam/arnJ_V.npy')[:m].astype(float)
o=np.argsort(abs(ev));slow=[i for i in o if abs(ev[i])<0.55 or ev[i].real<0.05][:10];fast=o[-3:]
Xs=[R.full(np.real(V.T@Y[:,i])) for i in slow]+[R.full(np.imag(V.T@Y[:,i])) for i in slow if abs(ev[i].imag)>1e-9]
Xf=[R.full(np.real(V.T@Y[:,i])) for i in fast]
K=10
def kprof(xf):
    a,_=gc.unpack_x(xf,S);e=np.array([np.linalg.norm(a[K+k])**2+(np.linalg.norm(a[K-k])**2 if k else 0) for k in range(K+1)]);return e/e.sum()
print('slow ev',np.round(ev[slow],3))
print('harmonic energy of slow modes (mean):',np.round(np.mean([kprof(z) for z in Xs],0),3),flush=True)
del R
for (mi,nh,m0) in [tuple(int(t) for t in s.split(':')) for s in os.environ['CF'].split(',')]:
    R2=Reduced(S,r_d=8.0,M_in=mi,n=nh,s=1.2,m0=m0,log=lambda m:None)
    ls=[np.linalg.norm(R2.full(R2.red(z))-z)/np.linalg.norm(z) for z in Xs];lf=[np.linalg.norm(R2.full(R2.red(z))-z)/np.linalg.norm(z) for z in Xf]
    print('per-mode loss',np.round(ls,2));print('coarse M_in %d n %d m0 %d  N %d  slow-mode loss med %.2f max %.2f | fast-mode loss %.2f'%(mi,nh,m0,R2.N,np.median(ls),max(ls),np.median(lf)),flush=True);del R2
