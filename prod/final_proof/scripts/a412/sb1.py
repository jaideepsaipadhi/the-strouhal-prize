import os,sys,json,numpy as np
d=np.load('/tmp/R48M176_seed.npz',allow_pickle=True); meta=json.loads(str(d['meta']))
for k_,v in meta['env'].items(): os.environ[k_]=v
os.environ['GAL_BC_G']='/tmp/g48_M176.npz'; sys.path.insert(0,'.'); import gal_jac as gj
C,c,Om=gj._ctx(d['x'],meta['size_spec']); K,M=C.K,C.M
x=np.arange(12,48.01,1.0); y=np.arange(-6,6.01,0.5); X,Y=np.meshgrid(x,y,indexing='ij'); R=np.hypot(X,Y); T=np.arctan2(Y,X)
rr=np.unique(np.round(R.ravel(),6)); ur,ut,z,_=C.fields(c,rr)            # (2K+1, 2M+1, nr)
br,bt,bz,_=C.bg_fields(rr)
mv=np.arange(-M,M+1); idx=np.searchsorted(rr,np.round(R.ravel(),6))
ph=np.exp(1j*mv[:,None]*T.ravel()[None,:])
F={}
for name,f,bg in (('ur',ur,br),('ut',ut,bt),('z',z,bz)):
  vals=np.einsum('kmp,mp->kp',f[:,:,idx],ph)            # harmonic k field at points
  vals=vals+np.einsum('kmp,mp->kp',bg[:,:,idx],ph)
  F[name]=vals.reshape(2*K+1,*X.shape)
u=F['ur']*np.cos(T)-F['ut']*np.sin(T); v=F['ur']*np.sin(T)+F['ut']*np.cos(T)
np.savez('/tmp/strip_gal_base.npz',x=x,y=y,u=u,v=v,z=F['z'],Om=Om,K=K)
print('mean u on axis x=12,24,47:',np.round(u[K].real[[0,12,35],12],3),' |u_1| max %.3f |u_2| %.3f |u_3| %.3f'%(abs(u[K+1]).max(),abs(u[K+2]).max(),abs(u[K+3]).max()))
