import numpy as np
from scipy.interpolate import LinearNDInterpolator
from scipy.integrate import cumulative_trapezoid
z=np.load('/home/claude/the-strouhal-prize/prod/final_proof/data/session_1127/W48_1/w.npz',allow_pickle=True)
xf,ef=z['xf'],z['ef']; ok=np.isfinite(xf)&(xf<3000); pts=np.c_[np.log(xf[ok]),ef[ok]]; nu=0.04
Om=float(np.load('/tmp/R48M176/orbit.npz')['x'][-1]); RO=48; MM=8
print('W x range',xf[ok].min(),xf[ok].max(),' eta range',ef[ok].min(),ef[ok].max())
def dwdt(X,Y,K=6):
  L=np.log(X); E=Y/np.sqrt(nu*X); xs=np.unique(X[:,0]); out=np.zeros_like(X)
  ph=cumulative_trapezoid(-Om/(1-0.0245*np.sqrt(130.0/xs)),xs,initial=0); ph=ph+PH0(xs[0])
  for k in range(1,K+1):
    a=np.nan_to_num(LinearNDInterpolator(pts,z['a%d'%k][ok])(L,E)); out+=2*np.real(1j*k*Om*a*np.exp(1j*k*ph)[:,None])
  return out
def PH0(x0): return cumulative_trapezoid(-Om/(1-0.0245*np.sqrt(130.0/np.linspace(36,x0,2000))),np.linspace(36,x0,2000),initial=0)[-1] if x0>36 else 0.0
def psiR(X,Y,Z,dA):
  r=np.hypot(X,Y); th=np.arctan2(Y,X); m=np.arange(1,MM+1)[:,None]; s=r.ravel()>RO
  return ((RO/r.ravel()[s])**m*np.exp(-1j*m*th.ravel()[s])/(2*m)*Z.ravel()[s]).sum(1)*dA/(2*np.pi)
res={}
for name,(x0,x1,hx,Yw,hy) in {'strip 36-200 |y|<12':(36,200,0.25,12,0.25),'36-200 |y|<40':(36,200,0.5,40,0.25),'200-3000 |y|<4sqrt(nu x)*?':(200,2990,2.0,60,0.5)}.items():
  xs=np.arange(x0+hx/2,x1,hx); ys=np.arange(-Yw+hy/2,Yw,hy); X,Y=np.meshgrid(xs,ys,indexing='ij'); Z=dwdt(X,Y); res[name]=psiR(X,Y,Z,hx*hy)
  print(name,np.round(res[name][:5],5),flush=True)
