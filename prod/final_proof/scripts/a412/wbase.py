# 563: reconstruct W's base fields (mean vorticity, street harmonics) on physical (x,y) and check against gal on the overlap 36<x<48
import numpy as np, os, sys
from scipy.interpolate import LinearNDInterpolator
z=np.load('/home/claude/the-strouhal-prize/prod/final_proof/data/session_1127/W48_1/w.npz',allow_pickle=True); nu=0.04
xf,ef=z['xf'],z['ef']; ok=np.isfinite(xf)&(xf<3000)
pts=np.c_[np.log(xf[ok]),ef[ok]]
iW=LinearNDInterpolator(pts,z['Wv'][ok]); ia={k:LinearNDInterpolator(pts,z['a%d'%k][ok]) for k in range(1,7)}
def wmean(x,y): return iW(np.log(x),y/np.sqrt(nu*x))/x
# gal mean vorticity on the same points
here='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412'; sys.path.insert(0,here)
os.environ.update(GAL_R='48',ORB='/tmp/R48M176/orbit.npz',SIZE='6,10,176,10,G8:2:24:3,Z8.0:96',GAL_BC_G='/tmp/g48_M176.npz')
g={'__file__':os.path.join(here,'w_s1.py')}; exec(open(os.path.join(here,'w_s1.py')).read().split('F = sample_chunked')[0],g)
core,c_,mv,KG=g['core'],g['c'],g['mv'],g['K']
for x in (40.,44.,47.):
  ys=np.linspace(-6,6,13); r=np.hypot(x,ys); th=np.arctan2(ys,x)
  vals=[]
  for ri,ti in zip(r,th):
    ps=[np.tensordot(c_,core.basis.eval(np.array([ri]),dd),axes=([2],[1])) for dd in range(4)]
    ur,ut,zz,z1=core._derive(ps,np.array([ri])); vals.append(np.real((zz[KG,:,0]*np.exp(1j*mv*ti)).sum()))
  W=wmean(np.full_like(ys,x),ys)
  print('x=%g gal mean omega:'%x,np.round(vals,4)); print('      W mean omega:',np.round(W,4))
from scipy.integrate import quad
Om=float(np.load('/tmp/R48M176/orbit.npz')['x'][-1]); X0=36.0; UC0=float(os.environ.get('UC0','0.0245'))
eph=lambda x: np.exp(1j*quad(lambda s: -Om/(1-UC0*np.sqrt(130.0/s)),X0,x)[0])
for x in (40.,47.):
  ys=np.linspace(-6,6,7); r=np.hypot(x,ys); th=np.arctan2(ys,x); gv=[]
  for ri,ti in zip(r,th):
    ps=[np.tensordot(c_,core.basis.eval(np.array([ri]),dd),axes=([2],[1])) for dd in range(4)]
    ur,ut,zz,z1=core._derive(ps,np.array([ri])); gv.append((zz[KG+1,:,0]*np.exp(1j*mv*ti)).sum())
  wk=ia[1](np.log(x),ys/np.sqrt(nu*x))*eph(x)
  print('x=%g k=1 gal:'%x,np.round(np.array(gv),4)); print('     W a1*eph:',np.round(wk,4)); print('     W a1*eph/x:',np.round(wk/x,4))
