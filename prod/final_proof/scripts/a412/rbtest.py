# 759: which ingredient of the strip-model base drives the 2-4 % residual? variants of stripbase.make
import numpy as np, sys, os
sys.path.insert(0,'/home/claude/work'); from strip import Strip, nu
from scipy.interpolate import LinearNDInterpolator
from scipy.integrate import cumulative_trapezoid
z=np.load('/home/claude/the-strouhal-prize/prod/final_proof/data/session_1127/W48_1/w.npz',allow_pickle=True)
xf,ef=z['xf'],z['ef']; ok=np.isfinite(xf)&(xf<3000); pts=np.c_[np.log(xf[ok]),ef[ok]]
Om=float(np.load('/tmp/R48M176/orbit.npz')['x'][-1])
def build(h,velsrc,phsrc,K=6):
  S=Strip(36.,70.,12.,h); L=np.log(S.X); E=S.Yg/np.sqrt(nu*S.X); I=lambda key: np.nan_to_num(LinearNDInterpolator(pts,z[key][ok])(L,E))
  if phsrc=='fit': ph=cumulative_trapezoid(-Om/(1-0.0245*np.sqrt(130.0/S.x)),S.x,initial=0)[:,None]*np.ones_like(S.X)
  else: ph=I('Phi1'); ph=ph-ph[0:1,:]*0
  w=[I('Wv')/S.X]+[I('a%d'%k)*np.exp(1j*k*ph) for k in range(1,K+1)]
  P=I('phi'); U=[1+np.gradient(P,h,axis=1)]; V=[-np.gradient(P,h,axis=0)]
  for k in range(1,K+1):
    if velsrc=='bs':
      ur,vr=S.bs(w[k].real); ui,vi=S.bs(w[k].imag); U.append(ur+1j*ui); V.append(vr+1j*vi)
    else:
      pk=I('ps%d'%k)*np.exp(1j*k*ph); U.append(np.gradient(pk,h,axis=1)); V.append(-np.gradient(pk,h,axis=0))
  return S,w,U,V
def resid(S,w,U,V):
  h=S.h; ws=w[0].copy(); wt=np.zeros_like(ws); Us=U[0].copy(); Vs=V[0].copy()
  for k in range(1,len(w)): ws=ws+2*np.real(w[k]); wt=wt+2*np.real(1j*k*Om*w[k]); Us=Us+2*np.real(U[k]); Vs=Vs+2*np.real(V[k])
  fx=Us*ws; fy=Vs*ws; div=np.zeros_like(ws); div[1:-1,1:-1]=(fx[2:,1:-1]-fx[:-2,1:-1])/(2*h)+(fy[1:-1,2:]-fy[1:-1,:-2])/(2*h)
  lap=np.zeros_like(ws); lap[1:-1,1:-1]=(ws[2:,1:-1]+ws[:-2,1:-1]+ws[1:-1,2:]+ws[1:-1,:-2]-4*ws[1:-1,1:-1])/h**2
  Rb=wt+div-nu*lap; mm=(np.hypot(S.X,S.Yg)>48)&(S.X<66)&(abs(S.Yg)<11); return np.linalg.norm(Rb[mm])/np.linalg.norm(wt[mm])
for args in [('bs','fit'),('ps','fit'),('ps','W'),('bs','W')]:
  S,w,U,V=build(0.25,*args); print('vel=%s phase=%s: |R_B|/|w_t| = %.4f'%(*args,resid(S,w,U,V)),flush=True)
