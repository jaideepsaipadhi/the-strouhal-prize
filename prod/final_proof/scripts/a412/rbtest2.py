# 760b: base residual with the spectral W evaluation
import numpy as np, sys
sys.path.insert(0,'/home/claude/work'); sys.path.insert(0,'.')
from strip import Strip, nu
from scipy.integrate import cumulative_trapezoid
from wsmooth import evaluator
Om=float(np.load('/tmp/R48M176/orbit.npz')['x'][-1]); K=6
for h in (0.25,0.125,0.0625):
  S=Strip(36.,70.,12.,h); ev=evaluator(S.X,S.Yg)
  ph=cumulative_trapezoid(-Om/(1-0.0245*np.sqrt(130.0/S.x)),S.x,initial=0)[:,None]
  w=[ev('Wv')/S.X]+[ev('a%d'%k)*np.exp(1j*k*ph) for k in range(1,K+1)]
  P=ev('phi'); U=[1+np.gradient(P,h,axis=1)]; V=[-np.gradient(P,h,axis=0)]
  for k in range(1,K+1): pk=ev('ps%d'%k)*np.exp(1j*k*ph); U.append(np.gradient(pk,h,axis=1)); V.append(-np.gradient(pk,h,axis=0))
  ws=w[0].copy(); wt=np.zeros_like(ws); Us=U[0].copy(); Vs=V[0].copy()
  for k in range(1,K+1): ws=ws+2*np.real(w[k]); wt=wt+2*np.real(1j*k*Om*w[k]); Us=Us+2*np.real(U[k]); Vs=Vs+2*np.real(V[k])
  fx=Us*ws; fy=Vs*ws; div=np.zeros_like(ws); div[1:-1,1:-1]=(fx[2:,1:-1]-fx[:-2,1:-1])/(2*h)+(fy[1:-1,2:]-fy[1:-1,:-2])/(2*h)
  lap=np.zeros_like(ws); lap[1:-1,1:-1]=(ws[2:,1:-1]+ws[:-2,1:-1]+ws[1:-1,2:]+ws[1:-1,:-2]-4*ws[1:-1,1:-1])/h**2
  mm=(np.hypot(S.X,S.Yg)>48)&(S.X<66)&(abs(S.Yg)<11); n=lambda a: np.linalg.norm(a[mm])/np.linalg.norm(wt[mm])
  print('h=%.4f |wt+div| %.4f |nu lap| %.4f |R_B| %.5f'%(h,n(wt+div),n(nu*lap),n(wt+div-nu*lap)),flush=True)
