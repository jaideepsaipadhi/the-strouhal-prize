import numpy as np, os, sys
from strip import Strip, nu
from scipy.interpolate import LinearNDInterpolator
def make(x0=36.,x1=200.,Y=12.,h=0.25,K=6):
  S=Strip(x0,x1,Y,h)
  z=np.load('/home/claude/the-strouhal-prize/prod/final_proof/data/session_1127/W48_1/w.npz',allow_pickle=True)
  xf,ef=z['xf'],z['ef']; ok=np.isfinite(xf)&(xf<3000); pts=np.c_[np.log(xf[ok]),ef[ok]]
  L=np.log(S.X); E=S.Yg/np.sqrt(nu*S.X)
  Om=float(np.load('/tmp/R48M176/orbit.npz')['x'][-1]); S.Om=Om
  from scipy.integrate import cumulative_trapezoid
  xs=S.x; ph=cumulative_trapezoid(-Om/(1-0.0245*np.sqrt(130.0/xs)),xs,initial=0)   # Phi1 from X0=36
  w=[np.nan_to_num(LinearNDInterpolator(pts,z['Wv'][ok])(L,E))/S.X]
  for k in range(1,K+1):
    a=np.nan_to_num(LinearNDInterpolator(pts,z['a%d'%k][ok])(L,E)); w.append(a*np.exp(1j*k*ph)[:,None])
  if os.environ.get('WSMOOTH')=='1':   # 760: spectral evaluation of W on its own elements; harmonic velocities from W's psi_k
    sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412'); from wsmooth import evaluator
    ev=evaluator(S.X,S.Yg); w=[ev('Wv')/S.X]+[ev('a%d'%k)*np.exp(1j*k*ph)[:,None] for k in range(1,K+1)]; S.wb=w
    P=ev('phi'); S.Uk=[1+np.gradient(P,S.h,axis=1)]; S.Vk=[-np.gradient(P,S.h,axis=0)]
    for k in range(1,K+1): pk=ev('ps%d'%k)*np.exp(1j*k*ph)[:,None]; S.Uk.append(np.gradient(pk,S.h,axis=1)); S.Vk.append(-np.gradient(pk,S.h,axis=0))
    return S
  S.wb=w
  # base velocity: free stream + BS of base vorticity (strip only), per harmonic
  ipp=LinearNDInterpolator(pts,z['phi'][ok]); P=np.nan_to_num(ipp(L,E)); Py=np.gradient(P,S.h,axis=1); Px=np.gradient(P,S.h,axis=0)
  S.Uk=[1+Py]; S.Vk=[-Px]   # mean velocity from W's mean stream function (validated vs gal at x=47 to 0.5%)
  for k in range(1,K+1):
    ur,vr=S.bs(w[k].real); ui,vi=S.bs(w[k].imag); S.Uk.append(ur+1j*ui); S.Vk.append(vr+1j*vi)
  return S
if __name__=='__main__':
  S=make(x1=120.)
  i=np.argmin(abs(S.x-47)); j=np.argmin(abs(S.y))
  print('strip mean U at x=47 y=0,2,4,6:',np.round(S.Uk[0][i,[j,j+8,j+16,j+24]],4))
  print('|omega_1| max over strip at x=47, 80, 110:',[round(float(abs(S.wb[1][np.argmin(abs(S.x-xx))]).max()),4) for xx in (47,80,110)])
