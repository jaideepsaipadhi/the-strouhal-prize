# 621: L1 norms of the time-harmonic Oseen fundamental solution E_k and grad E_k (2D), U=1, nu=0.04, Omega=2pi/16.398
import numpy as np
from scipy.special import kve
nu=0.04; U=1.0; lam=U/(2*nu); Om=2*np.pi/16.398
def norms(k):
  mu=np.sqrt(lam**2+1j*k*Om/nu+0j); eps=mu.real-lam
  rmax=40/eps if eps>0 else 4000; nr=6000
  r=np.geomspace(1e-5,rmax,nr); th=np.linspace(-np.pi,np.pi,2049)[:-1]; dth=th[1]-th[0]
  R,TH=np.meshgrid(r,th,indexing='ij'); z=mu*R
  # E = (1/2 pi nu) e^{lam x} K0(mu r); K0(z)=kve(0,z) e^{-z}
  ex=np.exp(lam*R*np.cos(TH)-z.real)*np.exp(-1j*z.imag)
  E=ex*kve(0,z)/(2*np.pi*nu)
  # grad: d/dr K0 = -mu K1 ; d/dx e^{lam x}=lam ; components: dE/dx = e^{lam x}(lam K0 - mu K1 cos th), dE/dy = -e^{lam x} mu K1 sin th
  K1=kve(1,z); Ex=ex*(lam*kve(0,z)-mu*K1*np.cos(TH))/(2*np.pi*nu); Ey=ex*(-mu*K1*np.sin(TH))/(2*np.pi*nu)
  w=np.gradient(r)[:,None]*R*dth
  L1=np.sum(np.abs(E)*w); G1=np.sum(np.sqrt(abs(Ex)**2+abs(Ey)**2)*w)
  return eps,L1,G1
for k in (1,2,3,4,6,8):
  eps,L1,G1=norms(k); print('k=%d  eps_k=%.5f (decay length %.0f)  ||E_k||_L1=%.3f   ||grad E_k||_L1=%.3f'%(k,eps,1/eps,L1,G1))
