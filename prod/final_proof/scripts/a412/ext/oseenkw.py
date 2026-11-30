import numpy as np
from scipy.special import kve
nu=0.04; U=1.0; lam=U/(2*nu); Om=2*np.pi/16.398
def wn(k,eta):
  mu=np.sqrt(lam**2+1j*k*Om/nu+0j); eps=mu.real-lam
  rmax=40/(eps+eta); r=np.geomspace(1e-5,rmax,6000); th=np.linspace(-np.pi,np.pi,2049)[:-1]; dth=th[1]-th[0]
  R,TH=np.meshgrid(r,th,indexing='ij'); z=mu*R
  ex=np.exp((lam-eta)*R*np.cos(TH)-z.real)
  E=ex*np.abs(kve(0,z))/(2*np.pi*nu); K1=kve(1,z)
  G=ex*np.sqrt(np.abs(lam*kve(0,z)-mu*K1*np.cos(TH))**2+np.abs(mu*K1*np.sin(TH))**2)/(2*np.pi*nu)
  w=np.gradient(r)[:,None]*R*dth; return eps,np.sum(E*w),np.sum(G*w)
for eta in (0.01,0.02,0.03):
  for k in (0,1,2,3,4):
    eps,L1,G1=wn(k,eta); print('eta %.2f k=%d  ||e^{-eta x}E_k||_L1=%.2f (1/(eps+eta)=%.2f)  grad: %.2f'%(eta,k,L1,1/(eps+eta),G1))
