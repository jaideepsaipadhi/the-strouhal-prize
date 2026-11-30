import numpy as np
nu=0.04;U=1.0;Om=2*np.pi/16.398
for k in [1,2]:
 kap=-k*Om
 for hx,hy in [(4,.75),(2,.75),(2,.5),(1,.25)]:
  xi=np.linspace(-np.pi/hx,np.pi/hx,4001)[:,None]; et=np.linspace(-np.pi/hy,np.pi/hy,2001)[None,:]
  s=1j*k*Om+U*1j*(xi+kap)+nu*((xi+kap)**2+et**2)
  d1=1j*np.sin(xi*hx)/hx+1j*kap; d2=-4*np.sin(xi*hx/2)**2/hx**2-2*kap*np.sin(xi*hx)/hx-kap**2
  sh=1j*k*Om+U*d1-nu*(d2-4*np.sin(et*hy/2)**2/hy**2)
  e=np.abs(1/s-1/sh); print('k=%d hx=%g hy=%g  max|1/s|=%.1f max|1/sh|=%.1f  sup|diff|=%.2f'%(k,hx,hy,np.abs(1/s).max(),np.abs(1/sh).max(),e.max()))
