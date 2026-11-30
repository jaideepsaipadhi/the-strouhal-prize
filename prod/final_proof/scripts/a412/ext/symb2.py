import numpy as np
nu=0.04;U=1.0;Om=2*np.pi/16.398;k=1;kap=-k*Om
for hx in [2,1,0.5]:
 hy=0.5; xi=np.linspace(-np.pi/hx,np.pi/hx,4001)[:,None]; et=np.linspace(-np.pi/hy,np.pi/hy,801)[None,:]
 out=[]
 for Up in [1.0,0.95,0.9,0.83]:
  s=1j*k*Om+Up*1j*(xi+kap)+nu*((xi+kap)**2+et**2)
  d1=1j*np.sin(xi*hx)/hx+1j*kap; d2=-4*np.sin(xi*hx/2)**2/hx**2-2*kap*np.sin(xi*hx)/hx-kap**2
  sh=1j*k*Om+Up*d1-nu*(d2-4*np.sin(et*hy/2)**2/hy**2)
  out.append('U=%.2f:%.1f/%.1f'%(Up,np.abs(1/s).max(),np.abs(1/s-1/sh).max()))
 print('hx=%g  '%hx+'  '.join(out))
