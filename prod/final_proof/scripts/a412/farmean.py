import numpy as np
from scipy.interpolate import griddata
d=np.load('/tmp/wres.npz'); xf,yv=d['xf'],d['yv']; fin=np.isfinite(xf)&(xf<2001); r=np.nan_to_num(d['R2/x2'])
for X0 in (100.,200.):
  m=fin&(xf>=X0-5)
  xs=np.arange(X0,2000,1.0); ys=np.arange(-60,60.01,0.5); XX,YY=np.meshgrid(xs,ys,indexing='ij')
  R=griddata(np.c_[xf[m],yv[m]],r[m],(XX,YY),method='linear',fill_value=0)
  dW=np.cumsum(R,axis=0)*1.0        # transported accumulation, U=1
  th=np.linspace(-np.pi,np.pi,73); px=48*np.cos(th); py=48*np.sin(th); dA=1.0*0.5
  ub=[]
  for a,b in zip(px,py):
    DX=a-XX; DY=b-YY; r2=DX**2+DY**2
    ux=(-dW*DY/r2).sum()*dA/(2*np.pi); uy=(dW*DX/r2).sum()*dA/(2*np.pi); ub.append(np.hypot(ux,uy))
  print('cut %g: max |r| %.1e, max |accum dW| %.2e, L2(dW) %.2e ; induced |u| on r=48: max %.2e mean %.2e'%(X0,abs(R).max(),abs(dW).max(),np.sqrt((dW**2).sum()*dA),max(ub),np.mean(ub)))
