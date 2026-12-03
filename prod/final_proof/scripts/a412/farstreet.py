import numpy as np
from scipy.interpolate import griddata
d=np.load('/tmp/wres.npz'); xf,yv,Phi1=d['xf'],d['yv'],d['Phi1']; fin=np.isfinite(xf)&(xf<2001)
for X0 in (100.,200.):
  m=fin&(xf>=X0-5); xs=np.arange(X0,2000,1.0); ys=np.arange(-60,60.01,0.5); XX,YY=np.meshgrid(xs,ys,indexing='ij'); dA=0.5
  P=griddata(np.c_[xf[m],yv[m]],np.nan_to_num(Phi1[m]),(XX,YY),method='linear',fill_value=0)
  th=np.linspace(-np.pi,np.pi,73); px=48*np.cos(th); py=48*np.sin(th)
  for k in (1,2):
    a=np.nan_to_num(d['a%d'%k][m]); A=griddata(np.c_[xf[m],yv[m]],a.real,(XX,YY),method='linear',fill_value=0)+1j*griddata(np.c_[xf[m],yv[m]],a.imag,(XX,YY),method='linear',fill_value=0)
    E=np.cumsum(A,axis=0)*1.0*np.exp(1j*k*P)      # accumulated error, phase restored
    ub=[]
    for p,q in zip(px,py):
      DX=p-XX; DY=q-YY; r2=DX**2+DY**2
      ub.append(np.hypot(abs((-E*DY/r2).sum()),abs((E*DX/r2).sum()))*dA/(2*np.pi))
    print('cut %g k=%d: max accum %.2e  induced u on r=48 max %.2e'%(X0,k,abs(E).max(),max(ub)))
