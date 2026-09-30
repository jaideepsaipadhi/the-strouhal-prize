import numpy as np
from scipy.optimize import brentq
nu=2/65
K=np.array([120,150,200,300,480,960]);yS=np.array([4.7926e-02,4.5331e-02,4.2189e-02,3.8126e-02,3.3899e-02,2.8498e-02])
N1c=np.array([1.9538,2.0618,2.2094,2.4342,2.7201,3.1941]);N1e=np.array([7.5447,7.9645,8.5376,9.4093,10.518,12.355])
N0c,N0e=1.6184,3.3329
def t(k,g,U,Om): return brentq(lambda s: Om*k*s-1-g*s-U*np.sqrt(s*(1+g*s)/nu),1e-9,10)
for (lab,g,U,Om,fy) in [("doc g8",8,1.2355,0.4365432,1),("cert gf",8.2634,1.3895,0.4355,1),("cert gf 0F",8.2634,1.3895,0.4355,5.3)]:
  print(lab)
  for kk in np.arange(120,241,10):
    a=np.interp(kk,K,yS)*fy; b=np.interp(kk,K,N1c); c=np.interp(kk,K,N1e); tt=t(kk,g,U,Om)
    y=a+tt*(U*b+g*N0c); x=tt*(U*c+g*N0e); print(f" k={kk} t={tt:.4f} y={y:.3f} x={x:.3f} xy={x*y:.3f}")
