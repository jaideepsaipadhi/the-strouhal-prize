"""bound210.py -- doc 210 Lemma 210 table: y <= y_S + t(k)(Uinf N1c + g N0c), x <= x_S + t(k)(Uinf N1e + g N0e). FLOAT (IND).
Inputs from frozen210.py (hx=1e-3, m0Z = pipeline zero-flux gauge dominant mode; m>=1 smaller, checked m<=6)."""
import numpy as np
from scipy.optimize import brentq
nu=2/65; Om=0.4365431628; U=1.2355
K=[120,150,200,300,480,960,1920,7680,30720]
yS=[4.7926e-02,4.5331e-02,4.2189e-02,3.8126e-02,3.3899e-02,2.8498e-02,2.3946e-02,1.6846e-02,1.1976e-02]
N1c=[1.9538,2.0618,2.2094,2.4342,2.7201,3.1941,3.7304,4.9476,6.0625]
N1e=[7.5447,7.9645,8.5376,9.4093,10.518,12.355,14.433,19.147,23.465]
N0c,N0e=1.6184,3.3329
def t(k,g):
    f=lambda s: Om*k*s-1-g*s-U*np.sqrt(s*(1+g*s)/nu); return brentq(f,1e-9,10)
for g in (8.0,5.66):
    print(f"g={g}")
    for k,a,b,c in zip(K,yS,N1c,N1e):
        tt=t(k,g); y=a+tt*(U*b+g*N0c); x=tt*(U*c+g*N0e)
        print(f" k={k:6d} t={tt:.4e} y<={y:.4f} (rem {y-a:.4f}) x<={x:.4f}  xy={x*y:.4f}")
