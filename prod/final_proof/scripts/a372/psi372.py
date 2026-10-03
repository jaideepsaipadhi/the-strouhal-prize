import numpy as np, scipy.special as sp
from numpy.polynomial.hermite_e import hermevander
nu=2/65; th=np.linspace(-np.pi,np.pi,8192,endpoint=False)
def F(m0): return np.array([np.ones_like(th)]+[f(q*th) for q in range(1,m0+1) for f in (np.cos,np.sin)]).T
def H(z,n): V=hermevander(z,n-1)*np.exp(-z**2/4)[:,None]; return V/np.linalg.norm(V,axis=0)
def fit(B,f): c,*_=np.linalg.lstsq(B,f,rcond=None); return np.abs(B@c-f).max()/np.abs(f).max()
for r in (60,150,300):
    z=2*np.sqrt(r)*np.sin(th/2)/np.sqrt(nu)
    step=th-np.pi*sp.erf(z/2)               # Oseenlet wake stream-function profile (periodic)
    f=step+0.3*np.cos(th)+0.2*np.sin(th)/1+0.05*np.exp(-z**2/4)*z
    col=step[:,None]/np.linalg.norm(step)
    print(r, "F8+H20:",f"{fit(np.hstack([F(8),H(z,20)]),f):.0e}", " +step column:",f"{fit(np.hstack([F(8),H(z,20),col]),f):.0e}",
          " Fourier M400:",f"{fit(F(400),f):.0e}")
