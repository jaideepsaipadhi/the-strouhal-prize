# mid_k0gradcirc_: evaluates the closed-form tail bound B(zeta) of mid_k0gradcirc_LEMMA.md (float, seconds)
# plus a float spot-check against the exact weighted Hessian (reusing the formula of mid_k0gradfix_grid.py)
import numpy as np
from scipy.special import k0e,k1e
a=12.5; A=np.sqrt(np.pi/2); P=a**1.5/np.pi*A
L0=4*np.exp(-1.25)
def B(z): return P*(L0+np.sqrt(2/z)*(2.676+0.569/z)+8.07/z)
print("pref",P,"limit",P*L0)
for r in [0.5,1,25,100,200,1e3,1e5]: print(r,B(a*r))
def Hs(r,th):
    c=np.cos(th);s=np.sin(th);zt=a*r;d=r-r*c;K0=k0e(zt);K1=k1e(zt);e=np.exp(-a*d/2)*a**3/np.pi*r**1.5
    h11=e*(K0-2*c*K1+c*c*K0+K1/zt*(2*c*c-1));h12=e*(-s*K1+c*s*K0+2*c*s*K1/zt);h22=e*(s*s*K0+K1/zt*(2*s*s-1))
    return np.abs(h11+h22)/2+np.sqrt((h11-h22)**2/4+h12**2)
th=np.concatenate([np.linspace(0,1e-2,4001),np.linspace(1e-2,np.pi,4001)])
worst=0
for r in np.geomspace(0.5,1e8,300):
    v=Hs(r,th).max(); worst=max(worst,v/B(a*r))
print("max ratio exact/B over grid",worst)
