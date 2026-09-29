# mid_k0gradfix_: log-space redo of the C2 sanity grid in mid_k0grad_consts.py (float, NOT interval)
# fix: combine e^{-ad} * e^{ad/2} = e^{-ad/2} before exponentiating (old script: 0*inf = NaN)
import numpy as np
from scipy.special import k0e, k1e
a=12.5
def M2(z0):
    s=np.sqrt
    return (s(np.pi/2)*(16/(np.e**2*z0)+4/np.e+s(2/z0)*(3/np.e)**1.5)
            + s(np.pi/8)*(2+s(2/(np.e*z0))) + (s(np.pi/2)+z0**-0.5)*(2+2*s(2/(np.e*z0))))
def Hs(z1,z2):  # ||D2Phi||_op |z|^{3/2} e^{ad/2}, computed with exponent -a d/2 only
    r=np.hypot(z1,z2); c=z1/r; s=z2/r; zt=a*r; d=r-z1
    K0=k0e(zt); K1=k1e(zt); e=np.exp(-a*d/2)*a**3/np.pi*r**1.5
    h11=e*(K0-2*c*K1+c*c*K0+K1/zt*(2*c*c-1)); h12=e*(-s*K1+c*s*K0+2*c*s*K1/zt); h22=e*(s*s*K0+K1/zt*(2*s*s-1))
    return np.abs(h11+h22)/2+np.sqrt((h11-h22)**2/4+h12**2), d
for r0 in [0.5,6.25/a*2,100.]:
    rr=np.geomspace(r0,1e5,400)[:,None]; th=np.concatenate([np.linspace(0,1e-2,2001),np.linspace(1e-2,np.pi,2001)])[None,:]
    v,d=Hs(rr*np.cos(th),rr*np.sin(th)); i=np.unravel_index(np.nanargmax(v),v.shape)
    print(f"r0={r0:g} nan={np.isnan(v).sum()} sup={np.nanmax(v):.4f} at r={rr[i[0],0]:.4g} th={th[0,i[1]]:.3g} ad={a*d[i]:.3g}  C2={a**1.5*M2(a*r0)/np.pi:.2f}")
