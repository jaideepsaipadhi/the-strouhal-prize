# 19_TAIL_GP2 (float, INDICATIVE). Radial majorant moments of the frozen kernel F_g = e^{c z1} K0(kap|z|).
#  theta-integrals done in closed form:  (1/2pi) int e^{c r cos t} dt = I0(cr)
#  |grad F| = e^{c r cos t} sqrt(A - B cos t), A = c^2|K0|^2 + |kap K1|^2, B = 2c Re(K0 conj(kap K1))
#  Cauchy-Schwarz in t:  (1/2pi) int |grad F| dt <= sqrt(I0 (A I0 - B I1))      [PROVED majorant]
#  Weight: W(z) <= 1 + 1.5|z| (W^2=(1+|z|)(1+s), s<=2|z|);  cap: |Ubar(y)-Ubar(x0)| <= min(G0|z|, 2C0)
import numpy as np
from scipy.special import kve, ive
nu=2/65
_x,_w=np.polynomial.legendre.leggauss(40)
def _grid(R):
    e=np.concatenate([[0],np.geomspace(1e-7,R,80)])
    r=np.concatenate([(b-a)/2*_x+(a+b)/2 for a,b in zip(e[:-1],e[1:])])
    w=np.concatenate([(b-a)/2*_w for a,b in zip(e[:-1],e[1:])]); return r,w
def radial(g, l=0.0, G0=None, C0=None):
    """returns M0w, M1w (CS), Hcap = int |gradF| W min(G0 l r, 2C0) (CS), M2 (CS, uncapped, unweighted)"""
    c=np.sqrt(g)/2; kap=np.sqrt(1j+g/4); a=kap.real
    r,wr=_grid(45.0/(a-c))
    E=np.exp((c-a)*r)                              # I0e*Kve scaling: I0(cr)K(kap r) = ive*kve*e^{(c-a)r}... (Im kap phase irrelevant in modulus)
    K0=kve(0,kap*r); K1=kve(1,kap*r); i0=ive(0,c*r); i1=ive(1,c*r)
    A=c**2*abs(K0)**2+abs(kap*K1)**2; B=2*c*np.real(K0*np.conj(kap*K1))
    m0=r*i0*abs(K0)*E
    m1=r*np.sqrt(np.maximum(i0*(A*i0-B*i1),0))*E
    W=1+1.5*l*r
    out=[np.sum(m0*W*wr), np.sum(m1*W*wr)]
    if G0 is not None: out.append(np.sum(m1*W*np.minimum(G0*l*r,2*C0)*wr))
    out.append(np.sum(m1*r*wr)); return out
def q(k,Om,C0,G0,Co,cap=True,gs=None):
    """q(k) with sup over gamma in [0,gamma_k] taken on a grid (INDICATIVE); W weight."""
    l=np.sqrt(nu/(k*Om)); gk=C0**2/(nu*k*Om)
    best=0
    for g in (np.linspace(0,gk,12) if gs is None else gs):
        M0,M1,H,M2=radial(g,l,G0,C0)
        qm=(H if cap else G0*l*M2*(1+0))/np.sqrt(nu*k*Om)
        qq=qm+Co*M1/np.sqrt(nu*k*Om); best=max(best,qq)
    return best
def KGP(qt,*a,**kw):
    lo,hi=5.0,1e5
    for _ in range(30):
        mid=np.sqrt(lo*hi)
        if q(mid,*a,**kw)<=qt: hi=mid
        else: lo=mid
    return hi
if __name__=="__main__":
    import sys
    from tail_window_kernels import moments
    print("CS-majorant vs 14 exact 2-D moments (unweighted):  g | M0 exact/radial | M1 exact / CS | M2 exact / CS")
    for g in [0,1,2.78,6.25]:
        e=moments(g); r_=radial(g)
        print("%5.2f | %.4f %.4f | %.4f %.4f | %.3f %.3f"%(g,e[0],r_[0],e[1],r_[1],e[2],r_[2]))
    print("\nK_GP with W, c_w=1, sup over gamma-grid; cap on/off.  G0=2.5")
    print(" Om  C0  Cosc | q<=1/2 cap | q<=1/2 nocap | q<=1 cap")
    for Om in [0.45,0.52]:
     for C0 in [1.0,1.5]:
      for Co in [0.1,0.25,0.5]:
        print("%.2f %.1f %.2f | %6.0f | %6.0f | %6.0f"%(Om,C0,Co,KGP(.5,Om,C0,2.5,Co),KGP(.5,Om,C0,2.5,Co,cap=False),KGP(1,Om,C0,2.5,Co)))
