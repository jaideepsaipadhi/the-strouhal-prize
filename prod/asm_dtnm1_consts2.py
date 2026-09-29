# asm_dtnm1_: sharper ||grad E||_1 via K1-K0 cancellation (ASM_DTNM1.md §3b). Seconds.
import numpy as np
from scipy.special import k0e,k1e,i0e
from scipy.integrate import quad
import asm_dtnm1_consts as C
nu=C.nu
def gradE1(k,Olo,Ohi):
    d=C.dk(k,Olo); kc=np.sqrt(1+4j*nu*k*Ohi)/(2*nu); ka=abs(kc)
    kre=1/(2*nu)+d                     # Re kappa >= this (monotone in Om)
    dm=abs(np.sqrt(1+4j*nu*k*Ohi)/(2*nu)-1/(2*nu))   # |kappa-1/2nu| (max at Ohi)
    def f(rho):
        x=kre*rho; xp=rho/(2*nu)
        K0=k0e(x); K1=k1e(x)            # e^{x}K(x); overall factor e^{-x}e^{xp}... handled below
        # |E|,|gradE| envelope: (2 pi nu)^-1 e^{-(rho - z1)/2nu} e^{-d rho} K(x)e^{x}
        A=2*np.pi*i0e(xp); B=min(8.0,2*np.sqrt(2)/xp+8*np.exp(-xp))
        t1=(ka*(K1-K0)+dm*K0)*A        # |kappa(K1-K0)+(kappa-1/2nu)K0|, K1-K0 = |.| evaluated at real x (cosh rep)
        t2=ka*K1*B
        return rho*np.exp(-d*rho)*(t1+t2)/(2*np.pi*nu)
    g=sum(quad(f,a,b,limit=400)[0] for a,b in [(0,1e-3),(1e-3,1),(1,100),(100,1e4),(1e4,2e5)])
    def fe(rho):
        x=kre*rho; xp=rho/(2*nu)
        return rho*np.exp(-d*rho)*k0e(x)*2*np.pi*i0e(xp)/(2*np.pi*nu)
    e=sum(quad(fe,a,b,limit=400)[0] for a,b in [(0,1e-3),(1e-3,1),(1,100),(100,1e4),(1e4,2e5)])
    return d,e,g
if __name__=="__main__":
    for k in (1,2,3,4):
        d,e,g=gradE1(k,0.35,0.40)
        _,E1,G1=C.norms(k,0.35,0.40)
        print(f"k={k}: 1/delta={1/d:.4g}  ||E||_1 sharp {e:.4g} (closed-form bound {E1:.4g}); 2nu||gradE||_1 sharp {2*nu*g:.4g} (crude {2*nu*G1:.4g})")
