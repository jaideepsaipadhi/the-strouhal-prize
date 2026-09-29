# asm_etacoup: evaluate the explicit kernel integrals M0_k(R), M1_k(R), S_k(R) of ASM_ETACOUP.md.
# Floating quadrature of closed-form integrands (not interval-certified). Runs in seconds.
import numpy as np
from scipy.special import kve
from scipy.integrate import quad
nu, Om = 0.04, 0.3825
def consts(k, R):
    kap = np.sqrt(1+4j*nu*k*Om)/(2*nu); a = kap.real; c = a-1/(2*nu)
    rho = lambda r: (1+r/(1+R))**1.5
    def ang(r, rad):          # theta-integral of e^{-r(1-cos)/2nu}(1+r(1-cos))^1.5, both halves
        f = lambda t: np.exp(-r*(1-np.cos(t))/(2*nu))*(1+r*(1-np.cos(t)))**1.5
        w = min(np.pi, 8*np.sqrt(2*nu/max(r,1e-9)))
        return 2*(quad(f,0,w,limit=200)[0]+(quad(f,w,np.pi,limit=200)[0] if w<np.pi else 0))
    g0 = lambda r: kve(0,a*r)*np.exp(-c*r)*rho(r)*r*ang(r,0)/(2*np.pi*nu)
    g1 = lambda r: (kve(0,a*r)/(2*nu)+abs(kap)*kve(1,a*r))*np.exp(-c*r)*rho(r)*r*ang(r,0)/(2*np.pi*nu)
    L = 60/c
    br = [0,1e-3,0.1,1,10,100,1000,L]; br=[b for b in br if b<=L]+[L]
    M0 = sum(quad(g0,br[i],br[i+1],limit=400)[0] for i in range(len(br)-1) if br[i]<br[i+1])
    M1 = sum(quad(g1,br[i],br[i+1],limit=400)[0] for i in range(len(br)-1) if br[i]<br[i+1])
    # surface term: S <= 2*pi*int_0^R ghat(u) du, ghat = sup_{r>=u} g, g(r)=kve0(ar)e^{-cr}rho(r)/(2 pi nu)
    rr = np.concatenate([np.logspace(-8,0,400), np.linspace(1,R,20000)[1:], np.linspace(R,L,20000)[1:]])
    g = kve(0,a*rr)*np.exp(-c*rr)*rho(rr)/(2*np.pi*nu)
    gh = np.maximum.accumulate(g[::-1])[::-1]
    m = rr<=R
    # upper Riemann sum of decreasing ghat on [0,R] plus exact small-u part (log singularity) via quad
    S = 2*np.pi*(quad(lambda u: kve(0,a*u)*np.exp(-c*u)*rho(u)/(2*np.pi*nu)+gh[0]*0,0,1e-8)[0]
                 + np.sum(gh[m][:-1]*np.diff(rr[m])))
    return c, abs(kap), M0, M1, S
for R in (100,200):
    for k in (1,2,3,4,6,8):
        c,ka,M0,M1,S = consts(k,R)
        print(f"R={R} k={k} c={c:.4e} |kap|={ka:.3f} M0={M0:.4g} M1={M1:.4g} S={S:.4g}")
