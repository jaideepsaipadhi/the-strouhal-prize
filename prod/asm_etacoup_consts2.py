# asm_etacoup round 1b: sharper M1 using the cancellation form of grad K (ASM_ETACOUP.md sec 3, eq. (G)).
# Floating quadrature of closed-form integrands (not interval-certified). Seconds.
import numpy as np
from scipy.special import kve
from scipy.integrate import quad
nu, Om = 0.04, 0.3825
def M1(k, R):
    kap = np.sqrt(1+4j*nu*k*Om)/(2*nu); a = kap.real; c = a-1/(2*nu); K=abs(kap); d=abs(1/(2*nu)-kap)
    rho = lambda r: (1+r/(1+R))**1.5
    def inner(r):
        k0=kve(0,a*r); dk=kve(1,a*r)-k0
        f = lambda t: np.exp(-r*(1-np.cos(t))/(2*nu))*(1+r*(1-np.cos(t)))**1.5*(k0*(d+K*(1-np.cos(t))+K*abs(np.sin(t)))+K*dk)
        w = min(np.pi, 8*np.sqrt(2*nu/max(r,1e-9)))
        return 2*(quad(f,0,w,limit=200)[0]+(quad(f,w,np.pi,limit=200)[0] if w<np.pi else 0))
    g = lambda r: np.exp(-c*r)*rho(r)*r*inner(r)/(2*np.pi*nu)
    L=60/c; br=[0,1e-3,0.1,1,10,100,1000,1e4,L]; br=sorted(set([b for b in br if b<L]+[L]))
    return sum(quad(g,br[i],br[i+1],limit=400)[0] for i in range(len(br)-1))
for R in (100,200):
    print(R, [f"k={k}:{M1(k,R):.4g}" for k in (1,2,3,4,6,8)])
