# 14_TAIL_WINDOW: frozen-drift (Galilean) time-harmonic kernel moments. Float quadrature (INDICATIVE-numeric).
# F_g(zeta) = exp(c zeta_1) K0(kap|zeta|), c = sqrt(g)/2, kap = sqrt(i + g/4)   (units l_k = sqrt(nu/(|k|Omega)))
# M0 = (1/2pi)int|F|,  M1 = (1/2pi)int|grad F|,  M2 = (1/2pi)int|grad F||zeta|   (optionally times weight w(l_k zeta))
# grad F = e^{c z1}[c e1 K0 - kap K1 zhat]
import numpy as np, sys
from scipy.special import kve
def moments(g, wfun=None, l=None, nr=1400, nt=256):
    c=np.sqrt(g)/2; kap=np.sqrt(1j+g/4); dec=kap.real-c
    R=45.0/dec
    # Gauss-Legendre in r on panels (log-clustered near 0), trapezoid (spectral) in theta
    edges=np.concatenate([[0],np.geomspace(1e-6,R,60)])
    xg,wg=np.polynomial.legendre.leggauss(24)
    rs=[];ws=[]
    for a,b in zip(edges[:-1],edges[1:]):
        rs.append((b-a)/2*xg+(a+b)/2); ws.append((b-a)/2*wg)
    r=np.concatenate(rs)[:,None]; wr=np.concatenate(ws)[:,None]
    th=(np.arange(nt)+0.5)*2*np.pi/nt; th=th[None,:]; wt=2*np.pi/nt
    E=np.exp(c*r*np.cos(th)-kap.real*r)          # scaled: kve = K e^{kap r}
    K0=kve(0,kap*r); K1=kve(1,kap*r)
    F=np.abs(K0)*E
    gx=c*K0-kap*K1*np.cos(th); gy=-kap*K1*np.sin(th)
    G=np.sqrt(np.abs(gx)**2+np.abs(gy)**2)*E
    W=1.0 if wfun is None else wfun(l*r,th)
    m=lambda f: float(np.sum(f*W*r*wr)*wt/(2*np.pi))
    return m(F), m(G), m(G*r)
if __name__=="__main__":
    print("check M0(0)=1.7386 M1(0)=2.3901:", moments(0)[:2])
    print(" gamma    M0      M1      M2")
    for g in [0,0.1,0.25,0.5,1,2,2.78,4,6.25,10,20]:
        print("%6.2f %7.3f %7.3f %8.3f"%((g,)+moments(g)))
