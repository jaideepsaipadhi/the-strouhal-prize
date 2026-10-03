import numpy as np
from numpy.polynomial.hermite_e import hermevander
nu=2/65
th=np.linspace(-np.pi,np.pi,8192,endpoint=False)
def herm(eta,n):            # Hermite functions He_j(eta) exp(-eta^2/4), normalised columns
    V=hermevander(eta,n-1)*np.exp(-eta**2/4)[:,None]
    return V/np.linalg.norm(V,axis=0)
def fourier(m0):
    cols=[np.ones_like(th)]+[f(m*th) for m in range(1,m0+1) for f in (np.cos,np.sin)]
    return np.array(cols).T
def fit(B,f):
    c,*_=np.linalg.lstsq(B,f,rcond=None); return np.abs(B@c-f).max()/np.abs(f).max()
for r in (62,150,300):
    eta=th*np.sqrt(r/nu)                       # eta = y/sqrt(nu x), y~r th, x~r
    g=lambda s: np.exp(-s**2/4)
    prof={ 'gauss deficit': g(eta),
           'street k=1 (shifted, eta_v=1.5)': g(eta-1.5)-g(eta+1.5),
           'skewed nonGaussian': g(eta)*(1+0.3*np.tanh(eta))+0.2*g(1.4*(eta-0.7)),
           'sech^2 (exp tail)': 1/np.cosh(eta/1.5)**2 }
    pot=0.3*np.cos(th)+0.1*np.sin(2*th)+0.05*np.cos(3*th)   # smooth off-axis part
    print(f"r={r}  width in theta {np.sqrt(nu/r):.4f}")
    for name,w in prof.items():
        f=w+pot; out=[]
        for n in (10,20,30,40):
            for s in (1.0,1.3):
                B=np.hstack([fourier(8),herm(eta/s,n)]); out.append(f"n{n}/s{s}:{fit(B,f):.0e}")
        MF=[fit(fourier(M),f) for M in (128,256,400)]
        print(f"  {name:32s} Herm+F8: "+" ".join(out)+f" | Fourier M128 {MF[0]:.0e} M256 {MF[1]:.0e} M400 {MF[2]:.0e}")
