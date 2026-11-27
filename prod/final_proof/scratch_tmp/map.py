import numpy as np
nu=0.04
def modes_needed(g, tol=1e-8):
    N=8192; t=np.linspace(0,2*np.pi,N,endpoint=False); c=np.abs(np.fft.rfft(g(t)))/N; c/=c.max()
    big=np.where(c>tol)[0]; return big.max() if len(big) else 0
for r in [20,50,100]:
    s=np.sqrt(2*nu/r)       # angular std of the Gaussian wake (vorticity ~ y e^{-y^2/(4 nu x)} shape)
    w=lambda th: np.sin(th)*np.exp(-(np.sin(th/2)*2)**2/(2*s*s))*np.cos(3*th)   # wake-like + some structure
    plain=modes_needed(w)
    best=(plain,None)
    for d in [0.5,0.3,0.2,0.1,0.07,0.05,0.03]:
        a=1-d; m=lambda tt: w(tt - a*np.sin(tt))
        n=modes_needed(m); best=min(best,(n,d))
    print(f"r={r}: angular sd {s:.3f}  plain M={plain}  mapped M={best[0]} (delta={best[1]})  gain x{plain/best[0]:.1f}")
