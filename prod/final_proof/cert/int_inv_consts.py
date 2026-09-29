# 20_INTERIOR_INVERSE float evaluation (INDICATIVE). Pod: arb version = replace quadrature by interval boxes.
import numpy as np, sys
from scipy.special import kv
from scipy.integrate import quad
nu=2/65; Om=float(sys.argv[1]) if len(sys.argv)>1 else 0.45; R=100.0
Wb=lambda t: np.sqrt((1+t)*(1+2*t))       # sup of W on |z|=t
def N(j,ell,p):
    f=lambda s: abs(kv(j,np.exp(1j*np.pi/4)*s))*s*Wb(ell*s)**p
    return quad(f,0,np.inf,limit=400)[0]
print("unweighted N0,N1:",N(0,1,0),N(1,1,0))
for k in [1,2,4,26,100]:
    ell=np.sqrt(nu/(k*Om))
    print(f"k={k} ell={ell:.4f} N0W={N(0,ell,1):.4f} N1W={N(1,ell,1):.4f} N0W2={N(0,ell,2):.4f} N1W2={N(1,ell,2):.4f}")
W=lambda x,y: np.sqrt((1+np.hypot(x,y))*(1+np.hypot(x,y)-x))
rho=np.concatenate([np.linspace(1e-4,1,200),np.geomspace(1,2*R+2,500)[1:]]); dr=np.gradient(rho)
th=np.linspace(0,2*np.pi,512,endpoint=False); dth=th[1]
P,T=np.meshgrid(rho,th,indexing='ij'); DR=np.gradient(rho)[:,None]
best={}
for rx in [1,1.05,1.5,3,10,30,60,90,99,100]:
  for tx in np.linspace(0,np.pi,13):
    x0,y0=rx*np.cos(tx),rx*np.sin(tx)
    X=x0+P*np.cos(T); Y=y0+P*np.sin(T); r=np.hypot(X,Y); m=(r>=1)&(r<=R)
    w=W(X,Y); Wx=W(x0,y0); far=P>1
    base=m*DR*dth
    J1=np.sum(base/w**2)/(2*np.pi)                 # int W^-2/(2pi|z|) (rho dρ cancels 1/rho)
    J2=np.sum(base*far/(w*P))/(2*np.pi)            # int_{>1} W^-1/(2pi|z|^2)
    J2b=np.sum(base*far/(w**2*P))/(2*np.pi)
    vals=dict(J1=J1,CBS=Wx*J1,J2=J2,J2b=J2b,IW=Wx*J2b,IW1=Wx*J2)
    for kk,v in vals.items():
        if v>best.get(kk,(0,))[0]: best[kk]=(v,rx,round(tx,2))
for kk,v in best.items(): print(kk,v)
