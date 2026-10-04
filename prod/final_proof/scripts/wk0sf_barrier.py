"""114: k=0 vorticity formulation, barrier (comparison-principle) norm.
L = ubar.grad - nu*Lap on omega (scalar). Norm ||w||_X = sup|w|/Psi, data ||f||_Y = sup|f|/(L Psi).
Psi = r^-a exp(-s/(2 nu b)), s=r-x.  Remainder M w = u.grad(omegabar), u = BS(w).
q(x) = |grad omegabar|(x) * U_Psi(x) / (L Psi)(x),  U_Psi(x)=(1/2pi) int Psi(y)/|x-y| dy.
Float, IND. Base flow: Oseen wake, drag F=1.362 (C_D 1.36, Re 65) ASSUMED."""
import numpy as np, sys, json
from scipy.integrate import quad
nu=2/65; F=1.362; A=F/np.sqrt(4*np.pi*nu)
def ubar(x,y):
    xp=np.maximum(x,1e-9); eta2=y*y/(4*nu*xp)
    d=np.where(x>0,A*xp**-0.5*np.exp(-eta2),0.0)
    r2=x*x+y*y
    u1=1-d+F*x/(2*np.pi*r2); u2=np.where(x>0,-(y/(2*xp))*d,0.0)+F*y/(2*np.pi*r2)
    return u1,u2
def Psi(x,y,a,b):
    r=np.hypot(x,y); return r**-a*np.exp(-(r-x)/(2*nu*b))
def LPsi(x,y,a,b,h=None):
    r=np.hypot(x,y); h=1e-3*np.sqrt(nu*max(r,1)) if h is None else h
    P=lambda X,Y:Psi(X,Y,a,b)
    p=P(x,y); px=(P(x+h,y)-P(x-h,y))/(2*h); py=(P(x,y+h)-P(x,y-h))/(2*h)
    lap=(P(x+h,y)+P(x-h,y)+P(x,y+h)+P(x,y-h)-4*p)/h**2
    u1,u2=ubar(x,y); return u1*px+u2*py-nu*lap, p
def omb(x,y,h):
    return ((ubar(x+h,y)[1]-ubar(x-h,y)[1])-(ubar(x,y+h)[0]-ubar(x,y-h)[0]))/(2*h)
def gradomb(x,y):
    h=2e-3*np.sqrt(nu*max(x,1))
    return np.hypot((omb(x+h,y,h)-omb(x-h,y,h))/(2*h),(omb(x,y+h,h)-omb(x,y-h,h))/(2*h))
def UPsi(x0,y0,a,b,R1,X):
    # wake-supported Psi: integrate x' in [R1,X] (upstream/lateral Psi exp-small; disk excluded)
    def inner(xp):
        sig=np.sqrt(4*nu*b*xp)*8
        f=lambda yp:Psi(xp,yp,a,b)/np.hypot(x0-xp,y0-yp)
        pts=[y0] if abs(y0)<sig else None
        return quad(f,-sig,sig,points=pts,limit=200)[0]
    br=sorted(set([R1,X]+[v for v in (x0-1,x0,x0+1) if R1<v<X]))
    tot=0
    for lo,hi in zip(br[:-1],br[1:]):
        tot+=quad(inner,lo,hi,limit=200,points=[x0] if lo<x0<hi else None)[0]
    return tot/(2*np.pi)
if __name__=="__main__":
    R1=float(sys.argv[1]); a=float(sys.argv[2]); b=float(sys.argv[3]); Xf=[float(v) for v in sys.argv[4].split(',')]
    out=[]
    # positivity scan of L Psi over exterior
    worst=np.inf
    for r in R1*np.geomspace(1,1e3,40):
        for th in np.concatenate([np.linspace(0,np.pi,200),np.geomspace(1e-6,0.3,60)]):
            lp,p=LPsi(r*np.cos(th),r*np.sin(th),a,b)
            if p>1e-300: worst=min(worst,lp/p*r)
    print(f"R1={R1} a={a} b={b}  min r*LPsi/Psi over exterior scan = {worst:.4f}  (theory axis, ubar=e1: 1/(2b)-a={1/(2*b)-a:.3f})")
    for Xm in Xf:
        X=Xm*R1
        for xx in [R1*1.01,2*R1,5*R1,min(20*R1,X/2)]:
            for eta in [0.0,0.7,1.5]:
                y=eta*np.sqrt(4*nu*xx)
                lp,p=LPsi(xx,y,a,b); g=gradomb(xx,y); U=UPsi(xx,y,a,b,R1,X)
                q=g*U/lp; out.append(dict(R1=R1,a=a,b=b,X=X,x=xx,eta=eta,q=q,g=g,U_over_Psi=U/p,LPsi_over_Psi=lp/p))
                print(f" X/R1={Xm:g} x={xx:8.1f} eta={eta:.1f}  |grad wbar|={g:.3e} U/Psi={U/p:.3e} LPsi/Psi={lp/p:.3e}  q={q:.3f}")
    json.dump(out,open(f"/root/cyl/prod/final_proof/scripts/wk0sf_barrier_R{int(R1)}_a{a}_b{b}.json","w"),indent=1)
