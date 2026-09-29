# mid_k0F_consts.py -- float evaluation (seconds) of the hand-bound formulas in mid_k0F_FNORM.md
# NOT interval arithmetic. Whole-plane k!=0 Oseen-periodic kernel Phi_k = (2 pi nu)^-1 e^{a z1} K0(beta|z|).
import numpy as np
from scipy.special import kv, gamma
from scipy.integrate import quad
nu=0.04; a=1/(2*nu); Om=0.38249
def pars(k):
    beta=np.sqrt(a*a+1j*k*Om/nu); b=beta.real; return beta,b,b-a,abs(beta-a)
Gp={p:gamma(p+0.5)*(np.pi**2/(4*a))**p for p in (0,0.5,1,1.5,2)}
def Ang(p,r): return min(2*np.pi*(2*r)**p, Gp[p]*np.pi/np.sqrt(2*a*r))
def P_hand(r,k):   # bound on int_{|z|=r} |grad Phi_k| (1+d) ds
    beta,b,dl,kp=pars(k); c=1+1/(2*b*r)
    br=(a/(2*b*r)+kp*c)*(Ang(0,r)+Ang(1,r)) + (a/r)*(Ang(1,r)+Ang(2,r)) \
       + abs(beta)*np.sqrt(2)*r**-0.5*c*(Ang(0.5,r)+Ang(1.5,r))
    return r/(2*np.pi*nu)*np.sqrt(np.pi/(2*b*r))*np.exp(-dl*r)*br
def gradPhi(r,th,k):  # exact |grad Phi_k|
    beta,b,dl,kp=pars(k); z1=r*np.cos(th)
    K0=kv(0,beta*r); K1=kv(1,beta*r)
    g1=a*K0-beta*np.cos(th)*K1; g2=-beta*np.sin(th)*K1
    return np.exp(a*z1)/(2*np.pi*nu)*np.sqrt(abs(g1)**2+abs(g2)**2)
def P_true(r,k,n=4000):
    th=np.linspace(0,2*np.pi,n,endpoint=False)
    return r*np.mean(gradPhi(r,th,k)*(1+r*(1-np.cos(th))))*2*np.pi
def S_hand(l,k):   # sup_{|z|>=l} |grad Phi_k|(1+d)
    beta,b,dl,kp=pars(k); c=1+1/(2*b*l); d=np.linspace(0,max(2*l,1e-9),20001)
    br=a/(2*b*l)+a*d/l+kp*c+abs(beta)*np.sqrt(2*d/l)*c
    return (np.exp(-a*d)*(1+d)*br).max()/(2*np.pi*nu)*np.sqrt(np.pi/(2*b*l))*np.exp(-dl*l)
def N_hand(l):
    f=lambda r: 2*np.pi*r*(1+r)**-1.5*min(1.0, np.arcsinh(np.sqrt(2*r))/np.sqrt(2*r) if r>0 else 1.0)
    return quad(f,0,l,limit=400)[0]
def pieces(k,Rmax):
    bk=[0,1e-4,1e-2,1,10,100,1000,5000,Rmax]
    return bk
def intP(k,w,Rmax=2.5e4):
    s=0; bk=[0,1e-3,0.1,1,5,20,100,300,1000,3000,10000,Rmax]
    for u,v in zip(bk[:-1],bk[1:]):
        s+=quad(lambda r:P_hand(r,k)*w(r),u,v,limit=300)[0]
    return s
def C_grad(k,Ls):
    out=[]
    for i in range(len(Ls)-1):
        L0,L1=Ls[i],Ls[i+1]
        U=intP(k,lambda r:(1+L1)*max(1,1+r-L1)**-1.5)
        B=intP(k,lambda r:(1+L1)*max(1+L0/2,1+r-L1)**-1.5)
        A=(1+L1)*S_hand(L0/2,k)*N_hand(L1/2) if L0>0 else np.inf
        out.append((L0,L1,min(U,B+A),U,B,A))
    return out
if __name__=="__main__":
    for k in (1,2):
        beta,b,dl,kp=pars(k); print(f"k={k} beta={beta:.6f} b-a=delta={dl:.6e} |beta-a|={kp:.5f}")
    k=1
    for r in (0.05,0.5,2,10,50,200,1000):
        print(f"r={r}: P_hand={P_hand(r,k):.4g} P_true={P_true(r,k):.4g} ratio={P_hand(r,k)/P_true(r,k):.3g}")
    M1h=intP(k,lambda r:1.0); print("M1 hand =",M1h)
    Ls=list(np.concatenate([[0,0.5,1,2,3,5],np.geomspace(7,6e4,60)]))
    res=C_grad(k,Ls); best=max(res,key=lambda t:t[2])
    for t in res[::6]: print("L in [%.3g,%.3g]: bound=%.4g (U=%.4g B=%.4g A=%.4g)"%t)
    print("C_grad(k=1) hand sup over grid-bracketed L<6e4: %.4g at L~%.3g"%(best[2],best[0]))
    tail=2**1.5/np.sqrt(1+6e4)*M1h; print("tail L>6e4: B<=2^1.5 M1/sqrt(1+L)=%.3g ; A: see doc"%tail)
    print("A at L=6e4:",(1+6e4)*S_hand(3e4,1)*N_hand(3e4))
