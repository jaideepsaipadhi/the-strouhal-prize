# 283 §3: 274's complete majorant with the decay weight SPECIFIED. numpy/scipy float, IND.
# Weights on k>=1 blocks:  W(s) = e^{sig s} (exp, 274)   or   W(s) = (x/R0)^alpha (poly, 283).  k = 0 unweighted (N0).
# Weighted gain  G_W(a,b; out,in) = sup_s W_out(s) int_0^s e^{-a(s-t)} e^{-b t} / W_in(t) dt   (computed on a grid, sup over s<=SMAX
# plus the analytic s->inf limit); reduces to 271's G(a,b) for W = 1.
# BS: the 274 delta-block is included only in the "+NL274" columns (Lemma NL refuted in ball form, 283 §1).
# usage: python3 perron283.py [Omega D]    env R0, K (default 40)
import sys, os, numpy as np
from math import sqrt, pi, e, exp, log
from scipy.signal import lfilter
from functools import lru_cache
nu=2/65; R=float(os.environ.get("R0","200")); K=int(os.environ.get("K","40"))
Om=float(sys.argv[1]) if len(sys.argv)>1 else 0.45660
D =float(sys.argv[2]) if len(sys.argv)>2 else 1.4557
lam=lambda k:(1-np.sqrt(1+4j*nu*k*Om))/(2*nu)
g1 = 4.75e-3 if Om>0.45 else 3.83e-3; mu1=1.66e-3
gam=lambda k: g1 if k==1 else -lam(k).real
mu =lambda k: mu1 if k==1 else 0.0
Cb=(pi/0.125)**0.25/sqrt(2); pre=Cb/sqrt(R); deta=0.71/sqrt(nu*R)
Cl=lambda l:pre*(abs(lam(l))+deta) if l>0 else 0.0
Mabs=1.625e-2; Mn=Mabs/0.155; s_w=0.10
delta=lambda k: 2*(mu(k)+2.0/R)/abs(lam(k)) if k>0 else 0.0
DS=0.5; SM=60000.0; S=np.arange(0,SM+DS,DS); X=R+S
def Wf(kind,p): # weight value on grid (kind 'e': e^{p s}, 'p': (x/R)^p)
    return np.exp(p*S) if kind=='e' else (X/R)**p
@lru_cache(None)
def Gw(a,b,kind,pout,pin):
    if a>50: # stiff: quasi-static  W_out(s) e^{-bs}/(a W_in(s))
        return float(np.max(Wf(kind,pout)*np.exp(-b*S)/Wf(kind,pin))/a)
    f=np.exp(-b*S)/Wf(kind,pin)
    # exact-exponential trapezoid recursion I_n = e^{-a h} I_{n-1} + h/2 (e^{-a h} f_{n-1} + f_n)
    q=exp(-a*DS); g=0.5*DS*(f+np.concatenate([[0],q*f[:-1]])); g[0]=0
    I=lfilter([1.0],[1.0,-q],g)
    return float(np.max(Wf(kind,pout)*I))
tt=np.linspace(0,30,300001)
@lru_cache(None)
def Dw(p,kind='e',w=0.0):   # D_w of x^{1/2} e^{-p g1 s} / W(s)   (sup over unit tau-windows)
    x=R*np.exp(tt); f=x*np.exp(-2*p*g1*(x-R))/(np.exp(w*(x-R)) if kind=='e' else (x/R)**w)**2
    c=np.concatenate([[0],np.cumsum((f[1:]+f[:-1])/2*np.diff(tt))]); n=10000; return sqrt(max(c[n:]-c[:-n]))
Dw2=Dw(2.0)
def amps(A1,cJ,Kmax):
    a=np.zeros(Kmax+2); a[1]=A1
    for k in range(2,Kmax+2): a[k]=cJ*(Cl(1)+Cl(k-1))*a[1]*a[k-1]*Gw(gam(k),k*g1,'e',0.0,0.0)
    return a
def mat(A1,cJ,cN,kind,p,nl=False,Kmax=K):
    a=np.concatenate([amps(A1,cJ,60),np.zeros(2*Kmax)]); af=lambda j:a[j] if j<len(a) else 0.0
    M=np.zeros((Kmax+1,Kmax+1))
    for l in range(1,Kmax+1):  # Reynolds 0<-l via xbar_{-l}; h_l decays like 1/W
        if af(l)>1e-300: M[0,l]=2*cN*af(l)*Dw(float(l),kind,p)/Dw2
    for k in range(1,Kmax+1):
        M[k,0]=(abs(lam(k))+Mn)*s_w*af(k)*Gw(gam(k),k*g1,kind,p,0.0)
        for l in range(1,Kmax+1):
            fb=(1+max(delta(k),delta(l))) if nl else 1.0; v=0.0
            if l!=k: j=abs(k-l); v+=cJ*(Cl(j)+Cl(l))*af(j)*Gw(gam(k),j*g1,kind,p,p)
            j=k+l; v+=cJ*(Cl(j)+Cl(l))*af(j)*Gw(gam(k),j*g1,kind,p,p)
            M[k,l]=v*fb
        if nl: M[k,k]+=delta(k)*Mabs*Gw(gam(k),0.0,kind,p,p)
    return M
def perron(M):
    w,V=np.linalg.eig(M); i=np.argmax(abs(w)); v=abs(V[:,i].real); return abs(w[i]),v/v[1]
def thresh(cJ,cN,kind,p,nl=False):
    lo,hi=0.0,3.0
    for _ in range(34):
        m=(lo+hi)/2; (lo,hi)=(m,hi) if perron(mat(m,cJ,cN,kind,p,nl))[0]<1 else (lo,m)
    return lo
def Z2(v,cJ,cN,kind,p,Kmax=K):
    z=[sum(2*cN*v[l]**2 for l in range(1,Kmax+1))*Dw(0.0,kind,2*p)/Dw2/v[0]]
    for k in range(1,Kmax+1):
        s=0.0
        for j in range(-Kmax,Kmax+1):
            l=k-j
            if j==0 or l==0 or abs(l)>Kmax: continue
            s+=cJ*(Cl(abs(j))+Cl(abs(l)))*v[abs(j)]*v[abs(l)]*Gw(gam(k),0.0,kind,p,2*p)/2
        z.append(s/v[k])
    return max(z),z[0]
if __name__=="__main__":
    print(f"Omega={Om} D={D} R0={R} K={K}")
    # sanity: W=1 reproduces 274's sigma=0 noBS column
    print("check W=1 (274 s0 noBS: 0.500/0.428/0.332/0.103/0.075):",
          [round(thresh(cJ,cN,'e',0.0),3) for cJ,cN in ((0.15,0.023),(0.15,0.146),(0.21,0.146),(0.15,7.47),(1,0.97))])
    print("check exp sig=1e-3 +NL274 (274: 0.417/0.355/0.277/0.085/0.063):",
          [round(thresh(cJ,cN,'e',1e-3,True),3) for cJ,cN in ((0.15,0.023),(0.15,0.146),(0.21,0.146),(0.15,7.47),(1,0.97))])
    print("pair datum D_w(x^{1/2} W^{-2})/Dw2 (Z2 row-0 factor): exp 0:",f"inf; exp 1e-3: {Dw(0.0,'e',2e-3)/Dw2:.3f};",
          " ".join(f"poly a={a}: {Dw(0.0,'p',2*a)/Dw2:.3f}" for a in (0.25,0.3,0.5)), f" poly a=0.2: {Dw(0.0,'p',0.4)/Dw2:.3g} (grows; window-sup over tau<=30 only)")
    sc={"model-cancel cJ.15 cN.023":(0.15,0.023),"model-twist cJ.15 cN.146":(0.15,0.146),"model cJ.21 cN.146":(0.21,0.146),
        "cJ.15 cN7.47":(0.15,7.47),"modulus cJ1 cN.97":(1.0,0.97)}
    print("--- A1* : poly alpha=0.25 | 0.3 | 0.5 (local model) ; poly 0.25 +NL274")
    for nm,(cJ,cN) in sc.items():
        print(f"  {nm:26s}", " | ".join(f"{thresh(cJ,cN,'p',a):.3f}" for a in (0.25,0.3,0.5)), "|", f"{thresh(cJ,cN,'p',0.25,True):.3f}")
    print("--- radii room, floored Perron weights (Collatz-Wielandt q' = max (Mv)_k/v_k)")
    for (nm,cJ,cN,A1) in (("model-twist",0.15,0.146,0.3),("model-cancel",0.15,0.023,0.3),("model-twist",0.15,0.146,0.2)):
        for kind,p in (('e',5e-4),('e',1e-3),('p',0.25),('p',0.3)):
            for nl in (False,True):
                M=mat(A1,cJ,cN,kind,p,nl); q,v=perron(M)
                best=None
                for th in (0.002,0.005,0.01,0.02,0.05):
                    vp=np.maximum(v,th); qp=max((M@vp)/vp); z,z0=Z2(vp,cJ,cN,kind,p)
                    Y=(1-qp)**2/(4*z) if qp<1 else float('nan')
                    if best is None or (Y==Y and (best[3]!=best[3] or Y>best[3])): best=(th,qp,z,Y,z0)
                th,qp,z,Y,z0=best
                print(f"  {nm} A1={A1} W={kind}{p:g} {'+NL274' if nl else 'local '}: q={q:.3f} best floor={th}: q'={qp:.3f} Z2={z:.3g} (row0 {z0:.3g}) Ymax={Y:.3g}")
