# 274: COMPLETE Perron majorant for 271's unified far field (all blocks, harmonics 0..K), with
#  - every k<-l block via xbar_{k-l} AND via xbar_{k+l} (conjugate), incl. 1<-3 via xbar_{-2}  (271 Referee R3)
#  - Reynolds 0<-l for all l>=1 with its own window ratio r_w(l)                                (R3)
#  - decay weight sigma on k>=1 rows (needed: sup-normed h.h gives a GROWING k=0 datum, see 274 §2)
#  - c_N = 7.47 (Theorem-A gain chain, 254 §4.1) scenario                                          (R4)
#  - nonlocal-in-x Biot-Savart as a perturbation block (274 §3): u = u_loc + u_nl, |u_nl| <= delta_k |u_loc|
# numpy float, IND. usage: python3 perron274.py [Omega D]   (one thread, < 1 min)
import sys, numpy as np
from math import sqrt, pi, e, exp, log
import os
nu=2/65; R=float(os.environ.get("R0","200"))
Om=float(sys.argv[1]) if len(sys.argv)>1 else 0.45660
D =float(sys.argv[2]) if len(sys.argv)>2 else 1.4557
K=int(sys.argv[3]) if len(sys.argv)>3 else 120
lam=lambda k:(1-np.sqrt(1+4j*nu*k*Om))/(2*nu)
g1 = 4.75e-3 if Om>0.45 else 3.83e-3
mu1= 1.66e-3                                   # 271 (erate, beta 1/8)
gam=lambda k: g1 if k==1 else -lam(k).real     # 242: gamma_k >= kappa_k for k>=2 (mu_k<=0 taken)
mu =lambda k: mu1 if k==1 else 0.0
Cb=(pi/0.125)**0.25/sqrt(2); pre=Cb/sqrt(R); deta=0.71/sqrt(nu*R)
Cl=lambda l:pre*(abs(lam(l))+deta) if l>0 else 0.0
Mabs=1.625e-2; Mn=Mabs/0.155; s_w=0.10
C_ETA=2.0                                       # |d/dx ln phi| <= mu_k + C_ETA/x  (1/x prefactor + eta-dilation, IND)
def delta(k): return 2*(mu(k)+C_ETA/R)/abs(lam(k)) if k>0 else 0.0
def G(a,b):
    if b<=0: return 1/a
    if abs(a-b)<1e-14: return 1/(e*a)
    s=log(a/b)/(a-b); return (exp(-b*s)-exp(-a*s))/(a-b)
# window norm D_w of S ~ x^{1/2} e^{-p*g1*s}, sup over unit tau-windows
from functools import lru_cache
tt=np.linspace(0,30,300001)
@lru_cache(None)
def Dw(p):
    x=R*np.exp(tt); f=x*np.exp(-2*p*g1*(x-R))
    c=np.concatenate([[0],np.cumsum((f[1:]+f[:-1])/2*np.diff(tt))])
    n=10000; return sqrt(max(c[n:]-c[:-n]))
Dw2=Dw(2.0)
def amps(A1,cJ,Kmax):
    a=np.zeros(Kmax+2); a[1]=A1
    for k in range(2,Kmax+2):
        a[k]=cJ*(Cl(1)+Cl(k-1))*a[1]*a[k-1]*G(gam(k),k*g1)*(2 if k==2 else 1)/(2 if k==2 else 1)
    return a                                   # k=2 equals 271's 2 C11 a1^2 G(g2,2g1)
def mat(A1,cJ,cN,sig,bs=True,Kmax=K):
    a=amps(A1,cJ,2*Kmax+2) if 2*Kmax+2<60 else np.concatenate([amps(A1,cJ,60),np.zeros(2*Kmax)])
    af=lambda j: a[j] if j<len(a) else 0.0
    M=np.zeros((Kmax+1,Kmax+1))
    for l in range(1,Kmax+1):                   # Reynolds 0<-l via xbar_{-l}; h_l decays at sig
        M[0,l]=2*cN*af(l)*Dw(l+sig/g1)/Dw2 if af(l)>1e-300 else 0.0
    for k in range(1,Kmax+1):
        gk=gam(k)-sig
        M[k,0]=(abs(lam(k))+Mn)*s_w*af(k)*G(gk,k*g1-sig)
        for l in range(1,Kmax+1):
            fb=(1+max(delta(k),delta(l))) if bs else 1.0
            v=0.0
            if l!=k: j=abs(k-l); v+=cJ*(Cl(j)+Cl(l))*af(j)*G(gk,j*g1)
            j=k+l;   v+=cJ*(Cl(j)+Cl(l))*af(j)*G(gk,j*g1)
            M[k,l]=v*fb
        if bs: M[k,k]+=delta(k)*Mabs*G(gk,0)   # nonlocal part of M_k = u_k.grad(Omega) (non-causal, sup-norm ok)
    return M,a
def perron(M):
    w,V=np.linalg.eig(M); i=np.argmax(abs(w)); v=abs(V[:,i].real); return abs(w[i]),v/v[1]
def thresh(cJ,cN,sig,bs=True,Kmax=40):
    lo,hi=0.0,5.0
    for _ in range(40):
        m=(lo+hi)/2; (lo,hi)=(m,hi) if perron(mat(m,cJ,cN,sig,bs,Kmax)[0])[0]<1 else (lo,m)
    return lo
def Z2(A1,cJ,cN,sig,Kmax=40):
    M,a=mat(A1,cJ,cN,sig,True,Kmax); q,v=perron(M); z=[]
    z0=sum(2*cN*v[l]**2 for l in range(1,Kmax+1))*Dw(2*sig/g1)/Dw2/v[0]
    z.append(z0)
    for k in range(1,Kmax+1):
        s=0.0
        for j in range(-Kmax,Kmax+1):
            l=k-j
            if j==0 or l==0 or abs(l)>Kmax or abs(j)>Kmax: continue
            s+=cJ*(Cl(abs(j))+Cl(abs(l)))*v[abs(j)]*v[abs(l)]*G(gam(k)-sig,2*sig)/2
        z.append(s/v[k])
    return q,max(z),z
print(f"Omega={Om} D={D} g1={g1} C_beta={Cb:.4f}  delta_1..4 =",[round(delta(k),4) for k in (1,2,3,4)],
      " Dw ratios: r_w(1,sig=0)=%.3f  pair(sig=0) window-sup=%s"%(Dw(1)/Dw2, "inf (grows)"))
sc={"model-cancel cJ.15 cN.023":(0.15,0.023),"model-twist cJ.15 cN.146":(0.15,0.146),
    "model cJ.21 cN.146":(0.21,0.146),"cJ.15 cN 7.47 (ThmA chain)":(0.15,7.47),
    "cJ.21 cN 7.47 (ThmA chain)":(0.21,7.47),"modulus cJ1 cN.97":(1.0,0.97),"modulus cJ1 cN7.47":(1.0,7.47)}
# (a) 271 reproduction check: sigma=0, no BS, K small
print("--- A1* by sigma (bs=nonlocal BS in) ; K=40 (checked vs K=120 below)")
for name,(cJ,cN) in sc.items():
    r=[f"s0 noBS {thresh(cJ,cN,0.0,False):.3f}", f"s0 BS {thresh(cJ,cN,0.0):.3f}"]
    for sig in (1e-3,2e-3):
        r.append(f"s{sig:g} BS {thresh(cJ,cN,sig):.3f}")
    print(f"{name:28s}", " | ".join(r))
print("--- q at A1 = 0.3/0.86/1.63 (sigma=1e-3, BS in)")
for name,(cJ,cN) in sc.items():
    print(f"{name:28s}", "  ".join(f"{perron(mat(A1,cJ,cN,1e-3,True,40)[0])[0]:.3g}" for A1 in (0.3,0.86,1.63)))
print("--- truncation check K=40 vs 120 (model-twist, A1=0.3, sig=1e-3):",
      round(perron(mat(0.3,0.15,0.146,1e-3,True,40)[0])[0],5), round(perron(mat(0.3,0.15,0.146,1e-3,True,120)[0])[0],5))
print("--- missing-block effect at sigma=0 no BS, model-twist A1=0.3: q(271 4x4 lump)=0.652 vs full:",
      round(perron(mat(0.3,0.15,0.146,0.0,False,40)[0])[0],4))
M,_=mat(0.3,0.15,0.146,0.0,False,40); print("    M[1,3] (1<-3 via xbar_-2) =",f"{M[1,3]:.3g}"," M[0,3] =",f"{M[0,3]:.3g}")
print("--- BS block sizes (A1=0.3 model-twist, sig=1e-3): diag delta_k|M|/gamma_k k=1..3:",
      [f"{delta(k)*Mabs*G(gam(k)-1e-3,0):.3g}" for k in (1,2,3)])
print("--- Z2 (radii) at model-twist A1=0.3 for sigma:")
for sig in (5e-4,1e-3,2e-3,3e-3):
    q,z,zz=Z2(0.3,0.15,0.146,sig)
    print(f"  sig={sig:g}: q={q:.3f} Z2={z:.3g} rows0..5={[round(float(x),3) for x in zz[:6]]} argmax_k={int(np.argmax(zz))} row40={float(zz[-1]):.3g}  Y_max=(1-q)^2/(4Z2)={(1-q)**2/(4*z) if q<1 else float('nan'):.3g}")
print("--- Perron weights (model-twist, A1=0.3, sig=1e-3), k=0..5:",np.round(perron(mat(0.3,0.15,0.146,1e-3,True,40)[0])[1][:6],4))
# floored weights: v'_k = max(v_k, th); Collatz-Wielandt q' = max_k (M v')_k / v'_k; Z2 over all rows
def Z2v(M,v,A1,cJ,cN,sig,Kmax=40):
    z=[sum(2*cN*v[l]**2 for l in range(1,Kmax+1))*Dw(2*sig/g1)/Dw2/v[0]]
    for k in range(1,Kmax+1):
        s=0.0
        for j in range(-Kmax,Kmax+1):
            l=k-j
            if j==0 or l==0 or abs(l)>Kmax: continue
            s+=cJ*(Cl(abs(j))+Cl(abs(l)))*v[abs(j)]*v[abs(l)]*G(gam(k)-sig,2*sig)/2
        z.append(s/v[k])
    return max(z)
print("--- floored Perron weights (Z2 finite uniformly in k)")
for (nm,cJ,cN,A1) in (("model-twist",0.15,0.146,0.3),("model-cancel",0.15,0.023,0.3),("model-twist",0.15,0.146,0.2)):
    for sig in (5e-4,1e-3):
        M,_=mat(A1,cJ,cN,sig,True,40); q,v=perron(M)
        for th in (0.02,0.05,0.1):
            vp=np.maximum(v,th); qp=max((M@vp)/vp); z=Z2v(M,vp,A1,cJ,cN,sig)
            print(f"  {nm} A1={A1} sig={sig:g} floor={th}: q'={qp:.3f} Z2={z:.3g} Ymax={(1-qp)**2/(4*z) if qp<1 else float('nan'):.3g}")
