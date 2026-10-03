# 271: smallest core size K_c such that the harmonics k > K_c contract (Perron root of the x̄_{±1}-coupled tail <= 1/2). IND.
import sys, numpy as np
from math import sqrt, pi, e, exp, log
nu=2/65; R=200.0; Om=float(sys.argv[1]) if len(sys.argv)>1 else 0.45660
lam=lambda k:(1-np.sqrt(1+4j*nu*k*Om))/(2*nu)
g1=4.75e-3 if Om>0.45 else 3.83e-3
gam=lambda k: g1 if k==1 else -lam(k).real
Cb=(pi/0.125)**0.25/sqrt(2); pre=Cb/sqrt(R); deta=0.71/sqrt(nu*R)
Cl=lambda l:pre*(abs(lam(l))+deta)
def G(a,b):
    if abs(a-b)<1e-14: return 1/(e*a)
    s=log(a/b)/(a-b); return (exp(-b*s)-exp(-a*s))/(a-b)
KMAX=400
def tail(Kc,a1,cJ):
    ks=np.arange(Kc+1,KMAX+1); n=len(ks); T=np.zeros((n,n))
    for i,k in enumerate(ks):
        g=G(gam(k),g1)
        if i>0:   T[i,i-1]=cJ*(Cl(1)+Cl(k-1))*a1*g
        if i<n-1: T[i,i+1]=cJ*(Cl(1)+Cl(k+1))*a1*g
    r=max(abs(np.linalg.eigvals(T))) if n>1 else 0
    back=cJ*(Cl(1)+Cl(Kc+1))*a1*G(gam(Kc),g1)          # tail -> core row K_c
    into=cJ*(Cl(1)+Cl(Kc))*a1*G(gam(Kc+1),g1)          # core K_c -> tail
    return r,back,into
for cJ in (0.15,0.21,1.0):
    for a1 in (0.3,0.86,1.63):
        for Kc in range(1,200):
            r,b,i=tail(Kc,a1,cJ)
            if r<=0.5: break
        print(f"cJ={cJ} A1={a1}: K_c={Kc} (tail Perron {r:.3f}; K_c<->K_c+1 couplings {b:.3g}/{i:.3g})")
