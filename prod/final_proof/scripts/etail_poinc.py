# 54 (C4): tail Poincare constants for the ACTUAL energy tail (u = curl psi, psi in (1-xi^2)^3 P_n^{(3,3)} bubbles, n>=n0).
# PROVED lower bound (54 §3):  Lam1_e >= sqrt( (ra/rb) n0(n0+1)/a^2 + m^2/rb^2 )   (bubble modes, |m|<=M_e)
# checked against Rayleigh-Ritz (upper bound on the inf => INDICATIVE) for
#   level 1: ||grad u||/||u|| = ||omega||/||u||,   level 2: ||Delta u||/||grad u|| = ||grad omega||/||omega||.
# FLOAT.  ~10 s.
import numpy as np
from numpy.polynomial import legendre as Lg
from scipy.special import eval_jacobi
xq,wq=Lg.leggauss(400)
def basis(n0,K):
    B=[]
    for n in range(n0,n0+K):
        f=(1-xq**2)**3*eval_jacobi(n,3,3,xq); f/=np.sqrt(np.sum(wq*f*f))
        c=Lg.legfit(xq,f,n+6)       # exact: degree n+6
        B.append(c)
    return B
def quot(ra,rb,n0,m,K=60):
    a=(rb-ra)/2; c0=(ra+rb)/2; r=c0+a*xq; W=wq*r*a
    B=basis(n0,K); P=[];D1=[];D2=[];D3=[]
    for c in B:
        P.append(Lg.legval(xq,c)); d=Lg.legder(c)
        D1.append(Lg.legval(xq,d)/a); d=Lg.legder(d); D2.append(Lg.legval(xq,d)/a**2); d=Lg.legder(d); D3.append(Lg.legval(xq,d)/a**3)
    P,D1,D2,D3=map(np.array,(P,D1,D2,D3))
    om=D2+D1/r-m*m*P/r**2
    omp=D3+D2/r-D1/r**2-m*m*D1/r**2+2*m*m*P/r**3
    G=lambda X,Y: (X*W)@Y.T
    A=G(D1,D1)+m*m*G(P/r,P/r); Bm=G(om,om); C=G(omp,omp)+m*m*G(om/r,om/r)
    from scipy.linalg import eigh
    l1=np.sqrt(eigh(Bm,A,eigvals_only=True)[0]); l2=np.sqrt(eigh(C,Bm,eigvals_only=True)[0])
    pr=np.sqrt((ra/rb)*n0*(n0+1)/a**2+m*m/rb**2)
    return pr,l1,l2
print(" element     n0   m  | Lam1 PROVED  Lam1 RR   ratio | Lam2 RR  Lam2/Lam1RR")
for ra,rb in [(1,1.5),(1.5,2.5),(4,12),(28,36),(92,100)]:
    for n0 in [5,10,20,40]:
        for m in [0,3,20]:
            pr,l1,l2=quot(ra,rb,n0,m)
            print(f"[{ra:4g},{rb:4g}] {n0:3d} {m:3d}  | {pr:9.4g}  {l1:9.4g}  {pr/l1:5.3f} | {l2:8.4g}  {l2/l1:5.3f}",flush=True)
