# 54 §5 (C6): zero-mean Schur rule check, 1-D model of 47 §5.3 (d1_glue1d_scan.py zm, identical operator), at Pe between
# 2.03 and 1.0; confirms Lam >= dU/(1.6 nu) gives the certifiable coercivity bound <= 0.5.  FLOAT, INDICATIVE.  ~1-2 min.
# Transfer to 2-D (54 §5): the 1-D bound carries 1/(nu(1-q_1D)) ~ 1/nu; the 2-D tail inverse is 1/(nu kappa), kappa=0.4655 (54 headline),
# so the certifiable 2-D bound is (1/kappa) x the 1-D column: need 1-D bound <= 0.5*kappa = 0.233.
import numpy as np
nu=2/65
def S0(R,dU,M,B=120):
    Mbig=M+B; m=np.arange(-Mbig,Mbig+1); xi=m/R; n=len(m)
    L=np.diag(1j*0.044+nu*xi**2).astype(complex)
    for s in (1,-1):
        idx=np.arange(n); j=idx-s; ok=(j>=0)&(j<n); L[idx[ok],j[ok]]+=1j*xi[idx[ok]]*dU/2
    c=np.abs(m)<=M; t=~c
    Lcc=L[np.ix_(c,c)]; Lct=L[np.ix_(c,t)]; Ltc=L[np.ix_(t,c)]; Ltt=L[np.ix_(t,t)]
    B_=Ltc@np.linalg.solve(Lcc,Lct); S=np.linalg.solve(Ltt,B_); h=np.abs(xi[t]); Lam=(M+1)/R; q=dU/R/(2*nu*Lam**2)
    return Lam,np.linalg.norm((h[:,None]*S)/h[None,:],2),np.linalg.norm((B_/h[:,None])/h[None,:],2)/(nu*(1-q))
print("zero-mean U = dU cos(x/R), R=20, dU=1")
for Lam in [16,17,18,19,20,21,22,24,26,28,30,32]:
    a,s,b=S0(20,1.0,int(Lam*20)-1); print(f" Lam={a:5.2f} dU/(nu Lam)={1/(nu*a):5.3f} | ||S|| exact {s:.3f}  coerc bound {b:.3f}",flush=True)
