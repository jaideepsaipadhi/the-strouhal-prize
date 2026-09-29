# D1 (47 §5.3): Lambda-scan of the energy-gluing Schur product ||S||_T (exact and coercivity bound) in the 1-D model.
# Shows the cell-Peclet |U|/(nu Lam) control of S.  FLOAT, INDICATIVE.  ~1-3 min.
import numpy as np
nu=2/65
def S_only(R,dU,sig,M,B=120):
    Mbig=M+B; m=np.arange(-Mbig,Mbig+1); xi=m/R; n=len(m)
    d=1j*sig+nu*xi**2+1j*xi
    c=np.abs(m)<=M; t=~c
    L=np.diag(d).astype(complex)
    for s in (1,-1):
        idx=np.arange(n); j=idx-s; ok=(j>=0)&(j<n); L[idx[ok],j[ok]]+=1j*xi[idx[ok]]*dU/2
    # only the top-core / bottom-tail band couples (tridiagonal): restrict core to |m|>M-B for speed (exact: C needs all)
    Lcc=L[np.ix_(c,c)]; Lct=L[np.ix_(c,t)]; Ltc=L[np.ix_(t,c)]; Ltt=L[np.ix_(t,t)]
    X=np.linalg.solve(Lcc,Lct); B_=Ltc@X; S=np.linalg.solve(Ltt,B_); h=np.abs(xi[t])
    Lam=(M+1)/R; q=dU/R/(2*nu*Lam**2)
    return Lam,np.linalg.norm((h[:,None]*S)/h[None,:],2),np.linalg.norm((B_/h[:,None])/h[None,:],2)/(nu*(1-q))
print(" R  dU  | Lam  Peclet=1/(nu Lam) | ||S|| exact  coerc-bound")
for R,dU in ([] if len(__import__("sys").argv)>1 else [(20,1.0),(20,0.3),(20,0.1)]):
    for Lam in [2,4,8,16,32,64]:
        M=int(Lam*R)-1; a,s,b=S_only(R,dU,0.044,M)
        print(f"{R:3d} {dU:4.1f} | {a:5.1f}  {1/(nu*a):6.2f} | {s:9.3g}  {b:9.3g}",flush=True)

# zero-mean coefficient (polar-coordinate analogue: u_theta/r = -sin(theta)/r for uniform flow): U = dU cos(x/R)
if __name__=="__main__" and len(__import__('sys').argv)>1:
    import sys
    def S0(R,dU,M,B=120):
        Mbig=M+B; m=np.arange(-Mbig,Mbig+1); xi=m/R; n=len(m)
        L=np.diag(1j*0.044+nu*xi**2).astype(complex)
        for s in (1,-1):
            idx=np.arange(n); j=idx-s; ok=(j>=0)&(j<n); L[idx[ok],j[ok]]+=1j*xi[idx[ok]]*dU/2
        c=np.abs(m)<=M; t=~c
        Lcc=L[np.ix_(c,c)]; Lct=L[np.ix_(c,t)]; Ltc=L[np.ix_(t,c)]; Ltt=L[np.ix_(t,t)]
        B_=Ltc@np.linalg.solve(Lcc,Lct); S=np.linalg.solve(Ltt,B_); h=np.abs(xi[t]); Lam=(M+1)/R; q=dU/R/(2*nu*Lam**2)
        return Lam,np.linalg.norm((h[:,None]*S)/h[None,:],2),np.linalg.norm((B_/h[:,None])/h[None,:],2)/(nu*(1-q))
    print("zero-mean U = dU cos(x/R), R=20")
    for dU in [1.0,0.3]:
        for Lam in [4,8,16,32,64]:
            a,s,b=S0(20,dU,int(Lam*20)-1); print(f" dU={dU} Lam={a:5.1f} Pe=dU/(nu Lam)={dU/(nu*a):6.2f} | ||S|| {s:9.3g} coerc {b:9.3g}",flush=True)
