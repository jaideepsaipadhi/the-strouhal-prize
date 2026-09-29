"""Is cond(A)=e^{2 lam R_n} the OSEEN PROBLEM or MY SCALING? Ruiz-equilibrate and re-measure.
Also: is the manufactured W physically scaled? Report its own dynamic range."""
import numpy as np, scipy.sparse as sp, wvar, mmsw

def ruiz(A, it=30):
    A=A.tocsr().astype(complex); n=A.shape[0]
    dr=np.ones(n); dc=np.ones(n)
    for _ in range(it):
        r=np.sqrt(np.maximum(abs(A).max(axis=1).toarray().ravel(),1e-300))
        c=np.sqrt(np.maximum(abs(A).max(axis=0).toarray().ravel(),1e-300))
        A=sp.diags(1/r)@A@sp.diags(1/c); dr*=1/r; dc*=1/c
    return A,dr,dc

print("  Rn   cond(A)      cond(Ruiz A)   range(E)     range(|Wm|)  range(|om|)")
for Rn in (1.5,2.0,3.0,4.0):
    Nr,Nt=21,32
    a=wvar.Ann(Nr,Nt,Rn,2.0/50.0,0.4j)
    U1,U2,Om0,Om0r,Om0t=mmsw.base(a.R,a.T)
    M=a.assemble(U1,U2,Om0r,Om0t)
    ps,om,_,_,_,_,_=mmsw.manufactured(a.R,a.T)
    Wm=om/a.E
    S,_,_=ruiz(M)
    c0=np.linalg.cond(M.toarray()); c1=np.linalg.cond(S.toarray())
    f=lambda v: np.abs(v).max()/max(np.abs(v).min(),1e-300)
    print("  %4.1f  %.3e   %.3e    %.2e    %.2e    %.2e"%(Rn,c0,c1,f(a.E),f(Wm),f(om)))
