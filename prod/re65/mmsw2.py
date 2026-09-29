"""MMS FOR THE W-VARIABLE ANNULUS -- REPAIRED.

TWO DEFECTS IN mmsw.py, both mine, neither in the mathematics:
 (1) The manufactured solution set Wm = om/E with om a plain O(1) trig field, so the MANUFACTURED W
     spanned e^{2 lam R_n} -- an unphysical field. A physical om ~ e^{lam(x1-r)} makes W ~ e^{-lam r},
     UNIFORM in theta. The old test demanded resolution of components 1e21 below the max and then
     normalised the error by the max. It could not have passed.
 (2) The operator carried E = e^{lam x1} explicitly on the psi-W coupling column and the Woods row, so
     cond(A) was a SCALING artefact. Ruiz equilibration removes 1e27 of it at R_n = 4.

HERE: psi and W are manufactured INDEPENDENTLY, both O(1), both analytic; om = E W (so om carries the
physical range, as it must). The source for the W row is built from the UNCONJUGATED operator acting on
om and divided by E -- so the conjugation algebra is still what is under test. The psi row gets its own
source (Delta psi + om), which decouples the two fields and costs the test nothing.
The solve is Ruiz-equilibrated."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, wvar, mmsw

def ruiz(A, it=40):
    A=A.tocsr().astype(complex); n=A.shape[0]; dr=np.ones(n); dc=np.ones(n)
    for _ in range(it):
        r=np.sqrt(np.maximum(abs(A).max(axis=1).toarray().ravel(),1e-300))
        c=np.sqrt(np.maximum(abs(A).max(axis=0).toarray().ravel(),1e-300))
        A=sp.diags(1/r)@A@sp.diags(1/c); dr*=1/r; dc*=1/c
    return A.tocsc(),dr,dc

def fields(R,T,lam):
    """psi, W both O(1) and analytic; om = E W with analytic derivatives."""
    s=R-1.0; d=np.exp(-s/2)
    # --- psi ---
    g=s**2*d; g1=d*(2*s-s**2/2); g2=d*(2-2*s+s**2/4)
    A=np.cos(2*T)+0.5*np.sin(T); A2=-4*np.cos(2*T)-0.5*np.sin(T)
    ps=g*A; lps=(g2+g1/R)*A+(g/R**2)*A2
    # --- W (O(1), no exponential) ---
    B=np.sin(T)+0.3*np.cos(3*T); B1=np.cos(T)-0.9*np.sin(3*T); B2=-np.sin(T)-2.7*np.cos(3*T)
    h=d*(1+s); h1=d*(0.5-s/2); h2=d*(s/4-0.75)
    W=h*B; W_r=h1*B; W_t=h*B1
    lW=(h2+h1/R)*B+(h/R**2)*B2
    # --- om = E W,  E = exp(lam R cos T) ---
    E=np.exp(lam*R*np.cos(T)); Er=lam*np.cos(T); Et=-lam*R*np.sin(T)   # (log E)_r, (log E)_theta
    om=E*W; om_r=E*(W_r+Er*W); om_t=E*(W_t+Et*W)
    # Delta(E W) = E[ lW + 2(Er W_r + Et W_t/R^2) + W*(Er^2+Et^2/R^2 + lE) ], lE = Delta log E + |grad log E|^2
    lE=lam*np.cos(T)/R + (-lam*R*np.cos(T))/R**2          # Delta(lam R cos T) = 0 exactly; keep explicit:
    lE=0.0                                                 # Delta(lam x1)=0
    lom=E*(lW + 2*(Er*W_r+Et*W_t/R**2) + W*(Er**2+Et**2/R**2))
    # perturbation velocity from psi
    ur=g*(-2*np.sin(2*T)+0.5*np.cos(T))/R; ut=-g1*A
    return ps,lps,W,om,om_r,om_t,lom,ur,ut

def run(Nr,Nt,Rn=4.0,Re=50.0,lam_e=0.4j):
    nu=2.0/Re; a=wvar.Ann(Nr,Nt,Rn,nu,lam_e); lam=a.lam
    R,T,E=a.R,a.T,a.E
    U1,U2,Om0,Om0r,Om0t=mmsw.base(R,T)
    M=a.assemble(U1,U2,Om0r,Om0t)
    ps,lps,W,om,om_r,om_t,lom,ur,ut=fields(R,T,lam)
    Ur=U1*np.cos(T)+U2*np.sin(T); Ut=-U1*np.sin(T)+U2*np.cos(T)
    fW=(nu*lom - Ur*om_r - Ut*om_t/R - lam_e*om - (ur*Om0r+ut*Om0t/R))/E
    fP=lps+om
    x=np.concatenate([ps.ravel(),W.ravel()]).astype(complex)
    rhs=M@x; n=a.n
    rp=rhs[:n].reshape(Nr,Nt).copy(); rw=rhs[n:].reshape(Nr,Nt).copy()
    rp[1:Nr-1,:]=fP[1:Nr-1,:]; rw[1:Nr-1,:]=fW[1:Nr-1,:]
    b=np.concatenate([rp.ravel(),rw.ravel()])
    S,dr,dc=ruiz(M)
    y=spla.spsolve(S, dr*b); sol=dc*y
    ep=np.max(np.abs(sol[:n]-ps.ravel()))/np.max(np.abs(ps))
    ew=np.max(np.abs(sol[n:]-W.ravel()))/np.max(np.abs(W))
    cd=np.linalg.cond(S.toarray()) if 2*a.n<=3000 else np.nan
    return ep,ew,cd

if __name__=='__main__':
    print("MMS (repaired), W-variable annulus.  Re=50, lam_e=0.4i,  Ruiz-equilibrated solve")
    for Rn in (2.0,4.0,8.0):
        print("  R_n = %.1f"%Rn); prev=None
        for (Nr,Nt) in ((21,32),(41,64),(81,128),(161,256)):
            ep,ew,cd=run(Nr,Nt,Rn=Rn); e=max(ep,ew)
            print("     Nr=%4d Nt=%4d   err(psi) %.3e  err(W) %.3e   order %s   cond %.2e"
                  %(Nr,Nt,ep,ew,("%.2f"%np.log2(prev/e)) if prev else " -- ",cd))
            prev=e
