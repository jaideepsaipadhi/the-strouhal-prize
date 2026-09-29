"""MMS FOR THE W-VARIABLE ANNULUS.

THE TEST IS NON-TRIVIAL BY CONSTRUCTION. The assembly uses the CONJUGATED coefficients
a = e_1 - u and z_0 = lam(1/2 - u_1) - lam_e, derived by hand; the manufactured source is built from the
UNCONJUGATED operator and divided by E:
        f = (1/E)[ nu Delta om - u.grad om - lam_e om - u_pert.grad Om_0 ].
If the conjugation algebra is wrong, the two disagree and the order collapses. Analytic derivatives
throughout for the manufactured fields; the base flow is shared between matrix and source."""
import numpy as np, scipy.sparse.linalg as spla, wvar

def manufactured(R,T):
    s=R-1.0; E=np.exp(-s/2)
    g=s**2*E; g1=E*(2*s-s**2/2); g2=E*(2-2*s+s**2/4); g3=E*(-3+1.5*s-s**2/8); g4=E*(3-s+s**2/16)
    A=np.cos(2*T)+0.5*np.sin(T); A1=-2*np.sin(2*T)+0.5*np.cos(T); A2=-4*np.cos(2*T)-0.5*np.sin(T)
    A3=8*np.sin(2*T)-0.5*np.cos(T); A4=16*np.cos(2*T)+0.5*np.sin(T)
    ps=g*A
    P=g2+g1/R; Q=g/R**2
    P1=g3+g2/R-g1/R**2; Q1=g1/R**2-2*g/R**3
    P2=g4+g3/R-2*g2/R**2+2*g1/R**3; Q2=g2/R**2-4*g1/R**3+6*g/R**4
    om=-(P*A+Q*A2); om_r=-(P1*A+Q1*A2); om_t=-(P*A1+Q*A3)
    lom=-((P2+P1/R)*A+(Q2+Q1/R+P/R**2)*A2+(Q/R**2)*A4)
    ur=g*A1/R; ut=-g1*A
    return ps,om,om_r,om_t,lom,ur,ut

def base(R,T,defc=0.35):
    c,s=np.cos(T),np.sin(T)
    U1=(1-1/R**2)*c**2-(1+1/R**2)*s**2   # cartesian u_1 of potential flow
    U2=(1-1/R**2)*c*s+(1+1/R**2)*s*c
    Om0=defc*np.exp(-(R-1))*np.sin(2*T)                       # smooth, analytic
    Om0r=-defc*np.exp(-(R-1))*np.sin(2*T)
    Om0t=2*defc*np.exp(-(R-1))*np.cos(2*T)
    return U1,U2,Om0,Om0r,Om0t

def run(Nr,Nt,Rn=4.0,Re=50.0,lam_e=0.4j):
    nu=2.0/Re; a=wvar.Ann(Nr,Nt,Rn,nu,lam_e); lam=a.lam
    R,T,E=a.R,a.T,a.E
    U1,U2,Om0,Om0r,Om0t=base(R,T)
    M=a.assemble(U1,U2,Om0r,Om0t)
    ps,om,om_r,om_t,lom,ur,ut=manufactured(R,T)
    Wm=om/E
    Ur=U1*np.cos(T)+U2*np.sin(T); Ut=-U1*np.sin(T)+U2*np.cos(T)
    f=(nu*lom - Ur*om_r - Ut*om_t/R - lam_e*om - (ur*Om0r+ut*Om0t/R))/E
    x=np.concatenate([ps.ravel(),Wm.ravel()]).astype(complex)
    rhs=M@x
    n=a.n
    rp=rhs[:n].reshape(Nr,Nt).copy(); rw=rhs[n:].reshape(Nr,Nt).copy()
    rp[1:Nr-1,:]=0.0; rw[1:Nr-1,:]=f[1:Nr-1,:]
    sol=spla.spsolve(M.tocsc(), np.concatenate([rp.ravel(),rw.ravel()]))
    ep=np.max(np.abs(sol[:n]-ps.ravel()))/np.max(np.abs(ps))
    ew=np.max(np.abs(sol[n:]-Wm.ravel()))/np.max(np.abs(Wm))
    cond=np.linalg.cond(M.toarray()) if 2*n<=3000 else np.nan
    return ep,ew,cond

print("MMS, W-variable annulus (exact per-mode DtN, Woods wall).  Re=50, lam_e=0.4i")
for Rn in (2.0,4.0):
    print("  R_n = %.1f   (e^{2 lam R_n} = %.1e)" % (Rn, np.exp(2*12.5*Rn)))
    prev=None
    for (Nr,Nt) in ((21,32),(41,64),(81,128),(161,256)):
        ep,ew,cd=run(Nr,Nt,Rn=Rn)
        e=max(ep,ew); o=("%.2f"%np.log2(prev/e)) if prev else " -- "
        print("     Nr=%4d Nt=%4d   err(psi) %.3e  err(W) %.3e   order %s   cond %.2e"%(Nr,Nt,ep,ew,o,cd))
        prev=e
