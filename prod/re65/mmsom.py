"""MMS FOR THE om ANNULUS. psi and om manufactured INDEPENDENTLY, both O(1), both analytic, with
their own sources; boundary rows fed the EXACT residual of the manufactured fields so the test is of
the INTERIOR + WALL discretisation. Then a separate ABLATION run with exact Dirichlet at both ends,
to confirm (per closeout 22's method) that any failure is localised, not assumed."""
import numpy as np, scipy.sparse.linalg as spla, omann, steadyom

def base(R,T,defc=0.35):
    c,s=np.cos(T),np.sin(T)
    U1=(1-1/R**2)*c**2-(1+1/R**2)*s**2
    U2=(1-1/R**2)*c*s+(1+1/R**2)*s*c
    Om0r=-defc*np.exp(-(R-1))*np.sin(2*T); Om0t=2*defc*np.exp(-(R-1))*np.cos(2*T)
    return U1,U2,Om0r,Om0t

def fields(R,T):
    s=R-1.0; d=np.exp(-s/2)
    g=s**2*d; g1=d*(2*s-s**2/2); g2=d*(2-2*s+s**2/4)
    A=np.cos(2*T)+0.5*np.sin(T); A1=-2*np.sin(2*T)+0.5*np.cos(T); A2=-4*np.cos(2*T)-0.5*np.sin(T)
    ps=g*A; lps=(g2+g1/R)*A+(g/R**2)*A2
    B=np.sin(T)+0.3*np.cos(3*T); B1=np.cos(T)-0.9*np.sin(3*T); B2=-np.sin(T)-2.7*np.cos(3*T)
    h=d*(1+s); h1=d*(0.5-s/2); h2=d*(s/4-0.75)
    om=h*B; om_r=h1*B; om_t=h*B1; lom=(h2+h1/R)*B+(h/R**2)*B2
    ur=g*A1/R; ut=-g1*A
    return ps,lps,om,om_r,om_t,lom,ur,ut

def run(Nr,Nt,Rn,Re=50.0,lam_e=0.4j,dirichlet=False):
    nu=2.0/Re; a=omann.Ann(Nr,Nt,Rn,nu,lam_e); R,T=a.R,a.T
    U1,U2,Om0r,Om0t=base(R,T); M=a.assemble(U1,U2,Om0r,Om0t).tolil()
    ps,lps,om,om_r,om_t,lom,ur,ut=fields(R,T)
    Ur=U1*np.cos(T)+U2*np.sin(T); Ut=-U1*np.sin(T)+U2*np.cos(T)
    fO=nu*lom-Ur*om_r-Ut*om_t/R-lam_e*om-(ur*Om0r+ut*Om0t/R)
    fP=(R**2)*(lps+om)        # the psi row is multiplied through by r^2 on the log grid
    x=np.concatenate([ps.ravel(),om.ravel(),[0.0]]).astype(complex); n=a.n   # D appended (border)
    rhs=(M.tocsr())@x
    rp=rhs[:n].reshape(Nr,Nt).copy(); ro=rhs[n:2*n].reshape(Nr,Nt).copy()
    rp[1:Nr-1,:]=fP[1:Nr-1,:]; ro[1:Nr-1,:]=fO[1:Nr-1,:]
    if dirichlet:
        k=2*n; M.rows[k]=[k]; M.data[k]=[1.0]
        for j in range(Nt):
            for f,v in ((a.P,ps),(a.O,om)):
                for i in (0,Nr-1):
                    k=f(i,j); M.rows[k]=[k]; M.data[k]=[1.0]
            rp[0,j]=ps[0,j]; rp[Nr-1,j]=ps[Nr-1,j]; ro[0,j]=om[0,j]; ro[Nr-1,j]=om[Nr-1,j]
    sol=spla.spsolve(M.tocsc(),np.concatenate([rp.ravel(),ro.ravel(),[rhs[-1]]]))
    return (np.max(np.abs(sol[:n]-ps.ravel()))/np.max(np.abs(ps)),
            np.max(np.abs(sol[n:2*n]-om.ravel()))/np.max(np.abs(om)))

if __name__=='__main__':
    for lab,dd in (("production rows (Woods wall + local far field)",False),
                   ("ABLATION: exact Dirichlet at both ends",True)):
        print("\n=== %s ==="%lab)
        for Rn in (2.0,4.0,8.0):
            prev=None; print("  R_n = %.1f"%Rn)
            for (Nr,Nt) in ((21,32),(41,64),(81,128),(161,256)):
                ep,eo=run(Nr,Nt,Rn,dirichlet=dd); e=max(ep,eo)
                print("     Nr=%4d Nt=%4d   err(psi) %.3e  err(om) %.3e   order %s"
                      %(Nr,Nt,ep,eo,("%.2f"%np.log2(prev/e)) if prev else " -- ")); prev=e
