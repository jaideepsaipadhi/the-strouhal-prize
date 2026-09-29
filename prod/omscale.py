"""THE psi-W COUPLING: which scaling, and does iterative refinement rescue it?

STRUCTURE. Unknowns (psi, W), om = E W, E = e^{lam x1}.
  psi row : Delta psi + E W = 0                      -> coupling entry E
  W row   : L_W W - (1/E)(u.grad Om_0) = 0           -> coupling entry 1/E
  DtN row : d_r W - S W = 0                          -> S exact, O(1)-conditioned
Column-scaling W -> om = E W makes BOTH coupling blocks O(1) and turns E L_W E^{-1} into L_om (the
UNCONJUGATED operator) -- but turns the DtN row into M_+ S M_-, cond e^{2 lam Rn}. The two rows demand
OPPOSITE diagonal scalings. Ruiz balances row and column norms and therefore lands on the GEOMETRIC MEAN,
e^{lam Rn}. That is the prediction under test here.

THE FIX under test: the ill-conditioning is DIAGONAL, so it is benign in a COMPONENTWISE sense -- the
huge/tiny components do not mix. Iterative refinement is the standard cure for exactly that."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, wvar, mmsw
from mmsw2 import ruiz

def fields(R,T,lam):
    s=R-1.0; d=np.exp(-s/2)
    g=s**2*d; g1=d*(2*s-s**2/2); g2=d*(2-2*s+s**2/4)
    A=np.cos(2*T)+0.5*np.sin(T); A2=-4*np.cos(2*T)-0.5*np.sin(T)
    ps=g*A; lps=(g2+g1/R)*A+(g/R**2)*A2
    B=np.sin(T)+0.3*np.cos(3*T); B1=np.cos(T)-0.9*np.sin(3*T); B2=-np.sin(T)-2.7*np.cos(3*T)
    q=np.exp(-lam*(R-1.0)); h=q*(1+s)*d; h1=q*d*((0.5-s/2)-lam*(1+s))
    h2=q*d*((s/4-0.75)-lam*(1-s)+lam*lam*(1+s))
    W=h*B; W_r=h1*B; W_t=h*B1; lW=(h2+h1/R)*B+(h/R**2)*B2
    E=np.exp(lam*R*np.cos(T)); Er=lam*np.cos(T); Et=-lam*R*np.sin(T)
    om=E*W; om_r=E*(W_r+Er*W); om_t=E*(W_t+Et*W)
    lom=E*(lW+2*(Er*W_r+Et*W_t/R**2)+W*(Er**2+Et**2/R**2))
    ur=g*(-2*np.sin(2*T)+0.5*np.cos(T))/R; ut=-g1*A
    return ps,lps,W,om,om_r,om_t,lom,ur,ut

def system(Nr,Nt,Rn,Re=50.0,lam_e=0.4j):
    nu=2.0/Re; a=wvar.Ann(Nr,Nt,Rn,nu,lam_e); lam=a.lam
    R,T,E=a.R,a.T,a.E
    U1,U2,Om0,Om0r,Om0t=mmsw.base(R,T); M=a.assemble(U1,U2,Om0r,Om0t)
    ps,lps,W,om,om_r,om_t,lom,ur,ut=fields(R,T,lam)
    Ur=U1*np.cos(T)+U2*np.sin(T); Ut=-U1*np.sin(T)+U2*np.cos(T)
    fW=(nu*lom-Ur*om_r-Ut*om_t/R-lam_e*om-(ur*Om0r+ut*Om0t/R))/E
    fP=lps+om
    x=np.concatenate([ps.ravel(),W.ravel()]).astype(complex)
    rhs=M@x; n=a.n
    rp=rhs[:n].reshape(Nr,Nt).copy(); rw=rhs[n:].reshape(Nr,Nt).copy()
    rp[1:Nr-1,:]=fP[1:Nr-1,:]; rw[1:Nr-1,:]=fW[1:Nr-1,:]
    return M,np.concatenate([rp.ravel(),rw.ravel()]),x,a

def solve(M,b,mode,refine=0):
    n2=M.shape[0]
    if mode=='none': dr=np.ones(n2); dc=np.ones(n2); S=M.tocsc()
    elif mode=='ruiz': S,dr,dc=ruiz(M)
    elif mode=='omega':
        n=n2//2; a=CUR; Ev=a.E.ravel()
        dr=np.concatenate([np.ones(n),Ev]); dc=np.concatenate([np.ones(n),1.0/Ev])
        S=(sp.diags(dr)@M@sp.diags(dc)).tocsc()
    lu=spla.splu(S); y=lu.solve(dr*b)
    for _ in range(refine):                     # iterative refinement in the SCALED system
        y=y+lu.solve(dr*b-S@y)
    return dc*y

print("psi-W COUPLING: scaling x refinement.  Re=50, lam_e=0.4i, physically scaled manufactured fields")
print("  errors are COMPONENTWISE relative (max_i |e_i|/(|x_i|+eps*max|x|)), which is the right metric")
print("  for a diagonally ill-conditioned system.\n")
for Rn in (2.0,4.0,8.0):
    print("  R_n = %.1f   (e^{lam Rn} = %.1e,  e^{2 lam Rn} = %.1e)"%(Rn,np.exp(12.5*Rn),np.exp(25*Rn)))
    for mode in ('ruiz','omega'):
        for ref in (0,3):
            prev=None; row=[]
            for (Nr,Nt) in ((21,32),(41,64),(81,128)):
                M,b,x,a=system(Nr,Nt,Rn); globals()['CUR']=a
                s=solve(M,b,mode,ref)
                den=np.abs(x)+1e-16*np.abs(x).max()
                e=np.max(np.abs(s-x)/den)
                row.append((Nr,e,("%.2f"%np.log2(prev/e)) if prev else "--")); prev=e
            print("    %-6s refine=%d : "%(mode,ref)+"  ".join("Nr=%d %.2e (o %s)"%r for r in row))
    print()
