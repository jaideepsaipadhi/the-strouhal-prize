# 203: LOCAL pinning constants (velocity duality, no harmonic projection), commutator constant C_chi, high-k sweep. IND float.
import numpy as np, sys
from scipy.linalg import eigh
TP=2*np.pi
def smooth(s): s=np.clip(s,0,1); return 3*s**2-2*s**3, 6*s*(1-s), 6-12*s
def layer_nodes(a,b,n=4000):
    x,w=np.polynomial.legendre.leggauss(64); e=np.linspace(a,b,n//64+1)
    r=(0.5*(e[1:]-e[:-1])[:,None]*x+0.5*(e[1:]+e[:-1])[:,None]).ravel(); ww=(0.5*(e[1:]-e[:-1])[:,None]*w).ravel(); return r,ww
def S_nodes(S,N):
    x,w=np.polynomial.legendre.leggauss(8); e=np.linspace(S[0],S[1],N+1)
    r=(0.5*(e[1:]-e[:-1])[:,None]*x+0.5*(e[1:]+e[:-1])[:,None]).ravel(); ww=(0.5*(e[1:]-e[:-1])[:,None]*w).ravel(); return r,ww
def pin_m(m,R,S,delta):
    """returns (a_m, beta_m): ||psi_m||_S <= a eps_m + beta ||u1_m||_{layers}"""
    if m==0:
        # v = Gt e_theta, Gt(r)=(1/r) int_r^R g s ds ; ramp at r=1 only
        N=300; rs,ws=S_nodes(S,N); W=TP*ws*rs
        # basis: g = indicator of cell c (8 nodes each). Build quadratic forms.
        nc=N; cell=np.repeat(np.arange(nc),8)
        M=np.zeros((nc,nc)); np.add.at(M,(cell,cell),W)  # ||g||^2 Gram (diagonal)
        # interior ||grad v||^2 over [1+delta,R]: region A=[1+delta,S0]: Gt=K/r ; region S: need Gt on S; beyond S: 0
        # K = int_S g s ds = <g,1>/(2pi) -> vector kv
        kv=np.zeros(nc); np.add.at(kv,cell,ws*rs)
        a0=1+delta

        # int_{a0}^{S0} (Gt'^2+Gt^2/r^2) r dr with Gt=K/r: Gt'=-K/r^2 -> 2K^2 int r^-3 dr = K^2 (a0^-2 - S0^-2)
        QA=TP*(a0**-2-S[0]**-2)*np.outer(kv,kv)
        # on S: Gt(r) = (1/r) sum_c g_c * int_{max(r,cell)}^{} s ds ; fine-grid evaluation
        rf,wf=S_nodes(S,N*4); edges=np.linspace(S[0],S[1],nc+1)
        # J[c](r)=int_{r}^{S1} 1_c(s) s ds
        lo=edges[:-1][None,:]; hi=edges[1:][None,:]; rr=rf[:,None]
        J=np.where(rr<=lo,(hi**2-lo**2)/2,np.where(rr>=hi,0.0,(hi**2-rr**2)/2))
        Gt=J/rr; gval=((rr>=lo)&(rr<hi)).astype(float)
        Gtd=-gval-Gt/rr
        Wf=TP*wf*rf
        QS=(Gtd*Wf[:,None]).T@Gtd+((Gt/rr)*Wf[:,None]).T@(Gt/rr)
        # layer [1,1+delta]: v = phi K/r
        rl,wl=layer_nodes(1,1+delta); f,fd,fdd=smooth((rl-1)/delta); fd=fd/delta
        g=f/rl; gd=fd/rl-f/rl**2
        q0=TP*np.sum(wl*rl*(gd**2+g**2/rl**2)); p0=TP*np.sum(wl*rl*((1-f)/rl)**2)
        Qa=QA+QS+q0*np.outer(kv,kv); Qb=p0*np.outer(kv,kv)
        Mg=M+1e-14*np.eye(nc)
        a=np.sqrt(eigh(Qa,Mg,eigvals_only=True)[-1]); b=np.sqrt(eigh(Qb,Mg,eigvals_only=True)[-1])
        return a,b
    # m>=1: Dirichlet Green's function, u_< = r^m - r^-m, u_> = (r/R)^m - (R/r)^m  (R finite) ; R=inf -> u_> = r^-m
    lR=np.log(R) if np.isfinite(R) else None
    def ul(r): return r**m-r**(-m), m*(r**(m-1)+r**(-m-1))
    def ug(r):
        if lR is None: return r**(-m), -m*r**(-m-1)
        return (r/R)**m-(R/r)**m, m*(r/R)**m/r+m*(R/r)**m/r
    # Wronskian p=r: C = r(ul ug' - ul' ug) constant
    r0=np.array([2.0]); a1,a2=ul(r0); b1,b2=ug(r0); C=(r0*(a1*b2-a2*b1))[0]
    rs,ws=S_nodes(S,200); W=TP*ws*rs
    rin=ug(rs)[0]/(TP*C); rout=ul(rs)[0]/(TP*C)   # representers (2-D inner product) of kappa_in, kappa_out
    Gm=np.array([[np.sum(W*rin*rin),np.sum(W*rin*rout)],[np.sum(W*rout*rin),np.sum(W*rout*rout)]])
    def lay(fun,a,b,inner):
        rl,wl=layer_nodes(a,b); d=(rl-1) if inner else (b-rl)
        f,fd,fdd=smooth(d/delta); fd=fd/delta*(1 if inner else -1); fdd=fdd/delta**2
        u,ud=fun(rl); udd=-ud/rl+m*m*u/rl**2  # homogeneous solution
        lap=2*ud*fd+u*(fdd+fd/rl)
        e=u*(1-f); ed=ud*(1-f)-u*fd
        return TP*np.sum(wl*rl*lap**2), TP*np.sum(wl*rl*(ed**2+m*m*e**2/rl**2))
    qi,pi_=lay(ul,1,1+delta,True)
    if lR is None: qo=po=0.0
    else: qo,po=lay(ug,R-delta,R,False)
    L=np.linalg.cholesky(Gm+1e-300*np.eye(2))
    A=L.T@np.diag([qi,qo])@L; B=L.T@np.diag([pi_,po])@L
    return np.sqrt(1+np.linalg.eigvalsh(A)[-1]), np.sqrt(max(np.linalg.eigvalsh(B)[-1],0))
def pin(R,S,delta,mmax=60):
    rows=[pin_m(m,R,S,delta) for m in range(0,mmax+1)]
    A=max(x[0] for x in rows); B=max(x[1] for x in rows)
    return A,B,rows
if __name__=="__main__":
    R=float(sys.argv[1]); S=(float(sys.argv[2]),float(sys.argv[3]))
    for delta in [0.01,0.03,0.1,0.3,1.0]:
        A,B,rows=pin(R,S,delta)
        print(f"delta={delta:5.2f} A*={A:8.4g} B*={B:8.4g} | m0 {rows[0][0]:.4g},{rows[0][1]:.4g} m1 {rows[1][0]:.4g},{rows[1][1]:.4g} m2 {rows[2][0]:.4g},{rows[2][1]:.4g} m10 {rows[10][0]:.4g},{rows[10][1]:.3g} m60 {rows[60][0]:.4g},{rows[60][1]:.3g}",flush=True)
