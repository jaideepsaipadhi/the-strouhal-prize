# 37 §5: 1-D periodic model of core + spatial tail (FLOAT, INDICATIVE). < 60 s.
# L u = -nu u'' + U(x) u' + i sig u on the circle of length 2 pi R,  U = U0 + dU cos(x/R).
# Core: Fourier |n| <= M (Galerkin), C = J (Pi L Pi)^-1 Pi.  Tail parametrices:
#   A_naive  = C + Tdiag (I - Pi),    Tdiag = diag 1/(nu xi^2 + i sig + i U0 xi)   (mean drift, 33 (b))
#   A_frz    = C + Tfrz (I - Pi),     Tfrz  = frozen-local symbol 1/(nu xi^2+i sig+i U(x) xi) (no high-pass)
#   A_ST     = C + T_L (I - L C),     T_L   = frozen-local with high-pass phi(xi/Lam)  (37 Lemma ST)
# Reported: Z0 = ||I - A L||_{sup->sup} on a band-limited grid (max abs row sum in physical space).
import numpy as np, time, sys
nu=2/65
def run(R,dU,sig,M,Lam,U0=1.0,Ng=1024):
    L=2*np.pi*R; x=np.arange(Ng)*L/Ng; n=np.fft.fftfreq(Ng,d=1.0/Ng); xi=n/R
    F=np.fft.fft(np.eye(Ng),axis=0); Fi=np.fft.ifft(np.eye(Ng),axis=0)
    U=U0+dU*np.cos(x/R)
    D=Fi@np.diag(1j*xi)@F
    Lp=(-nu*(Fi@np.diag(-xi**2)@F) + np.diag(U)@D + 1j*sig*np.eye(Ng))   # physical-space matrix
    Lh=F@Lp@Fi                                                            # Fourier-space matrix
    core=np.abs(n)<=M; idx=np.where(core)[0]
    Pi_h=np.diag(core.astype(float))
    Cc=np.zeros((Ng,Ng),complex); Cc[np.ix_(idx,idx)]=np.linalg.inv(Lh[np.ix_(idx,idx)])
    C=Fi@Cc@F; Pi=Fi@Pi_h@F; I=np.eye(Ng)
    E=np.exp(1j*np.outer(x,xi))/Ng                                         # u(x)=sum_xi E[x,xi] (F u)[xi]
    def Tfrozen(phi):
        m=phi[None,:]/(nu*xi[None,:]**2+1j*sig+1j*U[:,None]*xi[None,:])
        return (E*m)@F
    Td=Fi@np.diag(1.0/(nu*xi**2+1j*sig+1j*U0*xi))@F
    Tf=Tfrozen(np.ones(Ng))
    ph=-np.expm1(-(xi/Lam)**4); TL=Tfrozen(ph)
    nrm=lambda A: np.abs(A).sum(axis=1).max()
    Zn=nrm(I-(C+Td@(I-Pi))@Lp); Zf=nrm(I-(C+Tf@(I-Pi))@Lp); Zs=nrm(I-(C+TL@(I-Lp@C))@Lp)
    kap=nrm(C@Lp@(I-Pi)); Snrm=Fi@np.diag(np.exp(-(xi/Lam)**4))@F
    kS=nrm(Snrm@C@Lp@(I-Pi))
    return Zn,Zf,Zs,kap,kS,nrm(C)
if __name__=="__main__":
    t0=time.time()
    print("#  R   dU   sig    M  M/R  Lam | Z0 naive  Z0 frozen  Z0 ST | kappa=|CL(I-Pi)|  |S C L(I-Pi)|  |C|")
    for (R,dU,sig) in [(5,0.3,0.437),(5,0.3,0.0437),(1,0.3,0.437),(20,0.3,0.437)]:
        for M in ([40,80,160] if R>=5 else [16,32,64]):
            Lam=M/R/2.46/1.2
            r=run(R,dU,sig,M,Lam)
            print(f"{R:4} {dU:4} {sig:6.4f} {M:4} {M/R:5.1f} {Lam:5.2f} | {r[0]:8.3f} {r[1]:9.3f} {r[2]:7.3f} | {r[3]:8.3f} {r[4]:10.3f} {r[5]:9.2f}",flush=True)
    print("time %.1f"%(time.time()-t0))
