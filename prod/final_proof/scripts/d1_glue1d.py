# D1 (47 §5): 1-D periodic test of the ENERGY-tail gluing (exact Galerkin core C + exact coercive tail inverse),
# same model as 37 §5 / spatial_tail_1d.py: x in [0,2piR), L u = i sig u - nu u'' + (U u)',  U = 1 + dU cos(x/R).
# Core: Fourier |m|<=M, measured in l1 (Wiener, a sup-type proxy).  Tail: |m|>M in H1 (energy), data H^-1.
# Z0 = max(kappa_ct/theta_T, ||S||_T),  S = L_tt^-1 L_tc C L_ct  (47 §5).  FLOAT, INDICATIVE.  <1 min.
import numpy as np
nu=2/65
def run(R,dU,sig,M,Mbig=None):
    Mbig=Mbig or M+120
    m=np.arange(-Mbig,Mbig+1); xi=m/R; n=len(m)
    # (U u)' in Fourier: i xi_m * (u_m + dU/2 (u_{m-1}+u_{m+1}))
    L=np.diag(1j*sig+nu*xi**2+1j*xi).astype(complex)
    for s in (1,-1):
        idx=np.arange(n); j=idx-s; ok=(j>=0)&(j<n)
        L[idx[ok],j[ok]]+=1j*xi[idx[ok]]*dU/2
    c=np.abs(m)<=M; t=~c
    Lcc=L[np.ix_(c,c)]; Lct=L[np.ix_(c,t)]; Ltc=L[np.ix_(t,c)]; Ltt=L[np.ix_(t,t)]
    Cc=np.linalg.inv(Lcc)
    h=np.abs(xi[t])                       # H1 weight of tail modes (|xi|>0 on tail)
    Lam=(M+1)/R; G=dU/R; q=G/(2*nu*Lam**2)  # 1-D: Re<(Uu)',u> = 1/2<U'u,u>
    # kappa_ct : T(H1) -> core(l1): columns scaled 1/h; l2->l1 norm <= sum_i ||row_i||_2
    K=Cc@Lct/ h[None,:]
    kct=np.sum(np.linalg.norm(K,axis=1))
    # S on T (H1 -> H1): D_h S D_h^-1
    S=np.linalg.solve(Ltt,Ltc@(Cc@Lct))
    Sh=(h[:,None]*S)/h[None,:]
    nS=np.linalg.norm(Sh,2)
    # coercivity bound for S: ||L_tt^-1||_{H^-1->H1} <= 1/(nu(1-q)); ||L_tc C L_ct||_{H1->H^-1}
    B=(Ltc@(Cc@Lct)); Bh=(B/h[:,None])/h[None,:]
    nS_bd=np.linalg.norm(Bh,2)/(nu*(1-q)) if q<1 else np.inf
    # exact ||L_tt^-1||_{H^-1->H1}
    Ti=np.linalg.inv(Ltt); nT=np.linalg.norm(h[:,None]*Ti*h[None,:],2)
    return Lam,q,kct,nS,nS_bd,nT,1/(nu*(1-q)) if q<1 else np.inf
print(" R    dU   sig    M/R |  Lam    q_E  | kappa_ct | ||S||_T exact  coerc-bound | ||Ltt^-1|| exact  1/(nu(1-q))")
for R,dU,sig,MRs in [(5,0.3,0.437,[8,16,32]),(5,0.3,0.044,[8,16,32]),(1,0.3,0.437,[16,32,64]),(20,1.0,0.044,[2,4,6]),(100,1.0,0.437,[1.75,2.5,3.5])]:
    for MR in MRs:
        M=int(round(MR*R)); r=run(R,dU,sig,M)
        print(f"{R:4d} {dU:4.1f} {sig:5.3f} {MR:5.2f} | {r[0]:6.2f} {r[1]:6.3f} | {r[2]:8.3g} | {r[3]:9.3g}  {r[4]:9.3g}   | {r[5]:9.3g}  {r[6]:9.3g}")
