# asm_mprime_: phase-aware (integration-by-parts-in-x1) bound for m1,m2 = |d_Om^j M_k| (ASM_MPRIME.md).
# Closed-form arithmetic of PROVED formulas; reuses ASM_DTNM1 barriers (S_j) and closed-form L1 norms (N_j) for the remainder only. Seconds.
import numpy as np, math, sys
sys.path.insert(0,'/root/cyl/prod')
import asm_dtnm1_consts as C
nu,R,eps0,Wmax=C.nu,C.R,C.eps0,C.Wmax
def bound(k,Ra,Rb,N,Olo=0.35,Ohi=0.40,SS=None):
    d,E1,G1=C.norms(k,Olo,Ohi); sig=k*Olo; l=Rb-Ra; dd=Ra-R
    a1=4*Rb+nu*2*np.pi*Rb*(3/l+1/Ra); a2=2*np.pi*Rb
    S0=eps0; S1,S2=SS if SS else C.barriers(k,Rb)
    N0=E1*a1*S0+2*nu*G1*a2*S0; N1=E1*(k*N0+a1*S1)+2*nu*G1*a2*S1; N2=E1*(2*k*N1+a1*S2)+2*nu*G1*a2*S2
    T=lambda n: math.factorial(n)/(np.pi*dd**(n+1))        # sup |d1^n h|, r>=Ra
    U=lambda n: math.factorial(n+1)/(np.pi*dd**(n+2))      # sup |grad d1^n h|
    b=lambda S,n: S*(a1*T(n)+2*nu*a2*U(n))
    J0=T(N)*N0; J1=T(N)*N1; J2=T(N)*N2                    # remainders (crude L1)
    for n in range(N-1,-1,-1):                             # backward recursion
        J0n=(b(S0,n)+J0)/sig; J1n=(k*J0n+b(S1,n)+J1)/sig; J2n=(2*k*J1n+b(S2,n)+J2)/sig
        J0,J1,J2=J0n,J1n,J2n
    c=1/(2*np.pi*R)
    I0=S0*a1*c/sig; I1=(k*I0+S1*a1*c)/sig; I2=(2*k*I1+S2*a1*c)/sig   # constant part: exact mean identity
    area=(Rb**2-R**2)/(2*R)
    m1=Wmax*(S1*area+I1+J1); m2=Wmax*(S2*area+I2+J2)
    return m1,m2,dict(near1=Wmax*S1*area,const1=Wmax*I1,harm1=Wmax*J1,near2=Wmax*S2*area,const2=Wmax*I2,harm2=Wmax*J2,rem1=Wmax*T(N)*N1/sig**N)
if __name__=="__main__":
    for k in (1,2,3,4,6,8,16):
        best1=best2=None
        for Rb in np.linspace(102,200,50):
            SS=C.barriers(k,Rb)
            for fr in (0.25,0.5,0.75):
                Ra=R+fr*(Rb-R)
                for N in (1,2,4,6,8):
                    m1,m2,info=bound(k,Ra,Rb,N,SS=SS)
                    if best1 is None or m1<best1[0]: best1=(m1,Rb,Ra,N,info)
                    if best2 is None or m2<best2[0]: best2=(m2,Rb,Ra,N,info)
        i=best1[4]
        print(f"k={k:2d} m1<={best1[0]:.3g} (Rb={best1[1]:.0f},Ra={best1[2]:.0f},N={best1[3]}; near {i['near1']:.2g} const {i['const1']:.2g} harm {i['harm1']:.2g} rem {i['rem1']:.1e})   m2<={best2[0]:.3g} (Rb={best2[1]:.0f},N={best2[3]}; near {best2[4]['near2']:.2g} harm {best2[4]['harm2']:.2g})")
