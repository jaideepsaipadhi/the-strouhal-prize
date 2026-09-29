# asm_dtnm1_: m1,m2 per k with the (a) closed-form [PROVED formula] and (b) sharp-quadrature [INDICATIVE] E-norms. Seconds.
import numpy as np, asm_dtnm1_consts as C, asm_dtnm1_consts2 as D
nu,R,eps0,Wmax=C.nu,C.R,C.eps0,C.Wmax
def bar(k,Rb):
    beta=np.geomspace(1e-4,5,4000); tau=2/(beta*(1-2*nu*beta)); a=1-2*nu/tau
    cb=eps0*np.exp(np.minimum(2*beta*R,600)); q=2*Rb+tau
    # delta'=1 always satisfies the mu-conditions here if tau*(1-nu/R)>=8nu+4a*nu/2 ; check
    ok=((2/nu)*(tau*(1-nu/R)-8*nu)>=4*a)&((1/nu)*(tau*(1-nu/R)-4*nu)>=1)
    S1=np.where(ok,k*cb/2*q,np.inf); S2=np.where(ok,k*k*cb/(4*a)*q*q,np.inf)
    return S1.min(),S2.min()
def m12(k,E1,G2,Rb):
    Ra=R+0.5*(Rb-R); l=Rb-Ra
    a1=4*Rb+nu*2*np.pi*Rb*(3/l+1/Ra); a2=2*np.pi*Rb
    S1,S2=bar(k,Rb); S0=eps0
    N0=E1*a1*S0+G2*a2*S0; N1=E1*(k*N0+a1*S1)+G2*a2*S1; N2=E1*(2*k*N1+a1*S2)+G2*a2*S2
    Pm=(Rb+R)/(2*np.pi*R*(Rb-R)); ar=(Rb**2-R**2)/(2*R)
    return Wmax*(S1*ar+Pm*N1),Wmax*(S2*ar+Pm*N2)
for k in range(1,9):
    d,e,g=D.gradE1(k,0.35,0.40); _,E1,G1=C.norms(k,0.35,0.40)
    Rbs=np.linspace(101,400,300)
    pa=[m12(k,E1,2*nu*G1,Rb) for Rb in Rbs]; pb=[m12(k,e,2*nu*g,Rb) for Rb in Rbs]
    print(f"k={k} 1/delta={1/d:6.1f}  (a) m1<={min(p[0] for p in pa):.3g} m2<={min(p[1] for p in pa):.3g}   (b) m1<={min(p[0] for p in pb):.3g} m2<={min(p[1] for p in pb):.3g}")
