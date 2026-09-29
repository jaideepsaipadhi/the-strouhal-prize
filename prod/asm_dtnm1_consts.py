# asm_dtnm1_: closed-form evaluation of the m1/m2 bounds (ASM_DTNM1.md). Seconds. Pure arithmetic of proved formulas.
import numpy as np
from scipy.special import exp1
nu=0.04; R=100.0; eps0=101**-1.5; Wmax=np.sqrt(202.0)   # |g|<=eps0||g|| on r=R (Ŵ^3>=101^1.5); output weight <= sqrt(202)
def dk(k,Om):
    e=4*nu*k*Om; rs=np.sqrt((np.sqrt(1+e*e)+1)/2); return (rs-1)/(2*nu)
def kap(k,Om): return abs(np.sqrt(1+4j*nu*k*Om))/(2*nu)
def norms(k,Olo,Ohi):
    d=dk(k,Olo); ka=kap(k,Ohi); kl=1/(2*nu)
    E1=np.pi/(2*np.sqrt(2*nu*kl)*d)                       # ||E||_1 (|kappa|>=1/2nu in the sqrt)
    rs=np.pi*nu/4
    J=4*np.pi*np.sqrt(rs)+np.pi**1.5*np.sqrt(nu)*exp1(d*rs)  # int rho^{-1/2} e^{-d rho} A(rho) drho
    G1=(1/(2*nu)+ka)*E1*np.sqrt(ka/kl)/1.0                # |K0|/2nu + |kap||K1| main part (sqrt(pi/2|kap|) uses |kap|>=kl ... conservative)
    G1=(1/(2*nu)+ka)*E1 + (2*np.pi*nu)**-1*np.sqrt(np.pi/(2*kl))*ka*(3/(8*kl))*J
    return d,E1,G1
def barriers(k,Rb):
    best=None
    for beta in np.geomspace(1e-4,0.49/(2*nu),3000):
        tau=2/(beta*(1-2*nu*beta)); a=1-2*nu/tau
        # smallest delta' s.t. mu(tau(d-nu/R)-8nu)>=4a and (mu/2)(tau(d-nu/R)-4nu)>=1, mu=(1+d)/nu
        lo,hi=nu/R,50.0
        ok=lambda d:((1+d)/nu*(tau*(d-nu/R)-8*nu)>=4*a) and ((1+d)/(2*nu)*(tau*(d-nu/R)-4*nu)>=1)
        if not ok(hi): continue
        for _ in range(60):
            m=(lo+hi)/2; hi,lo=(m,lo) if ok(m) else (hi,m)
        cb=eps0*np.exp(2*beta*R); q=2*Rb+tau
        S1=k*cb/2*q; S2=k*k*cb/(4*a)*q*q
        if best is None or S1<best[0]: best=(S1,S2,beta)
    b2=None
    for beta in np.geomspace(1e-4,0.49/(2*nu),3000):
        tau=2/(beta*(1-2*nu*beta)); a=1-2*nu/tau; cb=eps0*np.exp(2*beta*R); q=2*Rb+tau
        S2=k*k*cb/(4*a)*q*q
        if b2 is None or S2<b2[0]: b2=(S2,beta)
    return best[0],b2[0]
def m12(k,Olo,Ohi,Ra,Rb):
    d,E1,G1=norms(k,Olo,Ohi); l=Rb-Ra
    a1=4*Rb + nu*2*np.pi*Rb*(3/l+1/Ra); a2=2*np.pi*Rb          # ||d1chi+nu Lap chi||_1, ||grad chi||_1 (smoothstep)
    S0=eps0; S1,S2=barriers(k,Rb)
    N0=E1*a1*S0+2*nu*G1*a2*S0
    N1=E1*(k*N0+a1*S1)+2*nu*G1*a2*S1
    N2=E1*(2*k*N1+a1*S2)+2*nu*G1*a2*S2
    Pm=(Rb+R)/(2*np.pi*R*(Rb-R)); area=(Rb**2-R**2)/(2*R)
    m1=Wmax*(S1*area+Pm*N1); m2=Wmax*(S2*area+Pm*N2)
    return dict(delta=d,Ldecay=1/d,E1=E1,G1=G1,N0=N0,N1=N1,N2=N2,S1=S1,S2=S2,m1=m1,m2=m2,near1=Wmax*S1*area,far1=Wmax*Pm*N1)
if __name__=="__main__":
    Olo,Ohi=0.35,0.40
    for Rb in (101,110,150,200):
        r=m12(1,Olo,Ohi,Rb-0.5 if Rb==101 else R+0.5*(Rb-R),Rb)
        print("Rb",Rb,{k:f"{v:.3g}" for k,v in r.items()})
    for k in (1,2,3,4,6,8):
        best=min((m12(k,Olo,Ohi,R+0.5*(Rb-R),Rb)for Rb in np.linspace(101,300,200)),key=lambda r:r['m1'])
        b2=min((m12(k,Olo,Ohi,R+0.5*(Rb-R),Rb)for Rb in np.linspace(101,300,200)),key=lambda r:r['m2'])
        print(f"k={k} delta={best['delta']:.4g} (1/delta={1/best['delta']:.4g}) m1<={best['m1']:.3g} [near {best['near1']:.2g} far {best['far1']:.2g}]  m2<={b2['m2']:.3g}")
