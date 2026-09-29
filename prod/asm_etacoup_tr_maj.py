# asm_etacoup_tr: closed-form monotone majorants of M0_k, M1_k, S_k (ASM_ETACOUP_TR.md sec 2). Formula evaluation only.
from math import *
nu,Om,beta=0.04,0.3825,1/(2*0.04)-1.5
def maj(k,R):
    kap=complex(1,4*nu*k*Om)**0.5/(2*nu); a=kap.real; c=a-1/(2*nu); K=abs(kap); d=abs(1/(2*nu)-kap)
    J=lambda al: sqrt(2)*(gamma(al+1)*c**(-al-1)+gamma(al+2.5)*c**(-al-2.5)*(1+R)**-1.5)
    q=sqrt(pi/(2*a))
    M0=q*J(0.5)/nu
    T1=d*q*J(0.5)/nu; T23=K*q*J(-0.5)/(nu*beta)*(1/e+1/pi); T4=K*J(0)/(a*nu)
    t=1.5/(c*(1+R)); P=1.0 if t<=1 else (1+ (1.5/c-(1+R)))**0  # placeholder replaced below
    # P = sup_{r>=0} e^{-cr}(1+r/(1+R))^{3/2}: maximiser r*=1.5/c-(1+R) if positive
    rs=1.5/c-(1+R); P=1.0 if rs<=0 else exp(-c*rs)*(1+rs/(1+R))**1.5
    S=P*q*2*sqrt(R)/nu*sqrt(1)  # 2pi*int_0^R (2pi nu)^-1 sqrt(pi/2au) du * P
    return c,M0,T1+T23+T4,S
for R in (100,200):
    for k in (1,2,4,8,9,16,64,256,4096,10**6):
        c,M0,M1,S=maj(k,R); print(R,k,f"c={c:.4g} M0<={M0:.4g} M1<={M1:.4g} S<={S:.4g}")
