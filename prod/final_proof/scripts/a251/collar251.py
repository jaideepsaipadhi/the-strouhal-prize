# 251: sigma(street) row, Lemma G as a function of sigma, 2-D barrier on D={r>R0}, exterior Poisson transfer. float, IND. <1 min, 1 thread.
import numpy as np
from math import *
nu=2/65; R0=200.0; beta=1/8; Cb=(pi/beta)**0.25/sqrt(2); A=2.19276
# ---- (a) sigma_R per A_k(R0)^2 : W(m)||u_k.grad w_-k||_{B2(m)} <= W Cb x-^{-1/2} A_k * Ccac * ||w_k||_{B3}
Uinf=1+A/sqrt(R0)+0.01; Ccac=1+sqrt(1+Uinf/nu)
def Ksig(x0):
    xm,xp=x0-3,x0+3; d=3/sqrt(nu*xm); best=0
    for e0 in np.arange(0,60,0.05):
        eb=e0+d; W2=(xp+1+nu*eb**2/2)*(1+nu*eb**2/2)
        X2=6*sqrt(nu*xp)/(nu*xm**2)*exp(-beta*max(e0-d,0)**2)   # ||w_k||_{B3}^2 per A_k^2
        best=max(best, sqrt(W2)*Cb/sqrt(xm)*Ccac*sqrt(X2))
    return best
print('C_beta %.4f  Ccac %.4f'%(Cb,Ccac))
for x0 in [R0+3,400,2000]: print('K_sigma(x0=%g) = %.4e   (sigma_R <= 2 sum_k K A_k(R0)^2 e^{-2g_k(x0-3-R0)})'%(x0,Ksig(x0)))
# ---- (b) e_alpha, Lemma G vs sigma (243 coefficients at x0=R0+2.5), incl. w_A.grad w_A with N0 explicit
c_om,c_dy,c_dxM,c_dx1,c_dx0=1.318,0.5308,0.04701,0.00811,0.00658
def LG(N1,M2,sig,N0abs=0.0):
    a=0.9438+0.0124*sqrt(N1); e=0.4041*sqrt(N1)
    G=c_dy*N1+c_dxM*M2+c_dx1*N1+c_dx0; X=c_dxM*M2+c_dx1*N1+c_dx0
    Lap=32.5*(X+0.1549*G+0.0445*a+a*G*N0abs/14.18+sig); H2=Lap+3*G+9.887
    ea=5.766*sqrt(G*(3*G+H2)); return a,e,G,ea,8.01*a+4.71*e+2.83*ea
for (N1,M2) in [(1.63,3.97),(3.0,8.0)]:
    for s in [0,0.1,1,10,100,1000]:
        a,e,G,ea,lg=LG(N1,M2,s); print('N1 %.2f M2 %.2f sigma %6g: G %.4f e_alpha %.2f LemmaG %.2f  large-sigma asym 93.95*sqrt(G*sig)=%.2f'%(N1,M2,s,G,ea,lg,2.83*5.766*sqrt(32.5*G*s)))
print('quadratic w_A.grad w_A at N0=1e-3 (absolute):',LG(1.63,3.97,0,1e-3)[4],' vs N0->0:',LG(1.63,3.97,0,0)[4])
# ---- (c) barrier F=(1+r)^-p (1+s)^-1/2, s=r-x, on D. lower bound lam(r,s) of (L F)/F, |d1|<=D1, |d2|<=c2/r
def lam(r,s,p,D1,c2):
    d2=c2/r; ct=1-s/r
    main=-p*ct/(1+r)+s/(2*r*(1+s))
    diff=nu*(p*(p+1)/(1+r)**2 + p*s/(r*(1+r)*(1+s)) + 1.5*s/(r*(1+s)**2) - p/(r*(1+r)) - 0.5/(r*(1+s)))
    dt=D1*(p/(1+r)+s/(2*r*(1+s))) + d2*(p/(1+r)+sqrt(2*s/r)/(2*(1+s)))
    return main-diff-dt
for (p,D1,c2) in [(0.012,0.2,0.5),(0.010,0.2,1.0),(0.012,0.2,1.0)]:
    worst=1e9;arg=None
    for r in [R0,300,500,1e3,1e4,1e5,1e6]:
        for s in np.concatenate([np.linspace(0,5,5001),np.geomspace(5,2*r,3000)]):
            v=lam(r,s,p,D1,c2)*r*(1+s)
            if v<worst: worst,arg=v,(r,s)
    print('barrier p=%.3f D1=%.2f c2=%.2f: min r(1+s)*LF/F = %.4e at r=%g s=%.3g'%(p,D1,c2,worst,*arg))
# ---- (d) exterior Poisson weighted transfer on U={r>R0,x<R0}: W(z)(R0/r) int P |h|_bd, |h|_bd<=1/W(R0,th)
th=np.linspace(-pi,pi,20001)[:-1]; Wb=np.sqrt((1+R0)*(1+R0-R0*np.cos(th)))
KP=0;arg=None
for r in [R0*1.0005,R0*1.01,R0*1.1,R0*1.5,2*R0,5*R0,20*R0,200*R0]:
    for ph in np.linspace(0.001,pi,700):
        x,y=r*cos(ph),r*sin(ph)
        if x>=R0: continue
        P=(r*r-R0*R0)/(x*x+y*y-2*R0*(x*np.cos(th)+y*np.sin(th))+R0*R0)/(2*pi)
        v=sqrt((1+r)*(1+r-x))*(R0/r)*np.sum(P/Wb)*(2*pi/len(th))
        if v>KP: KP,arg=v,(r,ph)
print('K_P = sup_U W|h| / sup_bd W|h| <= %.4f at r=%g phi=%.3f'%(KP,*arg))
# ---- (c') margin table for smaller p (amplification 1/min r(1+s)LF/F)
for (p,D1,c2) in [(0.0,0.2,1.0),(0.005,0.2,1.0),(0.005,0.2,0.5)]:
    worst=1e9;arg=None
    for r in [R0,300,500,1e3,1e4,1e5,1e6]:
        for s in np.concatenate([np.linspace(0,5,5001),np.geomspace(5,2*r,3000)]):
            v=lam(r,s,p,D1,c2)*r*(1+s)
            if v<worst: worst,arg=v,(r,s)
    print('barrier p=%.3f D1=%.2f c2=%.2f: m=min r(1+s)LF/F = %.4e at r=%g s=%.3g ; amplification 1/m = %.1f'%(p,D1,c2,worst,*arg,1/worst))
# ---- (e) local rows in U from Omega_U=sup|omega_A| on B3 (unweighted), S=||s_A||_{B3}
def rowsU(Om,S):
    X=3*sqrt(pi)*Om; X2=2*sqrt(pi)*Om
    G=Ccac*X+sqrt(S*X/nu); Lap=(Uinf*G+S)/nu; H2=Lap+3*G+7.5*X2
    ea=4.8428*2**-0.25*sqrt(G*(3*G+H2)); return G,Lap,H2,ea
for S in [0,1e-3,1e-2]:
    G,Lap,H2,ea=rowsU(1.0,S); print('U rows per unit Omega_U (S=%g abs): G %.2f Lap %.1f H2 %.1f e_alpha %.1f -> |grad w_A| <= 5.657 a_U + 3.536 + 2 e_alpha = 5.657a_U + %.1f'%(S,G,Lap,H2,ea,3.536+2*ea))
