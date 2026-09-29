# dtnord_: exact vs model z K_m'/K_m for the outer Oseen DtN symbol (spec_core.symbol), + Olver-type bound.
import mpmath as mp, numpy as np
mp.mp.dps=40
Re=50.0; nu=2/Re; lam=1/(2*nu); Om=0.3825; R=100.0
def mu(k): 
    m=mp.sqrt(lam**2+2*lam*1j*k*Om); return m
def exact(m,z): return -m - z*mp.besselk(m-1,z)/mp.besselk(m,z)  # z K_m'/K_m (recurrence)
def model(m,z): j2=1-1/z; return -z-mp.mpf(1)/2 + j2*(1-4*m*m)/(8*z)
def a(n,m):  # Hankel coefficient a_n(m)
    A=4*m*m; p=mp.mpf(1)
    for s in range(1,n+1): p*= (A-(2*s-1)**2)
    return p/(mp.factorial(n)*8**n)
def lead3(m,z): A=4*m*m; return -(A-1)*(A-9)/(32*z**3) if False else None
import sys
print("k m |z| | eps=exact-model | c3/z^3 est | Olver-type bound | ratio eps*z^3")
for k in range(0,4):
    z=mu(k)*R
    for m in [0,1,2,3,4,8,16,24,32,48,63]:
        e=exact(m,z)-model(m,z)
        # explicit bound: z*|K_{m-1}/K_m - rho4| + |z rho4 - model|, Olver |R_4|<=2 chi(4) exp(pi|nu^2-1/4|/(2|z|)) |a_4| /|z|^4
        chi4=mp.sqrt(mp.pi)*mp.gamma(3)/mp.gamma(mp.mpf(5)/2)
        def S(n,nu): return sum(a(s,nu)/z**s for s in range(n))
        def Rb(nu): return 2*chi4*mp.e**(mp.pi*abs(nu*nu-0.25)/(2*abs(z)))*abs(a(4,nu))/abs(z)**4
        Sm1=S(4,abs(m-1)); Sm=S(4,m); rho4=Sm1/Sm
        den=abs(Sm)-Rb(m)
        b = abs(z)*(Rb(abs(m-1))+abs(rho4)*Rb(m))/den if den>0 else mp.inf
        b += abs((-m-z*rho4)-model(m,z))
        print(k,m,"%.1f"%abs(z),"%.3e"%abs(e),"%.3e"%b,"%.3e"%float(abs(e)*abs(z)**3))
