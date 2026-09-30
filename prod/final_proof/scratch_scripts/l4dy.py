# annular Ladyzhenskaya: annulus [rho, lam*rho]:  ||g||_4^4 <= lam*rho*(N^2/((lam-1)rho^2)+2NM/rho)*(N^2/(2pi rho)+lam NM/rho... )
# derived: ||g||4^2 <= sqrt(lam) * sqrt((N^2/((lam-1)rho)+2NM)(N^2/(2pi rho)+lam NM))
# N <= (lam rho)^{3/4} a,  M <= rho^{-1/4}(b + a/4); a_k,b_k annulus pieces of ||r^-1/2 v||, ||r^1/2 grad v||; sum over annuli.
import numpy as np
R0=200.
def coef(lam,rho,a,b):
    N=(lam*rho)**0.75*a; M=rho**-0.25*(b+a/4)
    return np.sqrt(lam)*np.sqrt((N*N/((lam-1)*rho)+2*N*M)*(N*N/(2*np.pi*rho)+lam*N*M))
best=None
for n in range(2,30):
    lam=R0**(1/n); rho_top=R0/lam
    # worst case: all mass in top annulus is NOT required; bound sum_k F_k <= rho_top^{1/2} * [poly in (a,b) using sums];
    # F_k is <= sqrt(rho_k)*Q(a_k,b_k) with Q = sqrt(lam)*sqrt((A a^2 + 2B a(b+a/4))(C a^2 + lam B a(b+a/4)))
    # use AM-GM with s=sqrt(lam/2) to make it a quadratic form, then Cauchy-Schwarz over k:
    s=np.sqrt(lam/2); A=lam**1.5/(lam-1); C=lam**1.5/(2*np.pi); B=lam**0.75
    k2=np.sqrt(lam)/2*(s*A+C/s)          # coefficient of a^2
    k1=np.sqrt(lam)/2*(2*s*B+lam*B/s)    # coefficient of a(b+a/4)
    for T in (0.0,):
        X=1.0; a=2*X+T; b=X
        val=np.sqrt(rho_top)*(k2*a*a+k1*a*(b+a/4))
        if best is None or val<best[0]: best=(val,n,lam,k1,k2)
    print(n,round(lam,4),round(np.sqrt(rho_top)*k1,3),round(np.sqrt(rho_top)*k2,3),round(val,2))
print("best",best)
v,n,lam,k1,k2=best; rt=np.sqrt(R0/lam)
print("general T: ||g||4^2 <= %.3f*a*(X+a/4) + %.3f*a^2, a=2X+T"%(rt*k1,rt*k2))
