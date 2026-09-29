# asm_k0dtn_: closed-form/quadrature constants for the inhomogeneous k=0 psi-DtN row (seconds)
from mpmath import mp, quad, asinh, sqrt, inf, pi, log
mp.dps=20
def K(n,R):  # sqrt2 R^{n-1} int_R^inf s^{-n} asinh(sqrt(2s)) ds  (uncapped W bound)
    return sqrt(2)*R**(n-1)*quad(lambda s: s**(-n)*asinh(sqrt(2*s)),[R,inf])
def Kex(n,R): # sharper: (1+s)^{-1/2}s^{-1/2} instead of s^{-1}
    return sqrt(2)*R**(n-1)*quad(lambda s: s**(1-n)*(s*(1+s))**-0.5*asinh(sqrt(2*s)),[R,inf])
for R in (50,100,200):
    ks=[K(n,R) for n in range(2,4001)]
    l2=sqrt(sum(k*k for k in ks)); 
    print(R,[float(K(n,R)) for n in (2,3,4)],[float(Kex(n,R)) for n in (2,3)],'l2(n>=2)=',float(l2))
