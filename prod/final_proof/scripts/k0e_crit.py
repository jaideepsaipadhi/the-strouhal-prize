# 124 §2: criticality of the steady wake for k=0 (float, IND). ||vbar||_{L^3} over R1<x<R1+L grows like log^{1/3};
# per-dyadic-block wake strength in Oseen units is R1-independent (self-similar).
import numpy as np
from scipy import integrate
nu=2/65; F=1.39; A=F/np.sqrt(4*np.pi*nu)
def v(x,y):
    d=A/np.sqrt(x)*np.exp(-y*y/(4*nu*x)); return np.hypot(-d, -(y/(2*x))*d)
def L3cube(x0,x1):
    f=lambda y,x: v(x,y)**3
    return integrate.dblquad(f,x0,x1,lambda x:-12*np.sqrt(4*nu*x),lambda x:12*np.sqrt(4*nu*x),epsrel=1e-6)[0]
# exact axis-block value: int |d|^3 dy = A^3 x^{-3/2} sqrt(4 nu x) sqrt(pi/3) -> per dyadic block c = A^3 sqrt(4nu pi/3) ln2
print("per-dyadic L3^3 (exact deficit)", A**3*np.sqrt(4*nu*np.pi/3)*np.log(2))
for R1 in (30,100,1000):
    print(R1,[round(L3cube(R1,R1*(1+m)),4) for m in (1,3,10,100)])
print("dimensionless wake strength F/nu =",F/nu, " Oseen-scaled amplitude F/(nu sqrt(4pi)) =",F/nu/np.sqrt(4*np.pi))
