# n=0 kernel K6: symbol m(k,t)=Lm/L0 e^{Lm t}, L0=sqrt(1+4k^2), Lm=(1-L0)/2.
# Carlson-Beurling: ||f||_1 <= (||m||_2 ||dm/dk||_2)^{1/2};  ||f||_2 = ||m||_2/sqrt(2pi);  ||d_y f||_inf <= ||k m||_1/(2pi)
import numpy as np
from scipy.integrate import quad
def m(k,t): L0=np.sqrt(1+4*k*k); Lm=(1-L0)/2; return Lm/L0*np.exp(Lm*t)
def dm(k,t):
    L0=np.sqrt(1+4*k*k); Lm=(1-L0)/2; dL0=4*k/L0; dLm=-dL0/2
    return (dLm/L0 - Lm*dL0/L0**2 + Lm/L0*dLm*t)*np.exp(Lm*t)
I=lambda f,t: 2*quad(lambda k:f(k,t),0,np.inf,limit=500,epsabs=0,epsrel=1e-10)[0]
print(" t        L1bd   t^.25*L1  t*L1     L2      t^1.25*L2   dyLinf  t^1.5*dyLinf")
for t in [1e-3,1e-2,.1,1,10,100,1e3,1e4,1e5]:
    n2=np.sqrt(I(lambda k,t:m(k,t)**2,t)); d2=np.sqrt(I(lambda k,t:dm(k,t)**2,t))
    L1=np.sqrt(n2*d2); L2=n2/np.sqrt(2*np.pi); Li=I(lambda k,t:abs(k*m(k,t)),t)/(2*np.pi)
    print(f"{t:8.0e} {L1:8.3f} {t**.25*L1:8.3f} {t*L1:8.3f} {L2:9.3e} {t**1.25*L2:8.3f} {Li:9.3e} {t**1.5*Li:8.3f}")
