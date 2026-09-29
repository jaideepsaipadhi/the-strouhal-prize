# mid_bmirrow_: exact-integral constants for the pulled-back test g_{k,m}; floating quadrature, <1 s
import numpy as np
from scipy.integrate import quad
for R in (25.,100.):
  a=1-0.25/np.sqrt(R); eta=1-a*a
  I3=quad(lambda p:(1-a*np.cos(p))**-3,0,2*np.pi,limit=400)[0]
  I5=quad(lambda p:a*a*np.sin(p)**2*(1-a*np.cos(p))**-5,0,2*np.pi,limit=400)[0]
  print(R,"I3=%.5g exact=%.5g  sqrtI3=%.4g  sqrtI5s=%.4g  G0fac=sqrt(2pi)eta^-1/4=%.4f"%(I3,np.pi*(3/eta-1)*eta**-1.5,np.sqrt(I3),np.sqrt(I5),np.sqrt(2*np.pi)*eta**-.25))
