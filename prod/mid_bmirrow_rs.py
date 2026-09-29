# mid_bmirrow_: sup_theta |rs_k| of the implemented outer om row (spec_core.symbol, verbatim formula), <1 s
import numpy as np
nu=0.04; lam=1/(2*nu); Om=0.38249
th=np.linspace(0,2*np.pi,20001)
for R in (25.,100.):
  for k in (0,1,29,35):
    le=1j*k*Om; mu=np.sqrt(lam*lam+2*lam*le+0j); mu=mu if mu.real>=0 else -mu
    z=mu*R; t=lam/mu; c=np.cos(th); s2=np.sin(th)**2; j2=1-1/z
    q2=z*(t*c-1)-0.5+j2/(8*z)+j2*(z*t*t*s2/2+(t/2)*c)
    rs=1/(1-q2); print(R,k,"sup|rs|=%.4g inf|rs|=%.4g  sup|rs|/nu=%.4g"%(abs(rs).max(),abs(rs).min(),abs(rs).max()/nu))
for R in (25.,100.):
  a=1-0.25/np.sqrt(R); eta=1-a*a
  print(R,"eta^-1/4=%.4f  sqrt(3pi)eta^-5/4 approx=%.4g"%(eta**-.25,np.sqrt(np.pi*(3/eta-1))*eta**-.75))
