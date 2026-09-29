# ffp_: few-second sanity check of the eps_psi per-mode bound  g_m/(R^2 A_n) <= C n z^{-3/2}, C=pi^{5/2}/(4 sqrt2)
import numpy as np
from scipy.special import kve, ive
from scipy.integrate import quad
lam=12.5; R=200.0; z=lam*R; C=np.pi**2.5/(4*np.sqrt(2))
for n in (1,5,24):
  An=kve(n,z)                                  # e^{z}K_n(z)
  for m in (1,2,10,24,50,100):
    # b_m(s)=K_n(lam s)(I_{|m-n|}-I_{m+n})(lam s); scaled: kve*ive products (e^{-x}e^{x})
    f=lambda s: (R/s)**m*s*kve(n,lam*s)*(ive(abs(m-n),lam*s)-ive(m+n,lam*s))
    g,_=quad(f,R,R*50,limit=500,epsrel=1e-10)
    print(n,m,"ratio=%.3e bound=%.3e"%(g/(R*R*An),C*n*z**-1.5))
