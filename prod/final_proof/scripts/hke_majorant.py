#!/usr/bin/env python3
"""122 / hke: scalar-part majorant int|grad G_lam| <= nu^-1 int_0^inf I0(ar)(a K0(al r)+|q| K1(al r)) r dr
(uses |K_n(w)| <= K_n(Re w), Re w>0; angular integral of e^{a z1} = 2 pi I0(ar)). 1-D, arb-ready. FLOAT here."""
import numpy as np
from scipy.integrate import quad
from scipy.special import i0e,k0e,k1e
nu=2/65;a=1/(2*nu);Om=0.436271
for k in [64,128,290,600,1200,2500,10000,100000]:
    lam=1j*k*Om;q=np.sqrt(a*a+lam/nu);al=q.real;Q=abs(q);s=1/(al-a)
    f=lambda r: i0e(a*r)*(a*k0e(al*r)+Q*k1e(al*r))*np.exp(-(al-a)*r)*r/nu
    v=sum(quad(f,lo,hi,limit=500)[0] for lo,hi in [(0,s),(s,40*s)])+quad(f,40*s,np.inf)[0]
    print('k=%7d  scalar majorant int|grad G_lam| = %.4f   x sqrt(nu k Om) = %.3f'%(k,v,v*np.sqrt(nu*k*Om)))
