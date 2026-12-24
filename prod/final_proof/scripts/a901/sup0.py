"""901 Lemma S0: v=0 on the boundary, v in L^6, lap v in L^2:  |v|_inf <= s^{1/3} kap |v|_6 + |lap v|_2/(2 sqrt(pi) s) for every s>0  (0<=Dirichlet Green fn of s^2-lap <= K0(s r)/2pi)."""
import numpy as np
from scipy.special import k0
from scipy.integrate import quad
kap=(2*np.pi*quad(lambda r:(k0(r)/(2*np.pi))**1.2*r,0,60,limit=400)[0])**(5/6);b=1/(2*np.pi**.5)
c=kap**.75*b**.25*(3**.25+3**-.75)                             # optimise s: |v|_inf <= c |v|_6^{3/4}|lap v|_2^{1/4}
ss=np.exp(np.linspace(-6,6,200001));print('kappa %.4f, optimised constant c = %.4f (closed form), %.4f (scan)'%(kap,c,(ss**(1/3)*kap+b/ss).min()))
print('mode U: bound %.0f, true sup 331;  mode V: bound %.1f, true 21.4'%(c*481**.75*1830**.25,c*54.4**.75*477**.25))
