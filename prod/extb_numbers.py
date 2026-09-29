# extb_: scalar evaluation of EXT_BUDGET.md formulas (seconds). nu=0.04, Om=0.38249, D~1.4 (C_D~1.4 with d=2)
import numpy as np
from scipy.optimize import brentq
nu=0.04; Om=0.38249; c1=nu*Om**2; G1=0.5; D=1.4
Kn=lambda R: (1/(2*np.pi))*2*(2*np.sqrt(2*nu*R))*(1+np.log(1/(c1*2*np.sqrt(2*nu*R))))
A1=lambda R,a: a*np.exp(-c1*(R-25))
wR=lambda R: D/np.sqrt(4*np.pi*nu*R)
def b(R,a): return Kn(R)*G1*A1(R,a)**2          # (b) without u_E
def b3(R,a): return b(R,a)*2*Kn(R)*G1*A1(R,a)    # (b) with u_E (third order)
def a_sup(R,p): # (a) sup |u'.grad w| * (1+R)^p, pointwise size w^2/(delta R)
    return wR(R)**2/(np.sqrt(4*nu*R)*R)*(1+R)**p
def a2(R,p): return a_sup(R,p)*wR(R)            # with 2nd-order wake in xbar
def c(R): return wR(R)**2*np.sqrt(2*np.pi*nu*R)/2 # psi-row after flux repair
def c3(R): return c(R)*wR(R)
print("c1",c1,"w(100)",wR(100))
for R in [100,200,400,800,1600,3200]:
    print(R, "Kn %.2f"%Kn(R), "b %.1e/%.1e"%(b(R,.185),b(R,.37)), "b3 %.1e/%.1e"%(b3(R,.185),b3(R,.37)),
      "a W4 %.1e W2 %.1e W0 %.1e"%(a_sup(R,2),a_sup(R,1),a_sup(R,0)), "a2 W2 %.1e"%a2(R,1),"c %.1e c3 %.1e"%(c(R),c3(R)))
for tgt in [5e-6,5.6e-7]:
    f=lambda a: brentq(lambda R: np.log(b(R,a))-np.log(tgt),30,1e4)
    g=lambda a: brentq(lambda R: np.log(b3(R,a))-np.log(tgt),30,1e4)
    print("tgt",tgt,"R_b(no uE)",f(.185),f(.37),"R_b(uE)",g(.185),g(.37),
      "R_a W2",brentq(lambda R:a_sup(R,1)-tgt,10,1e9),"R_a W0",brentq(lambda R:a_sup(R,0)-tgt,10,1e9),
      "R_a2 W2",brentq(lambda R:a2(R,1)-tgt,10,1e12),"R_c",brentq(lambda R:c(R)-tgt,10,1e14),"R_c3",brentq(lambda R:c3(R)-tgt,10,1e14))
