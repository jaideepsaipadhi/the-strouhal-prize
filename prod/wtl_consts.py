# wtl_: tiny closed-form evaluation of WTL.md constants (seconds). No solves.
import numpy as np
from scipy import integrate
R=100.0; a0=0.5; Om=0.38249; U=1.18; L0=8.1; Y0=12.8
g=lambda r:0.5*(1/(1+r)+1/np.sqrt(2*r))          # sup |grad W/W| on r>=r_
I6=integrate.dblquad(lambda th,r: r*(1+r)**-3*(1+r*(1-np.cos(th)))**-3,a0,R,0,2*np.pi,epsabs=1e-10)[0]
Wmax3=((1+R)*(1+2*R))**1.5
print("I6=int W^-6 dA =%.6f  Wmax^3=%.4e  sup_all|gradlogW^3|<=%.4f"%(I6,Wmax3,3*g(a0)))
for nu in (0.02,0.0433):
  print("nu=",nu)
  for rm in (a0,2,5,10,20,50):
    gam=3*g(rm); Wc3=((1+rm)*(1+2*rm))**1.5 if rm>a0 else 1.5**1.5
    Lam=gam+np.sqrt(gam**2+L0**2+U*gam/nu)
    Yw=(U+2*nu*gam)*Lam+(Y0-U*L0)
    k0=int(np.floor(Yw/Om))+1
    Est=np.sqrt(np.pi*(R**2-a0**2)+Wc3**2*I6)
    print(" r_-=%5.1f gamma=%.4f Wc^3=%.3e Lam=%.3f Y0w=%.3f k0=%d margin=%.3f E_st=%.3e Wmax3/Wc3=%.3e"%(rm,gam,Wc3,Lam,Yw,k0,k0*Om-Yw,Est,Wmax3/Wc3))
