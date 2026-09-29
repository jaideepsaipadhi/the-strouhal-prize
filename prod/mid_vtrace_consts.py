# closed-form evaluation of the mid_vtrace Theorem V constant (no ODE/PDE solve). <1 s.
import math
nu,Om=0.04,0.3825
def C(R,M,k,L):
    d=0.25/math.sqrt(R); tau=abs(k)*Om
    G0=math.sqrt(2*math.pi); G1=math.sqrt(2*math.pi)*(d*(2-d))**-0.25*M   # per unit l1 trace (rho=1)
    L0=G0*math.sqrt(R*L/3+L*L/12)
    D=math.sqrt(G0**2*(R/L+0.5)+G1**2*L/(3*R))
    gam=1+1/(2*nu*tau)
    al=tau*L0+D; be=nu*D
    S=al*math.sqrt(2*gam/tau)+be/math.sqrt(nu)
    w=S*math.sqrt(2*gam/tau)+L0; gw=S/math.sqrt(nu)+D
    return (nu*gw+w)/tau
for R,M in [(100,30),(25,24)]:
  for k in [1,5,10,20,30,36]:
    best=min((C(R,M,k,L),L) for L in [10**(e/20) for e in range(-60,60)])
    print(R,M,k,"C_om=%.3g at L=%.3g"%best)
