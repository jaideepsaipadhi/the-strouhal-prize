# asm_rewt: closed-form constants (seconds). (1) Lambda'_k bound in capped What (h=1) via
# single-exponential Kato barrier, beta=b/R; (2) reweighting trade-off table.
from mpmath import mp, mpf, e, exp, sqrt, log
mp.dps=30; nu=mpf('0.04')
def CW(R,b):
    R=mpf(R); beta=b/R; assert beta<=1/(2*nu)
    tau=1/(beta*(1-2*nu*beta))            # L0((p+tau)E)>=2E needs tau*beta*(1-2nu beta)>=1
    # c = (1+R)^-1.5 * max(e^{2b}/2^1.5 , e^{b/R})  [What^3 const=2^1.5(1+R)^1.5 for R sigma>=1]
    cfac=max(exp(2*b)/mpf(2)**1.5, exp(b/R))
    # mu: smallest with mu*(tau*(delta-nu/R)-4nu)>=2, mu=(1+delta)/nu  (bisection on delta)
    lo,hi=mpf(0),mpf(10)
    f=lambda d:(1+d)/nu*(tau*(d-nu/R)-4*nu)-2
    for _ in range(200):
        mid=(lo+hi)/2
        if f(mid)>=0: hi=mid
        else: lo=mid
    mu=(1+hi)/nu
    # output sup_sigma' What^3(s')/(1+R)^1.5 *(R(2-s')+tau)e^{-b s'} <= 2^1.5 (2R+tau)
    return mpf(2)**1.5*cfac*(mu/2)*(2*R+tau), mu, tau
for R in (100,200):
    best=min((CW(R,mpf(b)/1000)[0],b) for b in range(50,1500,5))
    b=mpf(best[1])/1000; C,mu,tau=CW(R,b)
    print(f"R={R}: C'_What={float(C):.4e} at b={float(b)}, mu={float(mu):.4f}, tau={float(tau):.2f}")
# trade-off: P(mu)=max(alpha,beta/mu)*(1+m1+mu*L) ; optimum alpha(1+m1)+beta*L
print("alpha beta L  | P(mu=1)  P*  | F cap (Z0=0.5) mu=1 / mu*")
for a in (150,5000):
  for bb in (0.1,1.0):
    for L in (5.95e3,1.39e4):
      P1=max(a,bb)*(1+L); Ps=a+bb*L
      print(a,bb,L,f"| {P1:.2e} {Ps:.2e} | {0.25/(2*P1*a):.1e} / {0.25/(2*Ps*a):.1e}")
