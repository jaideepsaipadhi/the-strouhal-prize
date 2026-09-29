# closed-form evaluation of the capped-What exponential-barrier bound (seconds)
import math
nu=0.04; T=2**1.5; x=math.log(T)/2
for R in (100,200):
    b=x/R; tau=1/(b*(1-2*nu*b))
    mu=1/nu
    for _ in range(50):
        d=nu/R+(2/mu+4*nu)/tau; mu=(1+d)/nu
    assert mu*(tau*(d-nu/R)-4*nu)>=2-1e-12
    B=0.5*mu*(2*R+tau)*T
    print(R,"beta",b,"tau",tau,"delta",d,"mu",mu,"C'_hat",B)
