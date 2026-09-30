import numpy as np, mrate
for n,L in [(801,16),(1201,20),(1601,16)]:
    mrate.eta=np.linspace(-L,L,n); e=mrate.eta; mrate.h=e[1]-e[0]; mrate.rho=np.exp(e**2/4)
    mrate.G=np.exp(-e**2/4); mrate.G1=-e/2*mrate.G; mrate.G2=(e**2/4-0.5)*mrate.G; mrate.S=np.sqrt(mrate.rho*mrate.h)
    print(n,L,mrate.ops(200.0),mrate.ops(1000.0),flush=True)
