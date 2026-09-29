import numpy as np, sys
from dns2 import DNS
dt=float(sys.argv[1]); d=DNS(120,64,40.,60.,dt); ph,wh=d.init_potential(); N=None
for k in range(int(3/dt)+1):
    ph,wh,N=d.step(ph,wh,N)
    if k%int(0.5/dt)==0: print(dt,round(k*dt,2), np.abs(wh).max(), flush=True)
