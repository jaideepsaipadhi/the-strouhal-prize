import numpy as np
from dns2 import DNS
d=DNS(120,64,40.,60.,0.01); ph,wh=d.init_potential()
d.nonlin=lambda p,w: np.zeros_like(w)
N=None
for k in range(1001):
    ph,wh,N=d.step(ph,wh,N)
    if k%250==0: print('lin',k*0.01, np.abs(wh).max(), np.abs(ph[:,1]).max(), flush=True)
