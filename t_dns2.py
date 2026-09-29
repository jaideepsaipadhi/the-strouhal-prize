import numpy as np, time
from dns2 import DNS
d=DNS(120,64,40.,60.,0.01); ph,wh=d.init_potential(); N=None; t=time.time()
wh[:,1]+=1e-2*d.N if False else 0
for k in range(2000):
    ph,wh,N=d.step(ph,wh,N)
    if k%500==0: print(k*0.01, d.forces(ph,wh), np.abs(wh).max(), flush=True)
print('s/step',(time.time()-t)/2000)
